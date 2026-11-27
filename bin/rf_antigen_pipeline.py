#!/usr/bin/env python3
"""
Random Forest antigen-prediction pipeline.

Reads raw CSVs from <base_dir>/<bacterium>/raw_data/*_raw_data.csv
Each raw CSV is expected to contain at least these columns:
 - accession
 - feature
 - subfeature
 - value
 - label (required for training bacteria; not needed for the target bacterium)

Pipeline:
 1) Load and concatenate data per bacterium
 2) Pivot to accession x feature_subfeature matrix (mean of replicates)
 3) Align feature columns across all bacteria (union of features, fill missing with 0)
 4) Train RandomForest on all bacteria EXCEPT the target bacterium (default: S.aureus)
 5) Choose the classification threshold that maximises MCC on the out-of-bag (OOB)
    predictions of the training split (or use a fixed --threshold if given), then validate
    on a hold-out set drawn from the training bacteria at that threshold
    (full metrics + bootstrap confidence intervals + confusion matrix)
 6) Compute feature importances (feature usefulness)
 7) Predict probabilities on the target bacterium (prediction only, no metrics because
    the target bacterium is unlabelled) and save CSV sorted by probability (desc)

Outputs (saved in output_dir):
 - <target_bacterium>_predictions.csv  (accession, prob_antigen, pred_label, protein/gene names)
 - <target_bacterium>_features_with_probs.csv (full feature matrix with probabilities)
 - feature_importances.csv (feature, importance, rank)
 - validation_metrics.csv  (metric, estimate, CI lower, CI upper)
 - threshold_mcc_curve.csv (OOB MCC at each candidate threshold; only when threshold is MCC-optimised)
 - model_report.txt        (train/validation sizes, confusion matrix, all validation metrics with CIs,
                            target prediction summary)
"""
import os
import glob
import argparse
import logging
from typing import Dict, List, Optional, Tuple, Any

import numpy as np
import pandas as pd
import requests
from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import LabelEncoder
from sklearn.metrics import roc_auc_score, average_precision_score, confusion_matrix
from sklearn.impute import SimpleImputer
from sklearn.model_selection import train_test_split
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RANDOM_STATE = 42

# ---------------------------------------------------------------------------
# Logging
# ---------------------------------------------------------------------------
def setup_logging(verbose: bool) -> None:
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(level=level, format="%(asctime)s - %(levelname)s - %(message)s")


# ---------------------------------------------------------------------------
# Data loading / pivoting (unchanged from original)
# ---------------------------------------------------------------------------
def load_bacterium_data(base_dir: str, bacterium: str) -> pd.DataFrame:
    folder = os.path.join(base_dir, bacterium, "raw_data")
    logging.info(f"Loading data for bacterium '{bacterium}' from: {folder}")
    files = sorted(glob.glob(os.path.join(folder, "*_raw_data.csv")))
    if not files:
        logging.warning(f"No files found for {bacterium} at {folder}")
        return pd.DataFrame()
    dfs = []
    for f in files:
        logging.debug(f"Reading {f}")
        try:
            df = pd.read_csv(f)
        except Exception as e:
            logging.error(f"Failed to read {f}: {e}")
            continue
        df["bacterium"] = bacterium
        dfs.append(df)
    if not dfs:
        return pd.DataFrame()
    out = pd.concat(dfs, ignore_index=True)
    out.columns = [c.strip() for c in out.columns]
    return out


def preprocess_and_pivot(df: pd.DataFrame):
    required_cols = {"accession", "feature", "subfeature", "value"}
    missing_cols = required_cols - set(df.columns)
    if missing_cols:
        raise ValueError(f"Input dataframe missing required cols: {missing_cols}")

    df = df.copy()
    df = df[df["accession"].astype(str).str.len() > 4]
    if df.empty:
        logging.warning("No accessions with more than 4 characters found.")
        return pd.DataFrame(), pd.Series(dtype=object)

    df["feature_subfeature"] = df["feature"].astype(str) + "_" + df["subfeature"].astype(str)
    df["value"] = pd.to_numeric(df["value"], errors="coerce")
    df = df[df["value"].notna()]

    agg = (
        df.groupby(["accession", "feature_subfeature"], observed=True)["value"]
          .mean()
          .reset_index()
    )
    X = agg.pivot(index="accession", columns="feature_subfeature", values="value").fillna(0.0)

    labels = None
    if "label" in df.columns:
        labels = (
            df.groupby("accession", observed=True)["label"]
              .agg(lambda x: x.mode().iat[0] if not x.mode().empty else x.iloc[0])
        )
        labels = labels.loc[X.index]
    return X, labels


def make_binary_labels(labels: pd.Series) -> Tuple[np.ndarray, LabelEncoder]:
    if labels is None:
        raise ValueError("No labels provided to make_binary_labels()")

    labs = labels.astype(str).copy()
    unique = sorted(set(labs))
    logging.info(f"Unique label values found: {unique}")

    try:
        numeric = pd.to_numeric(labels.dropna().unique())
        unique_numeric = set(numeric.tolist())
        if unique_numeric.issubset({0, 1}):
            y = labels.astype(int).to_numpy()
            le = LabelEncoder(); le.fit([0, 1])
            return y, le
    except Exception:
        pass

    pos_tokens = ("antigen", "positive", "pos", "1", "true", "yes")
    positive_vals = [u for u in unique if any(tok in u.lower() for tok in pos_tokens)]
    if positive_vals:
        mapping = {u: (1 if u in positive_vals else 0) for u in unique}
        y = labels.map(mapping).astype(int).to_numpy()
        le = LabelEncoder(); le.fit(["0", "1"])
        return y, le

    if len(unique) == 2:
        le = LabelEncoder(); le.fit(unique)
        return le.transform(labs), le

    raise ValueError(f"Unable to convert labels to binary. Found >2 classes: {unique}")


# ---------------------------------------------------------------------------
# Random Forest helpers (unchanged)
# ---------------------------------------------------------------------------
def train_rf(X_train: pd.DataFrame, y_train: np.ndarray, n_estimators: int = 500,
             random_state: int = RANDOM_STATE) -> RandomForestClassifier:
    logging.info(f"Training RandomForest on {X_train.shape[0]} samples and {X_train.shape[1]} features...")
    rf = RandomForestClassifier(
        n_estimators=n_estimators, n_jobs=-1, random_state=random_state,
        class_weight="balanced", oob_score=True,
    )
    rf.fit(X_train, y_train)
    return rf


# ---------------------------------------------------------------------------
# Metrics (unchanged)
# ---------------------------------------------------------------------------
METRIC_ORDER = ["sensitivity_recall", "specificity", "precision", "f1",
                "mcc", "accuracy", "roc_auc", "pr_auc"]
METRIC_LABELS = {
    "sensitivity_recall": "Sensitivity / Recall (TPR)",
    "specificity": "Specificity (TNR)",
    "precision": "Precision (PPV)",
    "f1": "F1 score",
    "mcc": "Matthews correlation coefficient",
    "accuracy": "Accuracy",
    "roc_auc": "ROC-AUC",
    "pr_auc": "PR-AUC (average precision)",
}


def _safe_div(num, den):
    return num / den if den > 0 else np.nan


def point_metrics(y_true, probs, threshold):
    preds = (probs >= threshold).astype(int)
    tn, fp, fn, tp = confusion_matrix(y_true, preds, labels=[0, 1]).ravel()
    tn, fp, fn, tp = map(float, (tn, fp, fn, tp))
    mcc_den = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    m = {
        "tn": tn, "fp": fp, "fn": fn, "tp": tp,
        "sensitivity_recall": _safe_div(tp, tp + fn),
        "specificity": _safe_div(tn, tn + fp),
        "precision": _safe_div(tp, tp + fp),
        "f1": _safe_div(2 * tp, 2 * tp + fp + fn),
        "mcc": _safe_div(tp * tn - fp * fn, mcc_den),
        "accuracy": _safe_div(tp + tn, tp + tn + fp + fn),
        "roc_auc": np.nan, "pr_auc": np.nan,
    }
    if len(np.unique(y_true)) == 2:
        m["roc_auc"] = roc_auc_score(y_true, probs)
        m["pr_auc"] = average_precision_score(y_true, probs)
    return m


def select_threshold_mcc(y_true, probs, grid=None):
    if grid is None:
        grid = np.round(np.arange(0.01, 1.0, 0.01), 2)
    mccs = []
    for t in grid:
        preds = probs >= t
        tp = float(np.sum(preds & (y_true == 1)))
        fp = float(np.sum(preds & (y_true == 0)))
        fn = float(np.sum(~preds & (y_true == 1)))
        tn = float(np.sum(~preds & (y_true == 0)))
        den = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
        mccs.append((tp * tn - fp * fn) / den if den > 0 else 0.0)
    mccs = np.asarray(mccs)
    best = mccs.max()
    best_thr = float(np.median(grid[np.isclose(mccs, best)]))
    return best_thr, float(best), pd.DataFrame({"threshold": grid, "mcc": mccs})


def bootstrap_ci(y_true, probs, threshold, n_boot=1000, ci_level=0.95, random_state=RANDOM_STATE):
    rng = np.random.default_rng(random_state)
    n = len(y_true)
    draws = {m: [] for m in METRIC_ORDER}
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        yb = y_true[idx]
        if len(np.unique(yb)) < 2:
            continue
        m = point_metrics(yb, probs[idx], threshold)
        for k in METRIC_ORDER:
            draws[k].append(m[k])
    alpha = (1.0 - ci_level) / 2.0
    cis = {}
    for k, vals in draws.items():
        arr = np.asarray(vals, dtype=float)
        if arr.size == 0 or np.all(np.isnan(arr)):
            cis[k] = (np.nan, np.nan)
        else:
            cis[k] = (float(np.nanpercentile(arr, 100 * alpha)),
                      float(np.nanpercentile(arr, 100 * (1 - alpha))))
    return cis


# ---------------------------------------------------------------------------
# Programmatic API used by the resampling driver
# ---------------------------------------------------------------------------
def _align_to_union(df: pd.DataFrame, all_features: List[str]) -> pd.DataFrame:
    missing = [c for c in all_features if c not in df.columns]
    for m in missing:
        df[m] = 0.0
    return df[all_features]


def train_and_evaluate_model(
    per_bacterium_df: Dict[str, pd.DataFrame],
    train_bacts: List[str],
    target_bacterium: Optional[str] = None,
    *,
    predict_target: bool = True,
    threshold: Optional[float] = None,
    n_bootstrap: int = 0,               # driver doesn't need per-replicate CIs
    ci_level: float = 0.95,
    test_size: float = 0.15,
    random_state: int = RANDOM_STATE,
    verbose: bool = False,
) -> Dict[str, Any]:
    """Train RF on `train_bacts` and evaluate on an internal hold-out.

    Parameters
    ----------
    per_bacterium_df : dict
        Mapping bacterium -> raw DataFrame (as returned by load_bacterium_data).
    train_bacts : list[str]
        Bacterium names to train on. The driver supplies a per-replicate,
        already-resampled view of these DataFrames.
    target_bacterium : str or None
        If given and present in per_bacterium_df, also predict on it.
    predict_target : bool
        Whether to run target prediction (skip for speed in resampling loops).
    threshold : float or None
        Fixed threshold; if None, MCC-optimal OOB threshold is selected.
    n_bootstrap : int
        Number of bootstrap resamples for validation CIs (0 = skip).
    test_size : float
        Fraction held out for validation.

    Returns
    -------
    dict with keys:
        'threshold', 'threshold_source',
        'metrics'           : dict of validation metrics at threshold,
        'cis'               : dict of bootstrap CIs (empty if n_bootstrap==0),
        'val_probs'         : np.ndarray, shape (n_val,),
        'val_true'          : np.ndarray,
        'val_accessions'    : list[str],
        'feature_importances' : pd.DataFrame,
        'target_predictions'  : pd.DataFrame or None,
        'model'             : fitted RandomForestClassifier,
    """
    if verbose:
        setup_logging(True)

    # Pivot each bacterium
    matrices, labels_per_bact = {}, {}
    for b in train_bacts:
        try:
            Xb, yb = preprocess_and_pivot(per_bacterium_df[b])
        except Exception as e:
            logging.error(f"Failed to pivot {b}: {e}")
            continue
        if Xb.empty:
            logging.warning(f"Empty pivot for {b}")
            continue
        matrices[b] = Xb
        labels_per_bact[b] = yb

    if not matrices:
        raise RuntimeError("No usable training matrices after pivot.")

    # Union feature space
    all_features = sorted(set().union(*(m.columns.tolist() for m in matrices.values())))

    X_parts, y_parts = [], []
    for b, Xb in matrices.items():
        Xb = _align_to_union(Xb.copy(), all_features)
        yb = labels_per_bact.get(b)
        if yb is None:
            logging.warning(f"No labels for {b}; skipping its samples.")
            continue
        yb = yb.reindex(Xb.index).ffill()
        yb_bin, _ = make_binary_labels(yb)
        X_parts.append(Xb)
        y_parts.append(pd.Series(yb_bin, index=Xb.index))
    if not X_parts:
        raise RuntimeError("No labelled training samples after processing.")

    X_train = pd.concat(X_parts, axis=0)
    y_train = pd.concat(y_parts, axis=0).to_numpy()

    # Hold-out split
    try:
        X_tr, X_val, y_tr, y_val = train_test_split(
            X_train, y_train, test_size=test_size, stratify=y_train,
            random_state=random_state,
        )
    except Exception:
        X_tr, X_val, y_tr, y_val = train_test_split(
            X_train, y_train, test_size=test_size, random_state=random_state,
        )

    imputer = SimpleImputer(strategy="median")
    X_tr_imp = pd.DataFrame(imputer.fit_transform(X_tr), index=X_tr.index, columns=X_tr.columns)
    X_val_imp = pd.DataFrame(imputer.transform(X_val), index=X_val.index, columns=X_val.columns)

    rf = train_rf(X_tr_imp, y_tr)

    # Threshold
    if threshold is None:
        oob = rf.oob_decision_function_[:, 1]
        ok = ~np.isnan(oob)
        thr, oob_mcc, _curve = select_threshold_mcc(y_tr[ok], oob[ok])
        thr_source = f"MCC-optimal OOB (OOB MCC={oob_mcc:.4f}, n={int(ok.sum())})"
    else:
        thr = float(threshold)
        thr_source = "fixed --threshold"

    val_probs = rf.predict_proba(X_val_imp)[:, 1]
    metrics = point_metrics(y_val, val_probs, thr)

    cis = {}
    if n_bootstrap and n_bootstrap > 0:
        cis = bootstrap_ci(y_val, val_probs, thr, n_boot=n_bootstrap, ci_level=ci_level)

    feat_imp = pd.DataFrame({
        "feature": X_tr_imp.columns,
        "importance": rf.feature_importances_,
    }).sort_values("importance", ascending=False).reset_index(drop=True)
    feat_imp["rank"] = feat_imp.index + 1

    target_predictions = None
    if predict_target and target_bacterium is not None and target_bacterium in per_bacterium_df:
        X_t, _ = preprocess_and_pivot(per_bacterium_df[target_bacterium])
        if not X_t.empty:
            X_t = _align_to_union(X_t, all_features)
            X_t_imp = pd.DataFrame(imputer.transform(X_t), index=X_t.index, columns=X_t.columns)
            tp = rf.predict_proba(X_t_imp)[:, 1]
            target_predictions = pd.DataFrame({
                "accession": X_t_imp.index,
                "prob_antigen": tp,
                "pred_label": (tp >= thr).astype(int),
            }).set_index("accession").sort_values("prob_antigen", ascending=False)

    return {
        "threshold": thr,
        "threshold_source": thr_source,
        "metrics": metrics,
        "cis": cis,
        "val_probs": val_probs,
        "val_true": y_val,
        "val_accessions": list(X_val.index),
        "feature_importances": feat_imp,
        "target_predictions": target_predictions,
        "model": rf,
    }


# ---------------------------------------------------------------------------
# CLI entry point (unchanged behaviour; reuses the API)
# ---------------------------------------------------------------------------
def main(base_dir, output_dir, input_dirs, target_bacterium, verbose,
         threshold=None, n_bootstrap=1000, ci_level=0.95):
    setup_logging(verbose)
    os.makedirs(output_dir, exist_ok=True)

    per_bact = {}
    for b in input_dirs:
        df = load_bacterium_data(base_dir, b)
        if df.empty:
            logging.warning(f"No data for {b}; skipping.")
            continue
        per_bact[b] = df
    if not per_bact:
        logging.error("No data loaded. Exiting.")
        return

    train_bacts = [b for b in per_bact if b != target_bacterium]
    if not train_bacts:
        logging.error("No training bacteria after excluding target.")
        return
    if target_bacterium not in per_bact:
        logging.error(f"Target '{target_bacterium}' not among loaded bacteria: {list(per_bact)}")
        return

    result = train_and_evaluate_model(
        per_bact, train_bacts, target_bacterium,
        predict_target=True, threshold=threshold,
        n_bootstrap=n_bootstrap, ci_level=ci_level, verbose=verbose,
    )

    # --- Persist everything main() used to write, mirroring original outputs ---
    out_df = result["target_predictions"]
    if out_df is not None:
        try:
            from bin.rf_antigen_pipeline import load_accession_name_and_gene_fetch  # self-import safe
        except Exception:
            load_accession_name_and_gene_fetch = None
        if load_accession_name_and_gene_fetch is not None:
            try:
                name_map = load_accession_name_and_gene_fetch(out_df.reset_index()[["accession"]])
                out_df = out_df.merge(name_map, left_index=True, right_index=True, how="left")
            except Exception as e:
                logging.warning(f"Failed to add protein names: {e}")
        out_df.to_csv(
            os.path.join(output_dir, f"{target_bacterium.replace('.', '_')}_predictions.csv")
        )

    result["feature_importances"].to_csv(
        os.path.join(output_dir, "feature_importances.csv"), index=False
    )

    rows = []
    for k in METRIC_ORDER:
        rows.append({
            "metric": METRIC_LABELS[k],
            "estimate": result["metrics"][k],
            "ci_lower": result["cis"].get(k, (np.nan, np.nan))[0],
            "ci_upper": result["cis"].get(k, (np.nan, np.nan))[1],
            "threshold": result["threshold"] if k not in ("roc_auc", "pr_auc") else np.nan,
        })
    for k in ("tn", "fp", "fn", "tp"):
        rows.append({"metric": k.upper(), "estimate": result["metrics"][k],
                     "ci_lower": np.nan, "ci_upper": np.nan, "threshold": result["threshold"]})
    pd.DataFrame(rows).to_csv(os.path.join(output_dir, "validation_metrics.csv"), index=False)

    # Confusion matrix plot
    try:
        cm = confusion_matrix(result["val_true"],
                              (result["val_probs"] >= result["threshold"]).astype(int),
                              labels=[0, 1])
        fig, ax = plt.subplots(figsize=(5.5, 4.5))
        ax.imshow(cm, cmap="Blues")
        for i in range(2):
            for j in range(2):
                ax.text(j, i, str(cm[i, j]), ha="center", va="center",
                        color="white" if cm[i, j] > cm.max() / 2 else "black")
        ax.set_xticks([0, 1]); ax.set_yticks([0, 1])
        ax.set_xticklabels(["Neg", "Pos"]); ax.set_yticklabels(["Neg", "Pos"])
        ax.set_xlabel("Predicted"); ax.set_ylabel("True")
        ax.set_title(f"Validation confusion matrix (threshold={result['threshold']:.2f})")
        fig.tight_layout()
        fig.savefig(os.path.join(output_dir, "confusion_matrix.png"), dpi=200, bbox_inches="tight")
        plt.close(fig)
    except Exception as e:
        logging.warning(f"Could not save confusion matrix plot: {e}")

    # model_report.txt
    with open(os.path.join(output_dir, "model_report.txt"), "w") as fh:
        fh.write(f"Training bacteria: {train_bacts}\n")
        fh.write(f"Target bacterium: {target_bacterium}\n")
        fh.write(f"Threshold: {result['threshold']:.2f} -- {result['threshold_source']}\n\n")
        fh.write("Validation metrics:\n")
        for k in METRIC_ORDER:
            lo, hi = result["cis"].get(k, (np.nan, np.nan))
            fh.write(f"  {METRIC_LABELS[k]:<36} {result['metrics'][k]:.4f}  [{lo:.4f}, {hi:.4f}]\n")

    logging.info("Pipeline finished successfully.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Random Forest antigenicity pipeline")
    parser.add_argument("--base-dir", type=str, default="./results")
    parser.add_argument("--output-dir", type=str, default="./results")
    parser.add_argument("--input-dir", nargs="+", required=True)
    parser.add_argument("--target-bacterium", type=str, default="S.aureus")
    parser.add_argument("--threshold", type=float, default=None)
    parser.add_argument("--n-bootstrap", type=int, default=1000)
    parser.add_argument("--ci-level", type=float, default=0.95)
    parser.add_argument("--verbose", action="store_true")
    args = parser.parse_args()

    main(base_dir=args.base_dir, output_dir=args.output_dir, input_dirs=args.input_dir,
         target_bacterium=args.target_bacterium, verbose=args.verbose,
         threshold=args.threshold, n_bootstrap=args.n_bootstrap, ci_level=args.ci_level)