#!/usr/bin/env python3
"""
negative_resampling_rf.py

Validate that the antigen-prediction RandomForest is robust to the choice of
negative training set.

Procedure
---------
1. Load raw CSVs for each bacterium once.
2. For each of N replicates:
     a. For each training bacterium separately, subsample its NEGATIVE
        accessions to a fraction `--neg-frac` (default 0.5), keeping ALL
        positives. This resamples negatives per-bacterium (NOT pooled), so
        every bacterium contributes its own random subset each replicate.
     b. Call bin.rf_antigen_pipeline.train_and_evaluate_model() to train and
        validate on an internal hold-out split.
     c. Record the validation metrics, the threshold, and the per-accession
        probabilities on the validation set.
3. Aggregate across replicates:
     - Mean ± SD of sensitivity, specificity, precision, F1, MCC, ROC-AUC.
     - Pairwise Jaccard similarity of the binary validation-set predictions
       (pred_label at each replicate's own threshold) across all replicates.
4. Write the results to <output_dir>:
     - per_replicate_metrics.csv
     - per_replicate_predictions.csv
     - aggregated_metrics.csv
     - pairwise_jaccard.csv
     - resampling_summary.txt
"""

from __future__ import annotations

import argparse
import logging
import random
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

# Make `bin.rf_antigen_pipeline` importable when running this script directly.
REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from bin.rf_antigen_pipeline import (          # noqa: E402
    load_bacterium_data,
    train_and_evaluate_model,
    make_binary_labels,
    METRIC_ORDER,
    METRIC_LABELS,
    setup_logging,
)

REPORTED_METRICS = ["sensitivity_recall", "specificity", "precision",
                    "f1", "mcc", "accuracy", "roc_auc", "pr_auc"]


# ---------------------------------------------------------------------------
# Negative subsampling (per bacterium, never pooled)
# ---------------------------------------------------------------------------
def subsample_negatives_for_bacterium(
    df: pd.DataFrame,
    neg_frac: float,
    rng: random.Random,
) -> pd.DataFrame:
    """Return a copy of `df` where NEGATIVE accessions are randomly subsampled
    to `neg_frac` of their original count, and all positives are kept.

    Negatives are grouped by accession so a given accession is either fully in
    or fully out (no leakage of partial accessions between replicates).
    """
    if "label" not in df.columns:
        raise ValueError("Raw DataFrame is missing a 'label' column.")

    accessions = df["accession"].astype(str)
    labels = df["label"].astype(str)

    # Build per-accession binary labels using the same heuristic as the model,
    # so subsampling is consistent with what the model sees.
    tmp = pd.DataFrame({"accession": accessions, "label": labels})
    acc_lbl = tmp.groupby("accession", observed=True)["label"].agg(
        lambda s: s.mode().iat[0] if not s.mode().empty else s.iloc[0]
    )
    y_bin, _ = make_binary_labels(acc_lbl)

    acc_to_bin = dict(zip(acc_lbl.index.tolist(), y_bin.tolist()))
    pos_accs = [a for a, y in acc_to_bin.items() if y == 1]
    neg_accs = [a for a, y in acc_to_bin.items() if y == 0]

    n_keep = max(1, int(round(len(neg_accs) * neg_frac))) if neg_accs else 0
    if len(neg_accs) > 0 and n_keep == 0:
        n_keep = 1
    kept_neg = set(rng.sample(neg_accs, n_keep)) if n_keep > 0 else set()
    kept_accs = set(pos_accs) | kept_neg

    out = df[accessions.isin(kept_accs)].copy()
    logging.debug(
        f"    subsample: kept {len(pos_accs)} pos / {n_keep} neg "
        f"(of {len(neg_accs)} neg originally) -> {len(out)} rows"
    )
    return out


# ---------------------------------------------------------------------------
# Jaccard similarity
# ---------------------------------------------------------------------------
def jaccard_binary(a: np.ndarray, b: np.ndarray) -> float:
    """Jaccard similarity of two binary vectors.

    Both empty (no positives) -> 1.0 (identical absence).
    Union empty (both all-zero) -> 1.0 by convention above.
    """
    a = a.astype(bool); b = b.astype(bool)
    union = np.logical_or(a, b).sum()
    if union == 0:
        return 1.0
    return float(np.logical_and(a, b).sum() / union)


def pairwise_jaccard(pred_df: pd.DataFrame) -> pd.DataFrame:
    """`pred_df` is (accession x replicate) of binary predictions."""
    reps = pred_df.columns.tolist()
    rows = []
    for r1, r2 in combinations(reps, 2):
        rows.append({
            "replicate_a": r1,
            "replicate_b": r2,
            "jaccard": jaccard_binary(
                pred_df[r1].to_numpy(), pred_df[r2].to_numpy()
            ),
            "n_pos_a": int(pred_df[r1].sum()),
            "n_pos_b": int(pred_df[r2].sum()),
            "n_shared_pos": int(
                (pred_df[r1].astype(bool) & pred_df[r2].astype(bool)).sum()
            ),
            "n_validation": int(len(pred_df)),
        })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(
        description="Negative-resampling robustness validation for the RF antigen pipeline."
    )
    ap.add_argument("--base-dir", default="./results",
                    help="Base directory containing <bacterium>/raw_data/*_raw_data.csv")
    ap.add_argument("--output-dir", default="./results/negative_resampling",
                    help="Where to write the resampling results")
    ap.add_argument("--input-dir", nargs="+", required=True,
                    help="Bacteria to load (folders under base_dir), e.g. E.coli S.aureus")
    ap.add_argument("--target-bacterium", default="S.aureus",
                    help="Bacterium held out from training (only used for prediction; "
                         "its own negatives are NOT resampled)")
    ap.add_argument("-n", "--n-replicates", type=int, default=10,
                    help="Number of resampling replicates (default: 10)")
    ap.add_argument("--neg-frac", type=float, default=0.5,
                    help="Fraction of negative accessions to keep per bacterium (default: 0.5)")
    ap.add_argument("--test-size", type=float, default=0.15,
                    help="Validation hold-out fraction (default: 0.15)")
    ap.add_argument("--threshold", type=float, default=None,
                    help="Fixed threshold. Default: per-replicate MCC-optimal OOB threshold")
    ap.add_argument("--seed", type=int, default=42,
                    help="Master random seed; replicate r uses seed+r (default: 42)")
    ap.add_argument("--verbose", action="store_true")
    args = ap.parse_args()

    setup_logging(args.verbose)
    logging.info(f"Args: {vars(args)}")

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------
    # 1) Load all bacteria ONCE
    # ------------------------------------------------------------------
    per_bact_raw: dict[str, pd.DataFrame] = {}
    for b in args.input_dir:
        df = load_bacterium_data(args.base_dir, b)
        if df.empty:
            logging.warning(f"No data for {b}; it will be ignored.")
            continue
        per_bact_raw[b] = df
    if not per_bact_raw:
        logging.error("No data loaded; aborting.")
        return

    train_bacts = [b for b in per_bact_raw if b != args.target_bacterium]
    if not train_bacts:
        logging.error("No training bacteria after excluding target.")
        return
    logging.info(f"Training bacteria (negatives will be resampled): {train_bacts}")
    logging.info(f"Target bacterium (untouched): {args.target_bacterium}")

    # ------------------------------------------------------------------
    # 2) Replicates
    # ------------------------------------------------------------------
    all_metrics: list[dict] = []
    pred_frames: dict[str, pd.Series] = {}
    per_rep_thresholds: dict[str, float] = {}

    for rep in range(args.n_replicates):
        rep_name = f"rep_{rep:03d}"
        rng = random.Random(args.seed + rep)
        logging.info(f"\n===== Replicate {rep + 1}/{args.n_replicates} ({rep_name}) =====")

        # 2a. Per-bacterium negative subsample
        resampled: dict[str, pd.DataFrame] = {}
        for b in train_bacts:
            try:
                resampled[b] = subsample_negatives_for_bacterium(
                    per_bact_raw[b], args.neg_frac, rng
                )
            except Exception as e:
                logging.error(f"  Resampling failed for {b}: {e}")
                resampled[b] = per_bact_raw[b]  # fall back to full set
        # Include target unchanged (not used for training)
        if args.target_bacterium in per_bact_raw:
            resampled[args.target_bacterium] = per_bact_raw[args.target_bacterium]

        # 2b. Train + validate via the pipeline API
        try:
            result = train_and_evaluate_model(
                resampled,
                train_bacts,
                target_bacterium=args.target_bacterium,
                predict_target=False,       # not needed for robustness check
                threshold=args.threshold,
                n_bootstrap=0,              # CIs computed across replicates, not within
                test_size=args.test_size,
                random_state=args.seed + rep,
            )
        except Exception as e:
            logging.error(f"  Pipeline failed for {rep_name}: {e}")
            continue

        m = result["metrics"]
        thr = result["threshold"]
        per_rep_thresholds[rep_name] = thr

        row = {"replicate": rep_name, "threshold": thr}
        for k in REPORTED_METRICS:
            row[k] = m.get(k, np.nan)
        # also keep the confusion counts
        for k in ("tn", "fp", "fn", "tp"):
            row[k] = m.get(k, np.nan)
        row["n_val"] = int(len(result["val_true"]))
        row["n_val_pos"] = int(np.sum(result["val_true"] == 1))
        all_metrics.append(row)

        # 2c. Save per-accession validation predictions (index = accession)
        pred_frames[rep_name] = pd.Series(
            (result["val_probs"] >= thr).astype(int),
            index=result["val_accessions"],
            name=rep_name,
        )

        logging.info(
            f"  thr={thr:.2f} | "
            + " ".join(f"{k}={m[k]:.3f}" for k in REPORTED_METRICS)
        )

    if not all_metrics:
        logging.error("Every replicate failed; nothing to aggregate.")
        return

    metrics_df = pd.DataFrame(all_metrics).set_index("replicate")
    metrics_df.to_csv(out_dir / "per_replicate_metrics.csv")

    # ------------------------------------------------------------------
    # 3) Aggregated metrics (mean ± SD across replicates)
    # ------------------------------------------------------------------
    agg_rows = []
    for k in REPORTED_METRICS:
        vals = metrics_df[k].dropna().to_numpy()
        agg_rows.append({
            "metric": METRIC_LABELS[k],
            "metric_key": k,
            "mean": float(np.mean(vals)) if vals.size else np.nan,
            "std":  float(np.std(vals, ddof=1)) if vals.size > 1 else np.nan,
            "min":  float(np.min(vals)) if vals.size else np.nan,
            "max":  float(np.max(vals)) if vals.size else np.nan,
            "n_replicates": int(vals.size),
        })
    agg_df = pd.DataFrame(agg_rows)
    agg_df.to_csv(out_dir / "aggregated_metrics.csv", index=False)

    # ------------------------------------------------------------------
    # 4) Pairwise Jaccard of validation predictions
    # ------------------------------------------------------------------
    # Build a common accession index across replicates (union), and treat
    # accessions not present in a replicate's hold-out as NaN (not 0), so
    # Jaccard is only computed over the intersection of accessions in each
    # pair. The pipeline samples hold-outs deterministically from the
    # training matrix; per-bacterium resampling changes which accessions
    # exist, so hold-outs are NOT guaranteed identical across replicates.
    pred_wide = pd.DataFrame(pred_frames)  # rows = accession (union), cols = replicate
    pred_wide.to_csv(out_dir / "per_replicate_predictions.csv")

    jac_rows = []
    rep_names = list(pred_wide.columns)
    for r1, r2 in combinations(rep_names, 2):
        sub = pred_wide[[r1, r2]].dropna()
        if len(sub) == 0:
            continue
        a = sub[r1].to_numpy()
        b = sub[r2].to_numpy()
        union = int(np.logical_or(a, b).sum())
        inter = int(np.logical_and(a, b).sum())
        jac_rows.append({
            "replicate_a": r1,
            "replicate_b": r2,
            "n_shared_accessions": int(len(sub)),
            "n_pos_a": int(a.sum()),
            "n_pos_b": int(b.sum()),
            "n_intersection_pos": inter,
            "n_union_pos": union,
            "jaccard": float(inter / union) if union > 0 else 1.0,
        })
    jac_df = pd.DataFrame(jac_rows)
    jac_df.to_csv(out_dir / "pairwise_jaccard.csv", index=False)

    # ------------------------------------------------------------------
    # 5) Summary text report
    # ------------------------------------------------------------------
    summary_path = out_dir / "resampling_summary.txt"
    with open(summary_path, "w") as fh:
        fh.write("Negative-resampling robustness validation\n")
        fh.write("=" * 70 + "\n")
        fh.write(f"Training bacteria (negatives resampled per bacterium): {train_bacts}\n")
        fh.write(f"Target bacterium (untouched): {args.target_bacterium}\n")
        fh.write(f"Replicates: {len(metrics_df)} / requested {args.n_replicates}\n")
        fh.write(f"Negative fraction kept per bacterium: {args.neg_frac}\n")
        fh.write(f"Validation hold-out fraction: {args.test_size}\n")
        fh.write(f"Master seed: {args.seed}\n")
        if args.threshold is not None:
            fh.write(f"Fixed threshold: {args.threshold}\n")
        else:
            fh.write("Threshold per replicate: MCC-optimal on OOB training predictions\n")
            fh.write("Per-replicate thresholds: " +
                     ", ".join(f"{k}={v:.2f}" for k, v in per_rep_thresholds.items()) + "\n")
        fh.write("\n")

        fh.write("Aggregated validation metrics across replicates (mean ± SD)\n")
        fh.write("-" * 70 + "\n")
        fh.write(f"{'Metric':<36}{'Mean':>10}{'SD':>10}{'Range':>12}{'Min':>10}{'Max':>10}{'N':>6}\n")
        for _, r in agg_df.iterrows():
            fh.write(
                f"{r['metric']:<36}{r['mean']:>10.4f}{r['std']:>10.4f}{(r['mean'] - r['std']):>10.4f}-{(r['mean'] + r['std']):>5.4f}"
                f"{r['min']:>10.4f}{r['max']:>10.4f}{int(r['n_replicates']):>6d}\n"
            )
        fh.write("\n")

        fh.write("Per-replicate threshold and confusion matrix\n")
        fh.write("-" * 70 + "\n")
        fh.write(f"{'Replicate':<12}{'Thr':>6}{'TN':>8}{'FP':>8}{'FN':>8}{'TP':>8}"
                 f"{'Sens':>8}{'Spec':>8}{'Prec':>8}{'F1':>8}{'MCC':>8}{'AUC':>8}\n")
        for _, r in metrics_df.iterrows():
            fh.write(
                f"{r.name:<12}{r['threshold']:>6.2f}"
                f"{int(r['tn']):>8d}{int(r['fp']):>8d}{int(r['fn']):>8d}{int(r['tp']):>8d}"
                f"{r['sensitivity_recall']:>8.4f}{r['specificity']:>8.4f}"
                f"{r['precision']:>8.4f}{r['f1']:>8.4f}{r['mcc']:>8.4f}{r['roc_auc']:>8.4f}\n"
            )
        fh.write("\n")

        if not jac_df.empty:
            jac_vals = jac_df["jaccard"].to_numpy()
            fh.write("Pairwise Jaccard similarity of validation-set predictions\n")
            fh.write("-" * 70 + "\n")
            fh.write(f"Pairs: {len(jac_df)}\n")
            fh.write(f"Mean Jaccard:  {np.mean(jac_vals):.4f}\n")
            fh.write(f"SD Jaccard:    {np.std(jac_vals, ddof=1):.4f}\n")
            fh.write(f"Min Jaccard:   {np.min(jac_vals):.4f}\n")
            fh.write(f"Max Jaccard:   {np.max(jac_vals):.4f}\n")
            fh.write("\nTop 10 most dissimilar pairs:\n")
            for _, r in jac_df.sort_values("jaccard").head(10).iterrows():
                fh.write(
                    f"  {r['replicate_a']} vs {r['replicate_b']}: "
                    f"J={r['jaccard']:.4f} "
                    f"(n_shared={r['n_shared_accessions']}, "
                    f"shared_pos={r['n_intersection_pos']}, union_pos={r['n_union_pos']})\n"
                )
        else:
            fh.write("Pairwise Jaccard: no overlap in hold-out accessions across "
                     "replicates (cannot compute).\n")

        fh.write("\nOutputs written to: " + str(out_dir.resolve()) + "\n")

    # Console summary
    print("=" * 70)
    print("NEGATIVE-RESAMPLING ROBUSTNESS VALIDATION -- SUMMARY")
    print("=" * 70)
    print(f"Replicates: {len(metrics_df)}")
    print(f"\n{'Metric':<36}{'Mean':>10}{'SD':>10}{'Range':>12}")
    print("-" * 70)
    for _, r in agg_df.iterrows():
        print(f"{r['metric']:<36}{r['mean']:>10.4f}{r['std']:>10.4f}{(r['mean'] - r['std']):>10.4f}-{(r['mean'] + r['std']):>5.4f}")
    if not jac_df.empty:
        jv = jac_df["jaccard"].to_numpy()
        print("-" * 70)
        print(f"Pairwise Jaccard similarity (validation predictions): "
              f"{np.mean(jv):.4f} ± {np.std(jv, ddof=1):.4f} "
              f"(n={len(jv)} pairs)")
    print("=" * 70)
    print(f"Full report: {summary_path}")


if __name__ == "__main__":
    main()