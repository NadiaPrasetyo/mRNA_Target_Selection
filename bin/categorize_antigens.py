# Protein Categorization Script (with summary table output)
# Produces a single-row-per-category CSV matching the reference table format.

import pandas as pd
import numpy as np
import argparse

CATEGORY_PATTERNS = [
    ("Coagulase",
     ["coagulase", "coa", "von willebrand", "vwb", "clumping factor", "clfa"]),
    ("Beta-Lactamase",
     ["beta-lactamase", "beta lactamase", "penicillinase", "ampicillin resistance", "bla"]),
    ("Haemolysins (Alpha, Gamma, PVL)",
     ["alpha-hemolysin", "alpha-toxin", "gamma-hemolysin", "gamma hemolysin",
      "h-gamma", "hlg", "panton-valentine", "pvl", "leucocidin", "leukocidin",
      "luk", "delta-hemolysin", "delta-toxin", "sphingomyelinase", "hemolysin"]),
    ("Staphylokinase", ["staphylokinase", "sak"]),
    ("Superantigen-like Proteins (SSLs)",
     ["ssl", "superantigen-like", "superantigen", "exotoxin", "enterotoxin",
      "staphylococcal exotoxin", "sapi", "pathogenicity island"]),
    ("Fibrinogen-Binding Protein (Efb)",
     ["efb", "fibrinogen-binding", "fibrinogen binding", "fibrinogen receptor",
      "extracellular matrix", "plasma binding"]),
    ("Immunoglobulin-Binding Protein (Sbi)",
     ["sbi", "sb-i", "immunoglobulin-binding", "immunoglobulin binding",
      "igg-binding", "staphylococcal protein a", "protein a"]),
    ("Chemotaxis Inhibitory Protein (CHIPS)",
     ["chips", "chemotaxis-inhibitory", "chemotaxis inhibitory"]),
    ("Iron Transporters (e.g., IsdE, SirA)",
     ["isd", "sir", "iron-regulated", "iron regulated", "fur-regulated",
      "staphylococcal iron", "heme", "iron transporter",
      "deferrochelatase", "efeb", "peroxidase",
      "taua", "nitrate, sulfonate"]),
    ("Oligopeptide Transporters (OppA)",
     ["oppa", "oligopeptide", "peptide abc", "potd", "spermidine", "putrescine",
      "abc transporter substrate-binding", "abc superfamily atp binding cassette transporter, binding"]),
    ("Metallophore-binding Protein (CntA)",
     ["cnta", "cnt", "metallophore", "staphylopine", "metal-staphylopine"]),
    ("Phosphate & Molybdate-Binding Proteins (PstS, ModA)",
     ["pst", "psts", "mod", "moda", "phosphate-binding", "phosphate binding",
      "molybdate-binding", "molybdate binding", "molybdenum"]),
    ("Proteases (Staphopains)",
     ["staphopain", "sspb", "cysteine protease", "m50 family", "pepsy",
      "serine protease", "subtilisin"]),
    ("Nucleases (Micrococcal Nuclease)",
     ["micrococcal nuclease", "thermonuclease", "staphylococcal nuclease",
      "nuclease", "5'-nucleotidase", "ribonuclease", "endonuclease"]),
    ("Autolysins (e.g., Sle1, LytM)",
     ["autolysin", "lytm", "sle1", "sle", "aaa", "amidase",
      "n-acetylmuramoyl", "chap domain", "peptidase m23", "lysm",
      "peptidoglycan hydro",
      "protein dlt d", "dltd",
      "transglycosylase", "sced"]),
    ("Penicillin-Binding Protein 4 (Pbp4)",
     ["pbp4", "pbp", "penicillin-binding", "penicillin binding", "meca",
      "d-alanyl-d-alanine carboxypeptidase"]),
    ("Hyaluronate Lyase",
     ["hyaluronate", "hyal", "polysaccharide lyase"]),
    ("General Lipoproteins",
     ["lipoprotein", "membrane lipoprotein",
      "ndxxf motif lipoprotein", "membrane anchored"]),
    ("Tandem-Type Lipoproteins (Lpl)",
     ["tandem-type lipoprotein", "tandem lipoprotein", "staphylococcal tandem", "lpl"]),
    ("Ser-Asp Rich Fibrinogen-binding Protein (SdrH)",
     ["sdrh", "sdr", "ser-aspartate", "ser-asp", "mscramm",
      "bone sialoprotein", "serine-aspartate repeat"]),
    ("Biofilm Protein (IcaB)",
     ["icab", "biofilm", "intercellular adhesion",
      "polysaccharide intercellular"]),
    ("Secretory Antigen (SsaA)",
     ["ssaa", "ssa", "secretory antigen", "secreted antigen", "secreted protein"]),
    ("Sortase A (SrtA)",
     ["sortase", "srta", "srtb", "lpxtg"]),
    ("Phage & Transposon Proteins",
     ["phage", "transposon", "integrase", "excisionase", "holin", "phi pvl"]),
    ("Protein-disulfide Isomerase (BdbD)",
     ["protein-disulfide isomerase", "protein disulfide isomerase", "dsba",
      "disulfide bond", "thioredoxin", "bdbd", "disulfide bond formation"]),
    ("Other Virulence Factors",
     ["rnd", "acrb", "acrd", "acrf", "efflux", "mmpl", "mmol",
      "sensor protein kinase", "sensor protein", "walk",
      "multifunctional fusion",
      "pts glucose", "pts system", "pts transporter",
      "calcium-binding", "excalibur",
      "cap domain",
      "membrane spanning", "metal-dependent hydrolase", "membrane-bound metal",
      "membrane associated",
      "maltodextrin",
      "competence", "comge", "comg operon",
      "y bbr", "ybbr", "ybbR", "YbbR", "YbbR-like",
      "zk354.3",
      "ytxh",
      "phosphatidylinositol", "phospholipase c", "phosphodiesterase",
      "gas vesicle"]),
]

UNCHARACTERIZED_PATTERNS = [
    "uncharacterized protein", "putative uncharacterized", "hypothetical protein",
    "unknown protein", "duf", "yxe a", "yxea", "secreted protein", "exported protein",
    "membrane protein", "transport protein", "putative"
]

# ── Specific Role text per category (from your reference table) ──────────────
ROLE_MAP = {
    "Coagulase":
        "Activates blood clotting to form a protective barrier, evading the immune system.",
    "Beta-Lactamase":
        "Hydrolyzes penicillin-based antibiotics, conferring drug resistance.",
    "Haemolysins (Alpha, Gamma, PVL)":
        "Pore-forming toxins that lyse red and white blood cells.",
    "Staphylokinase":
        "Dissolves fibrin blood clots, enabling bacterial spread from the infection site.",
    "Superantigen-like Proteins (SSLs)":
        "Disrupt innate immune signaling primarily by inhibiting complement activation and neutrophil recruitment.",
    "Fibrinogen-Binding Protein (Efb)":
        "Coats the bacterium in a fibrinogen \"shield,\" protecting it from phagocytic immune cells.",
    "Immunoglobulin-Binding Protein (Sbi)":
        "Binds to the Fc region of host antibodies, preventing opsonization and phagocytosis.",
    "Chemotaxis Inhibitory Protein (CHIPS)":
        "Blocks receptors on neutrophils, inhibiting their recruitment to the site of infection.",
    "Iron Transporters (e.g., IsdE, SirA)":
        "Scavenge essential iron from host proteins (e.g., heme via IsdE) or siderophores (e.g., SirA).",
    "Oligopeptide Transporters (OppA)":
        "Import short peptides for use as nutrients and for quorum-sensing communication.",
    "Phosphate & Molybdate-Binding Proteins (PstS, ModA)":
        "Scavenge essential ions like phosphate and molybdenum from the host environment.",
    "Proteases (Staphopains)":
        "Secreted cysteine proteases that degrade host tissues and disarm immune defenses.",
    "Nucleases (Micrococcal Nuclease)":
        "Degrade neutrophil extracellular traps (NETs) and reduce pus viscosity.",
    "Autolysins (e.g., Sle1, LytM)":
        "Cleave the bacterial cell wall peptidoglycan for growth, division, and separation.",
    "Penicillin-Binding Protein 4 (Pbp4)":
        "Enzyme involved in cell wall synthesis; associated with beta-lactam antibiotic resistance.",
    "Hyaluronate Lyase":
        "Breaks down hyaluronic acid in host connective tissue to promote bacterial spread.",
    "General Lipoproteins":
        "A broad category of membrane-anchored proteins, many serving as substrate-binders for ABC transporters.",
    "Biofilm Protein (IcaB)":
        "Deacetylates the polysaccharide (PNAG) that forms the structural scaffold of the biofilm matrix.",
    "Secretory Antigen (SsaA)":
        "A cell wall-associated protein frequently found in pathogenic strains, role in adhesion.",
    "Ser-Asp Rich Fibrinogen-binding Protein (SdrH)":
        "Binds to host extracellular matrix proteins to promote bacterial adhesion.",
    "Sortase A (SrtA)":
        "An enzyme that anchors surface proteins containing an LPXTG motif to the cell wall.",
    "Phage & Transposon Proteins":
        "Proteins derived from mobile genetic elements, often encoding toxins, resistance, or other virulence factors.",
    "Uncharacterized protein":
        "Unknown Function",
}


def categorize(protein_names_str):
    if pd.isna(protein_names_str) or not str(protein_names_str).strip():
        return "Uncharacterized protein"
    names_lower = [n.strip().lower() for n in str(protein_names_str).split(",")]
    for n in names_lower:
        if any(p in n for p in UNCHARACTERIZED_PATTERNS):
            return "Uncharacterized protein"

    for category, patterns in CATEGORY_PATTERNS:
        for pattern in patterns:
            if any(pattern in n for n in names_lower):
                return category
    return "Other"


def main(input_file, output_file, summary_file):
    flat_file = "results/output_categorized_proteins_flat.csv"

    df = pd.read_csv(input_file)
    df.columns = [c.strip().lower().replace(" ", "_").replace("(", "").replace(")", "")
                  for c in df.columns]

    rename = {}
    for c in df.columns:
        if "accession" in c:
            rename[c] = "accession"
        elif "antigen_probability" in c or "prob_antigen" in c:
            rename[c] = "prob_antigen"
        elif "protein_name" in c:
            rename[c] = "protein_names"
    df = df.rename(columns=rename)

    if "pred_label" not in df.columns:
        df["pred_label"] = 1
    if "gene_names" not in df.columns:
        df["gene_names"] = ""

    rows = []
    for _, r in df.iterrows():
        accs = [a.strip().strip('"').strip("'")
                for a in str(r["accession"]).split(",") if a.strip()]
        cat = categorize(r["protein_names"])
        for a in accs:
            rows.append({
                "category": cat,
                "accession": a,
                "prob_antigen_raw": float(r["prob_antigen"]),
                "pred_label": r["pred_label"],
                "protein_names": r["protein_names"],
                "gene_names": r["gene_names"],
            })
    exp = pd.DataFrame(rows)

    # ── Per-category statistics ────────────────────────────────────────────
    stats = []
    for cat, g in exp.groupby("category"):
        probs = g["prob_antigen_raw"].values
        q1, med, q3 = np.percentile(probs, [25, 50, 75])
        maxv = float(probs.max())
        stats.append({
            "Category": cat,
            "num of accessions": len(probs),
            "Q1": round(q1, 6),
            "Med": round(med, 6),
            "Q3": round(q3, 6),
            "Max": round(maxv, 6),
            "Max (Q1, Q3)": f"{round(maxv, 4)} ({round(q1, 4)}, {round(q3, 4)})",
        })
    stats_df = pd.DataFrame(stats)

    # ── Representative Protein Name (n): pick most common name in category ─
    # Build a "Representative Protein Name (n)" string like "Coagulase (14)"
    rep_rows = []
    for cat, g in exp.groupby("category"):
        n = len(g)
        # Representative name: use the category's base name (strip parenthetical suffix)
        base = cat.split("(")[0].strip() if "(" in cat else cat
        # For categories where the reference uses a different rep name, override:
        overrides = {
            "Superantigen-like Proteins (SSLs)": "Superantigen-like Proteins (SSLs)",
            "Fibrinogen-Binding Protein (Efb)": "Fibrinogen-Binding Protein (Efb)",
            "Immunoglobulin-Binding Protein (Sbi)": "Immunoglobulin-Binding Protein (Sbi)",
            "Chemotaxis Inhibitory Protein (CHIPS)": "Chemotaxis Inhibitory Protein (CHIPS)",
            "Iron Transporters (e.g., IsdE, SirA)": "Iron Transporters (e.g., IsdE, SirA)",
            "Oligopeptide Transporters (OppA)": "Oligopeptide Transporters (OppA)",
            "Phosphate & Molybdate-Binding Proteins (PstS, ModA)":
                "Phosphate & Molybdate-Binding Proteins (PstS, ModA)",
            "Proteases (Staphopains)": "Proteases (Staphopains)",
            "Nucleases (Micrococcal Nuclease)": "Nucleases (Micrococcal Nuclease)",
            "Autolysins (e.g., Sle1, LytM)": "Autolysins (e.g., Sle1, LytM)",
            "Penicillin-Binding Protein 4 (Pbp4)": "Penicillin-Binding Protein 4 (Pbp4)",
            "General Lipoproteins": "General Lipoproteins",
            "Biofilm Protein (IcaB)": "Biofilm Protein (IcaB)",
            "Secretory Antigen (SsaA)": "Secretory Antigen (SsaA)",
            "Ser-Asp Rich Fibrinogen-binding Protein (SdrH)":
                "Ser-Asp Rich Fibrinogen-binding Protein (SdrH)",
            "Sortase A (SrtA)": "Sortase A (SrtA)",
            "Phage & Transposon Proteins": "Phage & Transposon Proteins",
            "Uncharacterized protein": "Uncharacterized protein",
            "Haemolysins (Alpha, Gamma, PVL)": "Haemolysins (Alpha, Gamma, PVL)",
            "Beta-Lactamase": "Beta-Lactamase",
            "Coagulase": "Coagulase",
            "Staphylokinase": "Staphylokinase",
            "Hyaluronate Lyase": "Hyaluronate Lyase",
        }
        rep_name = overrides.get(cat, base)
        rep_rows.append({"Category": cat, "Representative Protein Name (n)": f"{rep_name} ({n})"})
    rep_df = pd.DataFrame(rep_rows)

    # ── Merge into the reference-format summary ───────────────────────────
    summary = rep_df.merge(stats_df, on="Category", how="left")
    summary["Specific Role"] = summary["Category"].map(ROLE_MAP).fillna("")

    # Order columns exactly as in Category.txt
    summary = summary[[
        "Category",
        "Representative Protein Name (n)",
        "Max (Q1, Q3)",
        "Specific Role",
    ]]
    summary = summary.rename(columns={"Max (Q1, Q3)": "Max Antigenicity (Q1, Q3)"})

    # Sort to match the reference table order (optional; comment out for alpha sort)
    ORDER = [
        "Coagulase", "Haemolysins (Alpha, Gamma, PVL)","Staphylokinase", "Beta-Lactamase", 
        "Superantigen-like Proteins (SSLs)", "Fibrinogen-Binding Protein (Efb)",
        "Immunoglobulin-Binding Protein (Sbi)", "Chemotaxis Inhibitory Protein (CHIPS)",
        "Iron Transporters (e.g., IsdE, SirA)", "Oligopeptide Transporters (OppA)",
        "Phosphate & Molybdate-Binding Proteins (PstS, ModA)",
        "Proteases (Staphopains)", "Nucleases (Micrococcal Nuclease)",
        "Autolysins (e.g., Sle1, LytM)", "Penicillin-Binding Protein 4 (Pbp4)",
        "Hyaluronate Lyase", "General Lipoproteins", "Biofilm Protein (IcaB)",
        "Secretory Antigen (SsaA)", "Ser-Asp Rich Fibrinogen-binding Protein (SdrH)",
        "Other Virulence Factors", "Sortase A (SrtA)", "Phage & Transposon Proteins",
        "Uncharacterized protein",
    ]
    summary["_order"] = summary["Category"].apply(
        lambda c: ORDER.index(c) if c in ORDER else len(ORDER))
    summary = summary.sort_values("_order").drop(columns="_order")

    summary.to_csv(summary_file, index=False)

    # Also write the grouped + flat outputs as before
    out = exp.merge(stats_df, left_on="category", right_on="Category", how="left")
    out = out.sort_values(["category", "prob_antigen_raw"], ascending=[True, False])
    with open(output_file, "w", newline="") as f:
        for cat, g in out.groupby("category", sort=True):
            f.write(f'"Category: {cat} ({len(g)})"\n')
            g.drop(columns=["category", "Category"]).to_csv(f, index=False)
            f.write("\n")
    out.to_csv(flat_file, index=False)

    print(f"Summary table -> {summary_file}")
    print(summary.to_string(index=False))
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Categorize proteins and emit a summary table.")
    parser.add_argument("input", help="Input CSV file containing protein data")
    parser.add_argument("-o", "--output", default="results/grouped_output.csv",
                        help="Grouped output CSV (by category)")
    parser.add_argument("-s", "--summary", default="results/category_summary.csv",
                        help="Single-row-per-category summary CSV")
    args = parser.parse_args()
    main(input_file=args.input, output_file=args.output, summary_file=args.summary)