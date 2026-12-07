import os
import pandas as pd

HIGH_CONFIDENCE = ["reviewed by expert panel",
                   "criteria provided, multiple submitters, no conflicts",
                   "practice guideline"]
IGNORE = ["not provided", "not specified", "See cases"]

print("Loading data...")
data = pd.read_csv("gene_report_data.csv.gz", low_memory=False)
print(f"Loaded {len(data):,} pathogenic variants.\n")
os.makedirs("reports", exist_ok=True)


def gene_report(gene):
    """Build a short report for one gene and return it as text."""
    rows = data[data["GeneSymbol"] == gene]
    if rows.empty:
        return None

    strong = rows[rows["ReviewStatus"].isin(HIGH_CONFIDENCE)]
    percent = len(strong) / len(rows) * 100

    # Conditions are separated by "|" or ";" - split on both
    conditions = (rows["PhenotypeList"].dropna()
                  .str.split(r"[|;]", regex=True)
                  .explode()
                  .str.strip())
    conditions = conditions[~conditions.isin(IGNORE)]
    # Drop ClinVar placeholders like "8 conditions"
    conditions = conditions[~conditions.str.fullmatch(r"\d+ conditions")]

    if conditions.empty:
        top_conditions = "None recorded"
    else:
        top_conditions = conditions.value_counts().head(5).rename_axis(None).to_string()

    lines = [
        f"===== {gene} =====",
        f"Pathogenic / likely pathogenic variants: {len(rows):,}",
        f"High-confidence review: {len(strong):,} ({percent:.0f}%)",
        "",
        "Top linked conditions:",
        top_conditions,
        "",
        "Classification breakdown:",
        rows["ClinicalSignificance"].value_counts().head(5).rename_axis(None).to_string(),
        "",
        "Top variant types:",
        rows["Type"].value_counts().head(3).rename_axis(None).to_string(),
    ]
    return "\n".join(lines)


while True:
    gene = input("Enter a gene name (or Q to quit): ").strip().upper()
    if gene == "Q":
        break

    report = gene_report(gene)
    if report is None:
        print(f"No pathogenic variants found for {gene}. Check the spelling.\n")
        continue

    print(report + "\n")
    with open(f"reports/{gene}_report.txt", "w", encoding="utf-8") as f:
        f.write(report)
    print(f"Saved to reports/{gene}_report.txt\n")