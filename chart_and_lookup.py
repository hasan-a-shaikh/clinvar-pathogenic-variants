import pandas as pd
import matplotlib.pyplot as plt

top20 = pd.read_csv("top20_genes.csv", index_col=0).iloc[:, 0]
pathogenic = pd.read_csv("pathogenic_grch38.csv.gz")

# 1. Bar chart of the top 20 genes
top20.sort_values().plot(kind="barh", figsize=(8, 7), color="#0F8B8D")
plt.title("Genes with the most pathogenic variants in ClinVar (GRCh38)")
plt.xlabel("Number of pathogenic / likely pathogenic variants")
plt.ylabel("Gene")
plt.tight_layout()
plt.savefig("top20_genes.png", dpi=150)
print("Saved top20_genes.png")

# 2. Look up a few well-known genes
HIGH_CONFIDENCE = ["reviewed by expert panel",
                   "criteria provided, multiple submitters, no conflicts",
                   "practice guideline"]

for gene in ["BRCA1", "BRCA2", "CFTR", "TP53"]:
    rows = pathogenic[pathogenic["GeneSymbol"] == gene]
    strong = rows[rows["ReviewStatus"].isin(HIGH_CONFIDENCE)]
    print(f"\n{gene}: {len(rows)} pathogenic variants, {len(strong)} with high-confidence review")
    print("Most common variant types:")
    print(rows["Type"].value_counts().head(3).to_string())