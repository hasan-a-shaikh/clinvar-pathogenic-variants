import pandas as pd

FILE = "variant_summary.txt.gz"
COLUMNS = ["GeneSymbol", "ClinicalSignificance", "ClinSigSimple",
           "Assembly", "Type", "ReviewStatus"]

pieces = []
# The file is huge, so read it 200,000 rows at a time
for chunk in pd.read_csv(FILE, sep="\t", usecols=COLUMNS,
                         chunksize=200_000, low_memory=False):
    # Keep one genome build, and only variants with a pathogenic or
    # likely pathogenic classification (ClinSigSimple == 1)
    keep = chunk[(chunk["Assembly"] == "GRCh38") & (chunk["ClinSigSimple"] == 1)]
    pieces.append(keep)
    print("Read another chunk...")

pathogenic = pd.concat(pieces)
print("\nPathogenic / likely pathogenic variants (GRCh38):", len(pathogenic))

# Drop variants that span several genes ("BRCA1;NBR2") or have no gene ("-")
one_gene = pathogenic[~pathogenic["GeneSymbol"].str.contains(";", na=True)
                      & (pathogenic["GeneSymbol"] != "-")]

top20 = one_gene["GeneSymbol"].value_counts().head(20)
print("\nTop 20 genes by number of pathogenic variants:")
print(top20)

# Save results for Evening 3
top20.to_csv("top20_genes.csv")
one_gene.to_csv("pathogenic_grch38.csv.gz", index=False)
print("\nSaved top20_genes.csv and pathogenic_grch38.csv.gz")