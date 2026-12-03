import pandas as pd

# Read just the first 1,000 rows so it's quick
df = pd.read_csv("variant_summary.txt.gz", sep="\t", nrows=5000, low_memory=False)

print("Rows and columns:", df.shape)
print("Column names:")
print(df.columns.tolist())

print("\nFirst 10 rows of the columns we care about:")
print(df[["GeneSymbol", "ClinicalSignificance", "ClinSigSimple", "Assembly"]].head(10))

print("\nHow many rows per genome build:")
print(df["Type"].value_counts())