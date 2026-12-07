import pandas as pd

COLUMNS = ["GeneSymbol", "ClinicalSignificance", "ClinSigSimple",
           "Assembly", "Type", "ReviewStatus", "PhenotypeList"]

pieces = []
for chunk in pd.read_csv("variant_summary.txt.gz", sep="\t", usecols=COLUMNS,
                         chunksize=200_000, low_memory=False):
    keep = chunk[(chunk["Assembly"] == "GRCh38") & (chunk["ClinSigSimple"] == 1)]
    pieces.append(keep)
    print("Read another chunk...")

data = pd.concat(pieces)
data = data[~data["GeneSymbol"].str.contains(";", na=True) & (data["GeneSymbol"] != "-")]

data.to_csv("gene_report_data.csv.gz", index=False)
print(f"\nSaved {len(data):,} variants to gene_report_data.csv.gz")