import numpy as np
import pandas as pd

COLUMNS = ["GeneSymbol", "ClinicalSignificance", "Assembly", "Chromosome",
           "PositionVCF", "ReferenceAlleleVCF", "AlternateAlleleVCF"]
STANDARD = [str(i) for i in range(1, 23)] + ["X", "Y", "MT"]

pieces = []
for chunk in pd.read_csv("variant_summary.txt.gz", sep="\t", usecols=COLUMNS,
                         chunksize=200_000, low_memory=False,
                         dtype={"Chromosome": str}):
    keep = chunk[(chunk["Assembly"] == "GRCh38")
                 & (chunk["Chromosome"].isin(STANDARD))
                 & (chunk["PositionVCF"] > 0)
                 & (chunk["ReferenceAlleleVCF"] != "na")
                 & (chunk["AlternateAlleleVCF"] != "na")]
    pieces.append(keep)
    print("Read another chunk...")

data = pd.concat(pieces)

# Pick real variants: 3 pathogenic, 7 uncertain, 40 benign
pathogenic = data[data["ClinicalSignificance"] == "Pathogenic"].sample(3, random_state=42)
vus = data[data["ClinicalSignificance"] == "Uncertain significance"].sample(7, random_state=42)
benign = data[data["ClinicalSignificance"] == "Benign"].sample(40, random_state=42)
patient = pd.concat([pathogenic, vus, benign])

# Give each variant a genotype: 0/1 (one copy) or 1/1 (two copies)
rng = np.random.default_rng(42)
patient["GT"] = rng.choice(["0/1", "1/1"], size=len(patient), p=[0.6, 0.4])
patient.loc[patient["ClinicalSignificance"] == "Pathogenic", "GT"] = "0/1"

# Sort by chromosome, then position, like a real VCF
order = {c: i for i, c in enumerate(STANDARD)}
patient["chrom_order"] = patient["Chromosome"].map(order)
patient = patient.sort_values(["chrom_order", "PositionVCF"])

with open("patient.vcf", "w") as f:
    f.write("##fileformat=VCFv4.2\n")
    f.write("##source=Simulated patient built from real ClinVar variants (practice only)\n")
    f.write("##reference=GRCh38\n")
    f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPATIENT1\n")
    for _, row in patient.iterrows():
        f.write(f"{row['Chromosome']}\t{int(row['PositionVCF'])}\t.\t"
                f"{row['ReferenceAlleleVCF']}\t{row['AlternateAlleleVCF']}\t50\tPASS\t.\t"
                f"GT\t{row['GT']}\n")

print(f"\nWrote patient.vcf with {len(patient)} variants")