import pandas as pd

# Inheritance patterns for genes we care about.
# Real pipelines get these from curated sources such as OMIM or Genomics England PanelApp.
INHERITANCE = {
    "NF1": "Dominant",
    "CHD2": "Dominant",
    "BRCA1": "Dominant",
    "BRCA2": "Dominant",
    "SGSH": "Recessive",
    "CFTR": "Recessive",
    "HBB": "Recessive",
}

# 1. Read the patient VCF (comment="#" skips the header lines)
vcf = pd.read_csv("patient.vcf", sep="\t", comment="#", header=None,
                  names=["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "GT"],
                  dtype={"CHROM": str})
vcf["key"] = vcf["CHROM"] + ":" + vcf["POS"].astype(str) + ":" + vcf["REF"] + ":" + vcf["ALT"]
print(f"Patient VCF: {len(vcf)} variants\n")

# 2. Scan ClinVar, keeping only rows that match a patient variant
COLUMNS = ["GeneSymbol", "ClinicalSignificance", "ReviewStatus", "PhenotypeList",
           "Assembly", "Chromosome", "PositionVCF", "ReferenceAlleleVCF", "AlternateAlleleVCF"]
pieces = []
for chunk in pd.read_csv("variant_summary.txt.gz", sep="\t", usecols=COLUMNS,
                         chunksize=200_000, low_memory=False, dtype={"Chromosome": str}):
    chunk = chunk[chunk["Assembly"] == "GRCh38"]
    chunk["key"] = (chunk["Chromosome"] + ":" + chunk["PositionVCF"].astype(str) + ":"
                    + chunk["ReferenceAlleleVCF"].astype(str) + ":"
                    + chunk["AlternateAlleleVCF"].astype(str))
    pieces.append(chunk[chunk["key"].isin(vcf["key"])])
    print("Scanned another chunk...")

matches = pd.concat(pieces).drop_duplicates(subset="key")

# 3. Join the ClinVar information onto the patient variants
annotated = vcf.merge(matches, on="key", how="left")


# 4. Give each variant a simple flag
def flag(sig):
    if pd.isna(sig):
        return "NOT IN CLINVAR"
    s = sig.lower()
    if "conflicting" in s:
        return "CONFLICTING"
    if "pathogenic" in s:
        return "PATHOGENIC"
    if "uncertain" in s:
        return "VUS"
    if "benign" in s:
        return "BENIGN"
    return "OTHER"


annotated["Flag"] = annotated["ClinicalSignificance"].apply(flag)
annotated["Condition"] = annotated["PhenotypeList"].fillna("").str.split("|").str[0].str[:45]

# 5. Add zygosity and inheritance, then interpret
annotated["Zygosity"] = annotated["GT"].map({"0/1": "Het (1 copy)", "1/1": "Hom (2 copies)"}).fillna("Unknown")
annotated["Inheritance"] = annotated["GeneSymbol"].map(INHERITANCE).fillna("Unknown")


def interpret(row):
    if row["Flag"] != "PATHOGENIC":
        return ""
    if row["Inheritance"] == "Dominant":
        return "Likely affected (dominant: one copy is enough)"
    if row["Inheritance"] == "Recessive":
        if row["GT"] == "1/1":
            return "Likely affected (recessive: two copies)"
        return "Carrier (recessive: only one copy)"
    return "Check inheritance (gene not in list)"


annotated["Interpretation"] = annotated.apply(interpret, axis=1)

# 6. Summary, with the most important variants first
order = {"PATHOGENIC": 0, "CONFLICTING": 1, "VUS": 2, "OTHER": 3, "BENIGN": 4, "NOT IN CLINVAR": 5}
annotated["rank"] = annotated["Flag"].map(order)
annotated = annotated.sort_values(["rank", "CHROM", "POS"])

print("\nSummary:")
print(annotated["Flag"].value_counts().rename_axis(None).to_string())

print("\nPathogenic variants:")
path_cols = ["GeneSymbol", "Zygosity", "Inheritance", "Interpretation", "Condition"]
print(annotated[annotated["Flag"] == "PATHOGENIC"][path_cols].to_string(index=False))

print("\nVariants of uncertain significance (noted, not acted on):")
print(annotated[annotated["Flag"] == "VUS"][["GeneSymbol", "Zygosity", "Condition"]].to_string(index=False))

save_cols = ["CHROM", "POS", "REF", "ALT", "GT", "GeneSymbol", "Flag", "Zygosity",
             "Inheritance", "Interpretation", "Condition", "ClinicalSignificance", "ReviewStatus"]
annotated[save_cols].to_csv("annotated_patient.csv", index=False)
print("\nSaved full results to annotated_patient.csv")