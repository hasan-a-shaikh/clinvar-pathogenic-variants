# Exploring ClinVar from the Linux command line (WSL / Ubuntu)
# Run from the folder containing variant_summary.txt.gz

# List files with readable sizes
ls -lh

# Show the column names, numbered
zcat variant_summary.txt.gz | head -n 1 | tr '\t' '\n' | cat -n

# Keep only gene (5), classification (7) and genome build (17)
zcat variant_summary.txt.gz | head -n 6 | cut -f5,7,17

# Count every row in the file (9,356,508 lines including the header)
zcat variant_summary.txt.gz | wc -l

# Count rows mentioning BRCA1 (31,800)
zcat variant_summary.txt.gz | grep -w BRCA1 | wc -l

# Validation: pathogenic/likely pathogenic BRCA1 on GRCh38
# Matches the Python result of 4,484
zcat variant_summary.txt.gz | awk -F'\t' '$5=="BRCA1" && $17=="GRCh38" && $8==1' | wc -l