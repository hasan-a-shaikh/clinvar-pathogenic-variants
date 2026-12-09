# ClinVar pathogenic variant analysis

A short Python project analysing pathogenic and likely pathogenic variants in ClinVar (GRCh38).

## What I did
- Read the full ClinVar variant summary file in chunks using pandas
- Filtered to GRCh38 and pathogenic / likely pathogenic variants
- Counted variants per gene and plotted the top 20

![Top 20 genes](top20_genes.png)

## Findings
After filtering to the GRch38 genome build, ClinVar contained 411,433 variants classified as pathogenic or likely pathogenic by atleast one lab and the 3 genes with the most variants were TTN (6,496), NF1 (6,118) and BRCA2 (5,940)

There are things that can explain which genes are on top. The first in gene size because TTN, NEB, DMD, USH2A are very large genes, so there is more DNA where damage can happen. The second is how often the genes are tested, genes like BRCA1,BRCA2 and the Lynch syndrome genes (MLH1,MSH2 and MSH6) ar eon routine NHS cancer panels, so they are sequenced in huge numbers of patients resulting in more variants being found.

Then i looked at 4 well known genes, BRCA2 had 5,940 pathogenic variants and 64% of them had a high confidence review, most were deletions which usually shift the reading frame and stop the protein working. BRCA1 had 4,484 pathogenic variants. TP53 had 1,400 pathogenic variants, but only 35% were high-confidence, and most were single-letter changes. This fits with TP53's known "hotspot" mutations, which produce a faulty protein rather than none at all. CFTR had 1,754 pathogenic variants, about half of them high-confidence, and most were also single-letter changes.

One limitation is that the number of variants in a gene says nothing about how common each variant is in patients. For example, CFTR has far fewer variants than TTN, but a single CFTR variant, F508del, causes most cases of cystic fibrosis in the UK. The counts are also affected by testing bias, and they include variants that only one lab has called pathogenic, so some may be wrong.

## Gene report tool

`gene_report.py` is an interactive command-line tool. Type any gene name and it prints a short report, then saves it to the `reports/` folder.

Each report shows:
- the number of pathogenic / likely pathogenic variants
- how many have a high-confidence review (expert panel or multiple labs agreeing)
- the top linked conditions
- the classification breakdown and the most common variant types

`make_gene_data.py` prepares the data file the tool uses (run it once first).

Example: HBB is dominated by beta thalassaemia variants, while sickle cell disease barely appears, because it is caused by essentially one variant (HbS). This shows that a variant count doesn't reflect how common a disease is.

Example reports for CFTR, BRCA1 and HBB are in the `reports/` folder.

## Command-line validation (Linux)

Using WSL (Ubuntu), I explored the raw ClinVar file with standard Linux tools (`zcat`, `head`, `cut`, `grep`, `awk`, `wc`). The commands are in `linux_commands.sh`.

- The file has 9,356,507 rows (about 4.7 million variants, each listed for both GRCh37 and GRCh38)
- 31,800 rows mention BRCA1, across all classifications and both builds
- A single `awk` filter reproduced the Python result of 4,484 pathogenic/likely pathogenic BRCA1 variants on GRCh38, independently validating the analysis

## Tools
- Python 3.15
- pandas 3.1.2
- matplotlib 3.11.2
- Linux command line (Ubuntu on WSL): zcat, grep, awk, cut, wc