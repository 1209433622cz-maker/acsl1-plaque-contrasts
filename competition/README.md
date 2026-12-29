# ACSL1 accounts for a larger share of monocyte than macrophage RNA and tracks inflammation in human carotid plaques

## Supplementary Code 2

Figure 5A–B, Figure S19C, Table S15 and M19. These comparisons are exploratory. The MIT license covers the Python scripts. The two TSV files contain study-level estimates calculated for the article. The 48 rows of studies.tsv and 12 rows of summary.tsv contain no gene lists, individual measurements, cell identifiers or source matrix entries. This archive does not grant rights to third-party materials.

## Offline checks

We tested Python 3.13.7 with the versions in requirements.txt. After installing those dependencies, run the following in this folder.

    python check.py

The expected output begins with PASS 204 aggregate checks. The check reconstructs study contrasts, interval centers, directional counts of contrasts, equal-study estimates and omissions, the two across-study P values and both BH families. It does not recalculate within-study intervals or record sign flips from aggregate rows. For those, use the count workflow. All paths are local.

For the two primary contrasts, the study-level test uses four equally weighted means. The smallest two-sided P value is 2/16. The separate family of eight within-study tests uses the input P values when recalculating BH adjustments. The paired RNA records do not establish independent donor identities. The analysis contains 9,105 monocytes and 27,528 macrophages. The additional Pauli macrophage series in Figure S19A–B is outside this comparison.

## Source data for the count workflow

Use Table S12 and M13 for source credits. Source labels must map by sample plus cell identifier. Use Table S2 record keys, the 26 records in the integrated human plaque atlas and seven Barcia Durán records. Pauli, blood, adjacent tissue and antibody libraries do not enter this comparison.

- https://cellxgene.cziscience.com/collections/db70986c-7d91-49fe-a399-a4730be394ac
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253902
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253903
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159677
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE210152
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246315
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE54666

Obtain gene memberships, platform mappings, adjustment weights and count matrices separately under the source terms. The code starts with aligned cells and feature indices. It does not infer missing annotations, train gene lists or reconstruct source filters. Exact recovery of the cell-level results depends on these inputs. See M4, M8, M9 and M15–M19. Table S2 contains captured target and library sums for checking input material.

## Input contract

    python from_counts.py input_folder new_empty_output_path

Use a new output path that does not exist. In input_folder supply manifest.tsv (tab-separated study and key columns, 33 unique keys). Each key names a subdirectory with three files.

- counts.npz is a scipy sparse cells-by-genes integer count matrix, nonnegative with no explicit zeros.
- calls.tsv has group (Mono or Mac) and fine (state) columns in the exact matrix row order. The input contains the two retained groups only.
- index.npz contains zero-based arrays. target is the scalar ACSL1 index. background contains 18,002 depth features. I contains the 143 inflammatory genes. L contains 60 lipid genes. sign gives their 30 positive and 30 negative directions in the same order. M02, M08, E61 and stress_broad give 20, 18, 61 and 1360 adjustment indices, respectively. Provide their weight vectors with the same names followed by _weight.

## Interpretation

I and L give the two record correlations or their means. IL is the program correlation after common adjustment in the corresponding base model. diff is I minus L, calculated before rounding. In absolute rows, I and L are absolute correlations. In mutual rows each correlation conditions on the other program. In state rows the design adds source state indicators. In pearson rows the expression and score values enter on their original transformed scales. Technical rows omit expression score covariates. For common ranks only, p and q give two-sided exact sign-flip tests and BH adjustments. Blank fields represent untested comparisons. A positive difference denotes a more positive association for I143. No test treats cells as independent participants. The positive_I and positive_L columns count positive values of the displayed component, which in the absolute model means nonzero magnitude.

from_counts.py produces records.tsv, studies.tsv and summary.tsv. The record file is for local review and is not distributed in this archive. Treatment exposure, protein, enzyme activity and fatty acid flux were not measured in the paired plaque analysis.
