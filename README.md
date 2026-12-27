# ACSL1 transcript fractions in human carotid plaques

**Version 1.0.0 · Supplementary Code 1**

This release accompanies “Monocytes have a higher ACSL1 transcript fraction than macrophages in human carotid plaques”. It compares two measurements in the same plaque RNA record. Which population contributes more captured ACSL1 molecules? In which population does ACSL1 account for a larger fraction of captured RNA?

## Reproduce the aggregate analysis

Download both ZIP files from [release v1.0.0](https://github.com/1209433622cz-maker/acsl1-plaque-contrasts/releases/tag/v1.0.0) and extract them into one empty directory. Alternatively, use the repository at tag v1.0.0. Run the following command in that directory with Python 3.10 or later.

    python -I -S reproduce.py . --out results.json

The script uses only the standard library, runs offline, and refuses to overwrite an existing output. Omit the output option to print JSON. To keep the archives separate, replace the dot with the directory that contains the three CSV files. See DATA.md for fields, credit and links to the original studies.

## Check the main result with Table S2 alone

Copy the text of Table S2 in the supplementary PDF into a UTF-8 text file. Preserve the order of columns, including unit labels and three-decimal differences. Spaces, tabs or newlines can separate fields.

    python -I -S reproduce.py --s2-text S2.txt --out primary.json

This mode reads no CSVs. It checks the differences against the four printed count columns and returns the paired contrasts, study summaries and exact tests. Cell totals and the fixed-cell analyses require the CSV files.

## Interpret the output

* **primary and units.** For each population calculate log2(1 + 1,000,000 × target UMIs / total RNA UMIs). Subtract the macrophage value from the monocyte value. In 31 of 33 paired units the difference is positive. Macrophages supply more target counts in 24 units, including 22 with a higher monocyte fraction. These calculations support the graphical abstract, Figure 3A–B and Table S2.
* **studies.** Figure 3C and Table S3 use nominal t intervals across units and exact two-sided sign flips of all unit contrasts within each study. Benjamini–Hochberg adjustment covers four tests. A separate study-level test enumerates all 16 sign patterns of the four study means. The equal-study mean is +0.642 with P = 0.125.
* **fixed and matched.** Figure 3F and Figure S6F concern the same 28,600 cells from 27 units. Under marker labels the mean within-unit difference is +0.360, while the contrast formed after pooling counts is −0.442. Each direction of reassignment contributes the average of its marginal changes when applied first and last. The four assignment contrasts per unit are inputs. Pooled effects are recalculated from the total counts for each label set.

The study unit is a plaque RNA record. The study does not establish independence of 33 participants. The files start after cell selection and classification. They do not support reconstruction of individual cells, raw sequencing, balancing, gene sets or the full figure suite. OpenAI Codex assisted with coding.

## Citation and license

Cite the associated study, the source studies in DATA.md and this [versioned release](https://github.com/1209433622cz-maker/acsl1-plaque-contrasts/releases/tag/v1.0.0). The MIT license in LICENSE applies to reproduce.py only. The data and upstream materials are outside that software license.
