# ACSL1 expression in human carotid plaques

This repository accompanies “Monocytes show higher relative ACSL1 expression than macrophages in human carotid plaques”. It compares relative expression with total captured counts in paired monocyte and macrophage populations. A plaque RNA record is the analysis unit. Some donors may have contributed to more than one record.

## Reproduce the reported comparisons

Use the [archived release](https://github.com/1209433622cz-maker/acsl1-plaque-contrasts/releases/tag/v1.1.0) or the journal attachments. Extract Supplementary Code 1 and Supplementary Data 1 together. From that directory run both commands with Python 3.10 or later. Both scripts use the standard library and work offline. Output files must be new.

    python -I -S reproduce.py . --out paired.json
    python -I -S extended.py . --out comparisons.json

* **Figure 3 and Tables S2–S3.** The first command calculates log2(1 + 1,000,000 × ACSL1 UMIs / RNA UMIs) in each population. A positive difference favors monocytes. It reports record and study estimates, exact tests, count concordance, marker reassignments and pooling effects.
* **Figure 3F, Figure S13 and Table S8.** The second command checks the effect of changing labels on the same cells. Compare the mean paired difference with the contrast after pooling. The study and unit fields give leave-one-out results.
* **Figure 5C–G, Figure S14 and Tables S9–S11.** The second command compares family members on matched records, evaluates mediator programs, corrects three test families, and selects inflammatory contributors separately for each held-out study. The remaining-score correlations come from cell-level refits. The script reads their study means separately.
* **Table S2 alone.** Save the table text from the supplement as UTF-8 with its column order intact. Run the command below. This mode needs only the four count columns, record codes and displayed table entries. Cell totals and reassignment results require the CSVs.

    python -I -S reproduce.py --s2-text S2.txt --out primary.json

## Measurement and scope

The transfer analysis uses the same four studies. It tests sensitivity to classification. The family comparisons describe associations with a transcript score. They do not estimate lipid flux or the effects of exposure. Three studies train each gene ranking and a fourth evaluates it. Overlap of training studies limits independence across folds.

[Data definitions and original studies](DATA.md) describe the aggregates and their sources. [Cell-level methods](METHODS.md) describes the optional numerical functions in cell_methods.py. The two offline commands start from summary measurements. They do not download or reconstruct individual cells.

The MIT license applies to the three Python files. Please credit the originating studies when using results. Source repositories retain their own terms.
