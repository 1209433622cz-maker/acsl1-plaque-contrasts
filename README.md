# The fatty acid activation gene ACSL1 tracks inflammation in human carotid plaque monocytes and macrophages

This repository accompanies the analysis of monocytes and macrophages in human carotid plaques. The study measures transcript abundance. Fatty acid activation describes the function of the encoded enzyme. The paired analysis compares the fraction of captured RNA assigned to ACSL1 with the number of ACSL1 molecules captured from each population. The inflammatory analysis measures within-population associations. Each unit represents one plaque RNA record. A donor may have contributed more than one record.

## Reproduce the reported comparisons

Use the [code and data](https://github.com/1209433622cz-maker/acsl1-plaque-contrasts/releases/tag/plaque-regions) or the journal attachments. Extract Supplementary Code 1 and Supplementary Data 1 together. From that directory run all three commands with Python 3.10 or later. All three commands use the standard library and work offline. Run in a fresh folder so the output names are available.

    python -I -S reproduce.py . --out paired.json
    python -I -S extended.py . --out comparisons.json
    python -I -S context.py . --out context.json

* **Figure 3 and Tables S2–S3.** The first command calculates log2(1 + 1,000,000 × ACSL1 UMIs / RNA UMIs) in each population. A positive difference favors monocytes. It reports record and study estimates, exact tests, count concordance, marker reassignments and pooling effects.
* **Figure 3, Figure S13 and Table S8.** The second command checks the effect of changing labels on the same cells. Compare the mean paired difference with the contrast after pooling. The study and unit fields give leave-one-out results.
* **Figure 5, Figure S14 and Tables S9–S11.** The second command compares family members on matched records, evaluates mediator programs, corrects three test families, and selects inflammatory contributors separately for each held-out study. The remaining-score correlations come from cell-level refits and enter the script as study means.
* **Figures 1 and 2 and Tables S13–S14.** The third command reconstructs sequential and joint arterial rules, Holm correction across 74 candidates, the retrospective screen intersection, neutrophil contrasts, and paired results after omitting the eight records. The arterial rules share data.
* **Table S2 alone.** Save the table text from the supplement as UTF-8 with its column order intact. Run the command below. This mode needs only the four count columns, record codes and displayed table entries. Cell totals and reassignment results require the CSVs.

    python -I -S reproduce.py --s2-text S2.txt --out primary.json

## Compare inflammation and lipid response in the same cells

For Figure 5A–B, Figure S19C and Table S15, use the separate Supplementary Code 2 archive or the competition folder in this repository. Extract Code 2 in its own directory. It includes its own README, three scripts, a dependency file and two study-level tables. Do not merge it with the other ZIP files. The following commands assume a fresh virtual environment with Python 3.13. Run them inside that directory.

    python -m pip install -r requirements.txt
    python check.py

The offline check recomputes the difference between the I143 and L60 partial rank correlations, study weighting, study omissions, exact two-sided study sign flips and both multiple-testing adjustments. The reference output is 204 numerical checks. Positive differences favor a more positive correlation with I143. Mean differences across four studies were +0.11166 for monocytes and +0.08952 for macrophages. Both exact P values were 0.125. This exploratory comparison uses the 33 paired RNA records from Figure 3.

The [input specification](https://github.com/1209433622cz-maker/acsl1-plaque-contrasts/tree/plaque-regions/competition) describes the separate count workflow. It starts from independently obtained and aligned matrices, source labels, program definitions and weights. These inputs are not bundled. The study-level files cannot reconstruct record-level measurements or estimate within-study intervals from scratch.

## Read the paired plaque results

The comparison uses 33 paired RNA records from four studies. Macrophages yielded more ACSL1 counts in 24 records. In 22 of those 24, the fraction of captured RNA attributable to ACSL1 was higher in monocytes. Figure 3 distinguishes total counts, mean counts per cell and transcript fractions. The color matrix in the graphical abstract uses those same comparisons. Its mean partial correlations give each study equal weight. The four-study contrasts are exploratory.

## Measurement and scope

For the common adjustment in the ACSL family comparison, the correlation with the inflammatory score is positive in both cell populations in all 33 source-labeled records. The gene contribution analysis uses population-specific adjustments. The matched gene-set analysis uses its own eligibility criteria. The study-level tests use four studies. The number of distinct donors underlying the 33 records remains unresolved.

The transfer analysis uses the same four studies. It tests sensitivity to classification. The family comparisons describe associations with a transcript score. The plaque studies measured neither individual PFAS exposure nor lipid flux. The scripts start from calculated summaries. The optional source_methods.py supports atlas, culture and screen checks from locally prepared inputs. For culture contrasts and design information, see the original data sources and the supplementary methods. Three studies train each gene ranking and a fourth evaluates it. Overlap of training studies limits independence across folds.

[Data definitions and original studies](DATA.md) describe the aggregates and their sources. [Cell-level methods](METHODS.md) describes the optional numerical functions in cell_methods.py. The three offline commands start from summary measurements. They do not download or reconstruct individual cells.

For a reproducible citation, use the release link above and include the archive checksums. The MIT license covers the independent Python scripts in Code 1 through Code 5. It does not license third-party data or gene sets. Please credit the originating studies when using results. Source repositories retain their own terms.

## Inflammation, cell states and plaque regions

For each additional archive, extract to its own directory, install its requirements in a clean environment and run python check.py there. Read the directory README before attempting source-level runs.

* competition (Code 2) compares inflammatory and signed lipid scores on matched inputs.
* scores (Code 3) separates induced and repressed arms and checks tissue analyses.
* sensitivity (Code 4) examines composition, matched scores and state projection.
* regions (Code 5) checks 100 paired plaque regions and the nine eligible GSE353275 samples. See Figures S24 and S25. Regional protein correlations describe bulk tissue. The lipid-state comparison measures transcript detection after matching. The analysis uses a different dataset from the 33 paired records.

Only independent scripts, documentation and author-calculated summaries are distributed here. Underlying data remain with the source repositories. Each release contains a checksum manifest.
