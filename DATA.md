# Supplementary Data 1

**ACSL1 accounts for a larger share of monocyte than macrophage RNA and tracks inflammation in human carotid plaques**

These CSV files contain numerical summaries calculated for this study. A unit code refers to a paired plaque RNA record. A record does not establish a unique donor. Blank estimates indicate insufficient observations. Zeros are numerical measurements. The two populations are mono (monocytes) and macro or mac (macrophages).

## Paired comparisons

* paired.csv gives cell counts, captured ACSL1 molecules (target) and all captured RNA molecules (total) by population in 33 records. Eligibility required at least 30 cells per population.
* fixed.csv gives differences in log2(CPM + 1) under the source and marker labels and under each one-direction reassignment in 27 records. CPM means counts per million RNA molecules.
* pooled.csv gives counts after pooling the same 28,600 cells under each of the two assignments. Never add the cell counts across assignments.

## Classification

* transfer.csv gives paired differences in 33 records before and after cross-study transfer. A blank indicates a failed minimum cell count.
* marker_detection.csv gives pooled numbers of cells and detection fractions for eight withheld markers by joint label. Mo and Ma denote monocytes and macrophages.
* shared.csv gives population CPM and fractional RNA weights for each record under source, marker and transferred labels. Weights sum to one within assignment and population. Renormalize the retained weights when omitting a record or study.

## Correlations

* family.csv gives study means of the target and comparator partial correlations on exactly the records eligible for both genes. Positive counts refer to target minus comparator above zero. Each population contributes four comparisons, including ACSL6 when detection is sparse.
* mediators.csv gives the study means of correlations with individual genes, programs and omission scores. The plus_I143 indicator denotes additional adjustment for the inflammatory score. The twelve study-level tests cover PLA2G4A, prostaglandins (PG) and leukotrienes (LT) in two populations under each model. The other rows are descriptive.
* matched.csv gives 999 matched-set mean correlations for each of 32 study, population, program and adjustment combinations. No control gene lists are included.
* contributions.csv gives mean contributions by population, study and component on the original correlation scale. Named components correspond to labels in Figure 5. Other components use consistent codes across studies. Module 0 indicates insufficient coverage for clustering. All components enter the ranking and the denominator.
* scores.csv gives study means of the full inflammatory correlation and its cell-level refit after removing the leading 15 genes chosen outside that study. The latter requires a new variance denominator.

Two-sided sign flips use all 16 sign patterns of four study means. Benjamini–Hochberg adjustment uses separate families of 8, 12 and 32. Missing study tests count as one for adjustment and are reported as null in JSON. These summaries reproduce numerical comparisons without distributing cell barcodes, expression matrices, individual cell labels or curated gene sets.

## Data sources

The following studies provided the public measurements. The links point to the original records.

* B — [Bashore et al.](https://doi.org/10.1161/ATVBAHA.123.320524), [GSE253902](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253902) and [GSE253903](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253903).
* AC — [Alsaigh et al.](https://doi.org/10.1038/s42003-022-04056-7), [GSE159677](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159677).
* P — [Dib et al.](https://doi.org/10.1038/s44161-023-00295-x), [GSE210152](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE210152).
* C — [Barcia Durán et al.](https://doi.org/10.1038/s44161-024-00563-4), [GSE246315](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246315).

Cell labels for the first three studies used the [integrated atlas of Traeuble et al.](https://doi.org/10.1038/s41467-025-63202-x), [CELLxGENE Plaque Atlas](https://cellxgene.cziscience.com/collections/db70986c-7d91-49fe-a399-a4730be394ac), dataset version ad9f52c0-054b-4dc5-944c-46c376a544cf. The fourth study used the original annotations.

## Conditions of use

These calculated summaries are provided for public verification of the aggregate analyses in the accompanying study. Please credit the study and the original sources. The MIT software license does not cover these tables. No license to upstream files is granted here. Obtain those files directly from their providers and follow the [GEO notice](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html) and [CELLxGENE terms](https://cellxgene.cziscience.com/tos). Do not attempt participant identification.

## Candidate rules and myeloid coverage

* candidates.csv has one row per uniquely mapped gene meeting BH q < 0.05 in the 48 h nominal EC5 comparison of 8:2 Cl-PFESA with vehicle. Sign denotes the culture direction. Artery 1 and 2 are our regional models in Pauli and GSE43292. P is the nominal model P value (blank if unavailable). The agree and bh flags require shared direction with culture and transcriptome-wide q < 0.05, respectively. Missing measurements pass neither criterion. More counts the other five EC5/EC10 contrasts with concordant significant responses. Screen records our BH decision (hit, other or missing). It contains no original screen scores, P values or screen table.
* myeloid.csv summarizes 24 populations from eight records with at least 30 cells in each group (N neutrophils, Mo monocytes, M macrophages). Cells, target, total and detected give population size, ACSL1 UMIs, all RNA UMIs and cells with any ACSL1. Depth_n and depth_detected restrict those cell counts to at least 500 UMIs. Expected_detection and expected_count are mean hypergeometric detection probability and mean expected target count at 500 UMIs. These expectations do not require random draws. The eight records are part of paired.csv. The 18 other shared-atlas records fall below the neutrophil threshold. The seven Barcia Durán records have no shared atlas label for this comparison.

Source links and attribution for derived model summaries include [GSE313992](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE313992), [N. D’Alessandro et al., exposure metadata](https://doi.org/10.5281/zenodo.17985510), [Technical University of Munich, Helmholtz Center Munich, F. Peymani and H. Prokisch, raw bulk counts](https://doi.org/10.5281/zenodo.17454209), [GSE43292](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE43292) and [Haney et al., Supplementary Table 3](https://doi.org/10.1038/s41586-024-07185-7). The two Zenodo sources are credited under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We fitted differential models and classified results. Obtain all original matrices, cell identifiers, screen files, coordinates and third-party annotations from their providers.
