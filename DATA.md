# Supplementary Data 1

**ACSL1 plaque contrasts · Version 1.0.0**

These three tables contain study-derived numerical summaries. A row represents a paired plaque RNA unit or a whole label set. Unit codes follow Table S2 and can be linked to the paper. They are not anonymous participant identifiers. No personal covariates, accession crosswalk, barcodes, cell-level measurements, annotation files or individual transition counts are supplied.

## Files

**paired.csv** contains 33 eligible units. The study column groups the two Bashore series together. The prefixes mono and mac refer to monocytes and macrophages. The suffix cells gives cell counts, target gives the sum of captured ACSL1 unique molecular identifiers (UMIs) and total gives the sum of all captured RNA UMIs for that population. Each population in the released comparison has at least 38 cells. The eligibility threshold was 30.

**fixed.csv** contains four calculated contrasts for each of 27 units. Each value is monocyte minus macrophage log2(CPM + 1), where CPM is counts per million RNA UMIs. The source_delta and marker_delta columns refer to the two complete assignments of the same cells. The mac_to_mono_only and mono_to_mac_only columns start from the source assignment and apply one direction of reassignment. The marker rule excludes ACSL1. A unit outside this subset has no row. Absence does not mean zero.

**pooled.csv** contains a single row per label set. The two rows summarize the same 28,600 cells across all 27 units. Count columns follow paired.csv. Do not sum the cell counts across rows. Total target and total RNA counts are conserved across assignments. Only the population split changes.

## Data sources

The following studies provided the public measurements. The links point to the original records.

* B — [Bashore et al.](https://doi.org/10.1161/ATVBAHA.123.320524), [GSE253902](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253902) and [GSE253903](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253903).
* AC — [Alsaigh et al.](https://doi.org/10.1038/s42003-022-04056-7), [GSE159677](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159677).
* P — [Dib et al.](https://doi.org/10.1038/s44161-023-00295-x), [GSE210152](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE210152).
* C — [Barcia Durán et al.](https://doi.org/10.1038/s44161-024-00563-4), [GSE246315](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246315).

Cell labels for the first three studies used the [integrated atlas of Traeuble et al.](https://doi.org/10.1038/s41467-025-63202-x), [CELLxGENE Plaque Atlas](https://cellxgene.cziscience.com/collections/db70986c-7d91-49fe-a399-a4730be394ac), dataset version ad9f52c0-054b-4dc5-944c-46c376a544cf. The fourth study used the original annotations.

## Scope of release

These calculated summaries are provided for public verification of the aggregate analyses in the accompanying study. Please credit the study and the original sources. The MIT software license does not cover these tables. No license to upstream files is granted here. Obtain those files directly from their providers and follow the [GEO notice](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html) and [CELLxGENE terms](https://cellxgene.cziscience.com/tos). Do not attempt participant identification.
