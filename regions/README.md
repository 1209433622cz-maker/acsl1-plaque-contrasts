# The fatty acid activation gene ACSL1 tracks inflammation in human carotid plaque monocytes and macrophages

## Regional plaque proteins and a separate myeloid state comparison

With Python 3.13.7 and requirements.txt, run python check.py. The offline check reconstructs regional denominators, verifies differences and recalculates Benjamini–Hochberg adjustments across all 117 tests per endpoint and matching rule. Other tests carry neutral codes. Intervals and bootstrap probabilities are supplied estimates. The paired correlations use processed protein abundances, including imputations. Neither the missing sample IDs nor a complete-case estimate can be recovered from regional coverage counts. The targeted deletion curves are stress tests.

## Optional source reanalysis

Use separate local directories INPUT and OUTPUT. Commands create local intermediates that must stay under the source terms.

* Download Supplementary Table 2 and Fig. 2 source data from https://doi.org/10.1038/s44161-026-00827-1 to INPUT. Keep filenames ending MOESM2_ESM.xlsx and MOESM4_ESM.xlsx. The files are also at https://pmc.ncbi.nlm.nih.gov/articles/PMC13368601/ . Run python regions.py INPUT OUTPUT and python panel.py INPUT OUTPUT. The single-pair model uses 308 background proteins. The 84 comparisons share 306 after excluding all tested candidates. Compare regional.tsv, panel84.tsv and coverage.tsv. Source deposit PXD060482.
* Download GSE353275_RAW.tar from https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE353275 and extract the 36 compressed files directly under INPUT/GEO. Run python myeloid.py INPUT OUTPUT after supplying study gene definitions as tab-separated files under INPUT. panel102.tsv needs Ensembl, panel76.tsv needs ensembl_gene_id, candidates.tsv needs symbol and ensembl_id, and mapping.tsv needs symbol and ensembl_gene_id for the nine markers listed in the script. Use unversioned Ensembl gene IDs. The analysis requires the original 102 and 76 definitions with union size 172 and the same 117 tests. Request the definition tables from the authors subject to source terms. No gene sets, private label checks, individual observations or raw counts are bundled. Compare the ACSL1 rows of geo_summary.tsv. Detection differences are percentage points. The full-input workflow requires more than the public summaries.
* See the article supplement for inclusion and inference. The MIT license covers our independent software. Original data, identifiers and collections retain their source terms.
