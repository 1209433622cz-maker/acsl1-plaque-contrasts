# The fatty acid activation gene ACSL1 tracks inflammation in human carotid plaque monocytes and macrophages

Supplementary Code 3 accompanies Figures 5, S20 and S21 and Tables S16 and S17. Python scripts are MIT licensed. The license does not extend to third-party data or gene collections. This offline supplement contains authors’ aggregate estimates only.

## Aggregate checks

Use the dependency versions in requirements.txt and run

    python check.py

This enumerates four study sign tests, recalculates BH for both tissue tests, compares reconstructed enrichment scores with fitted scores, checks the paired regional intervals and multiplicity, and summarizes gene draws. The main tissue models, permutation estimates and cell-level analyses require additional inputs. Rows in draws.tsv are study-weighted means over 33 records, not patients.

## Cell count analysis

    python counts.py INPUT NEW_OUTPUT

Use the same input contract as Supplementary Code 2 and M19. Keep all rows in their original order. The directory contains manifest.tsv with study and key. Each key has a directory with counts.npz (cells by genes CSR), calls.tsv (group, Mono or Mac) and index.npz. Supply zero-based columns for background, target, I, L and direction vector sign (+1 or -1) and the four module index vectors M02, M08, E61 and stress_broad with corresponding _weight vectors. Column indices can vary by platform. The order of I and L members must be identical across all records, using original I143 order and L60 training order. Opaque output labels I001–I143 and L01–L60 denote these positions. Changing order changes the random subsets and technical splits. The script requires separately authorized labels, program definitions, weights and count matrices. It neither obtains those files nor assigns cells. See M8, M9, M12–M13, M19 and M21–M22. Do not distribute record outputs without checking source permissions.

I = I143, F = fixed I60, J = local I60, L = signed L60, U = induced, V = repressed in training, used unsigned. The comparison subtracts L60. The strict filter combines coverage, sufficient split correlations and proximity. Aggregate matching.tsv omits individual study cells. A missing study-balanced mean means that not all four studies were retained.

## Tissue analysis

    python tissue_checks.py INPUT NEW_OUTPUT

This optional script accepts precomputed, authorized TSV files. bike.tsv has the four matched rank columns ACSL1_Plaque, ACSL1_PBMC, I143_Plaque, I143_PBMC for 96 people. bike_ranks.tsv gives ACSL1_rank, I143_rank, myeloid_rank, material, control, age_rank and smc_rank for each material and adjustment sample. bikeadjust.tsv requires material, control, n and expected rho as in the aggregate bike.tsv. iphdonor.tsv contains one segment difference per row with ACSL1, myeloid, smc and Boolean IPH_only and FCA_only. iph.tsv is the provided check table. This script verifies estimates using ranks and differences, not raw arrays. For the tissue rankings use the models in M20. The two paired CAMERA columns with and without the anchor in the GSEA ranking share one CAMERA fit.

Tissue source studies include GSE43292, GSE21545 and GSE163154 at https://www.ncbi.nlm.nih.gov/geo/ and Pauli et al. as cited in the manuscript. Other cell sources and identifiers appear in Table S12. No individual-level data, signature members or external identifiers are bundled.
