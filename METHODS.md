# Cell-level methods

**The fatty acid activation gene ACSL1 is enriched in monocytes and tracks myeloid inflammation in human carotid plaques**

The optional Python module cell_methods.py implements numerical steps for investigators with independently obtained inputs. It requires NumPy, SciPy and scikit-learn. Data access, feature harmonization, filtering, original annotations and preparation of adjustment scores precede these functions. Use the input specifications and supplementary methods M4–M6 and M14–M16 together. The module is not an automatic download or raw-read workflow.

## Cross-study label transfer

For each record, supply a study code, a Boolean source monocyte label and a sparse cell-by-gene count matrix. Use a common column order. Start with source-labeled monocytes and macrophages. Remove ACSL family genes, the 143 inflammatory genes, lipid mediators, adjustment genes, prespecified programs, lineage markers, earlier classifier predictors, technical exclusions, and gene symbols starting with MT-, RPL or RPS before computing classifier depth. The analysis used 17,145 eligible features.

Call transfer(records, held_studies) once with Barcia Durán as the held study and once with the other three studies held together. Training assigns equal weight to studies, records per study and classes per record. Keep the 200 largest absolute between-class differences with balanced detection at least 2%. The training means and standard deviations with a 0.25 floor define the transformation in both groups. A logistic model uses C = 0.01, L2 regularization, the lbfgs solver and a threshold of 0.5. Source labels for held studies are not used in fitting.

Call contrast for each assignment using full RNA depth. Eligibility requires at least 30 cells per population. For the three-way comparison, pass the same Boolean inclusion mask under each assignment. This mask retains the cells eligible for the eight-marker comparison. Do not recompute it using transferred labels.

## Correlations and contribution analysis

For the family and mediator models, scaled_counts uses natural log1p after scaling to 10,000 with a common depth background of 18,050 genes. Within a record and population, design constructs an orthogonal basis for depth, detected genes, quadratic terms, the interaction and the supplied myeloid, exposure and stress scores. Supply normalized gene columns in a common cell order. Family correlations require at least ten detected cells per tested gene. Mediator tests use the group expression mean and retain zero counts. See Table S10 for the two adjustment models.

For matched_sets, use log(mean detection + 0.00001) and log(mean expression + 0.00001) for background and target genes. Average records within each study and population first. Seeds equal 95000 + 100 times the zero-based study index in the order Bashore, Alsaigh, Dib and Barcia Durán, plus 10 times the population index (monocyte 0, macrophage 1), plus 1 for PG or 2 for LT. Sample 999 sets. Use the same draws in both adjustment models.

For contributions, provide the separately normalized ACSL1 vector and 143 gene columns with the population-specific design in M8 and M16. Each component uses the norm of the full score. The components sum to the partial correlation. Select leaders by averaging each gene across the three training study means. Pass the held study residuals and selected indices to remove_leaders, which normalizes the remaining score again. A sum of residual contributions and a recalculated correlation answer different questions.
