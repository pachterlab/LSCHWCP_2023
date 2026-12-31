# Corrections

Figure numbers refer to [Luebbert et al., *Nature Biotechnology* **44**, 100–109 (2026)](https://doi.org/10.1038/s41587-025-02614-y).

The exact code lines for both errors, and the script used for the refit, are under [Detailed error descriptions](#detailed-error-descriptions).

### Figure 6 and Extended Data Figures 9–10

The two errors below occurred when we asked whether host gene expression could predict which cells contained viral sequences. The models used the viral detections as labels. Neither error changes which sequences were detected or which cells were called positive.

**Donor and time point.** The [training code](../Notebooks/Figure_8/Figure_8bc/logisticRegression.py#L272-L291) grouped cells by class but kept donor and time point in the original order. Shuffling both tables together preserved the mismatch. In the highly variable gene models with covariates, [791,094 of 1,211,616 training rows](training_rows.csv) (65.3%) had the wrong donor, time point, or both. Cells recur across runs and models.

The models without these covariates avoided the mismatch. In [Figure 6c](Fig_6bc.csv), the all-gene models without donor or time point achieved mean accuracies of 74.8% (u10), 81.5% (u102540) and 83.7% (u11150). For each of the six IDs shown, the two all-gene rows differ by less than 0.7 percentage points.

**The models have now been refit.** All six configurations were refit across the same six random seeds with the alignment corrected. [Figure 6c](Fig_6bc.csv) and [Extended Data Fig. 9a](Extended_Data_Fig_9a.csv) carry the archived and the refit values side by side. Correcting the alignment moves the all-gene models with covariates by at most 0.24 percentage points and the highly variable models with covariates by at most 4.27 (u39566, 55.3% to 59.6%). The two rows without covariates are unchanged. As a check on the refit, those two rows reproduce the archived models closely: across the six seeds and six IDs, the largest difference in mean accuracy is 0.0070 percentage points. The mismatch could not reach them.

**Gene labels.** An off-by-one error in the [export](../Notebooks/Figure_8/Figure_8bc/plot_logistic_regression_results.ipynb) assigned the intercept to the first gene, the first gene’s coefficient to the second gene, and so on, omitting the last coefficient. This happened after prediction and left the scores unchanged. The [relabelled table](archived_weights_relabelled.csv) restores all 2,822 genes in each of seven series but still reflects the original fits. The [highly variable](refit_logreg_hv_gene_weights.csv) and [all-gene](refit_logreg_all_gene_weights.csv) refit tables carry the same seven series from the refitted models, with the gene labels corrected.

**The gene lists and enrichment have now been regenerated.** Using the refit weights with the thresholds and background described in the Methods, no GO term reaches significance for any of the four series ([Extended Data Fig. 10b](Extended_Data_Fig_10b.csv), [refit panel](Extended_Data_Fig_10b_refit.pdf)). The same holds when the original fits are used with the labels restored, so the enrichment result followed from the labelling rather than from the fits.

### What the refit changes

| Published claim | Where | After correction |
| --- | --- | --- |
| u10, u102540, u11150 predicted at >70% accuracy | Fig. 6b | **Holds** — 75.0 / 82.1 / 83.9%, from 75.0 / 82.1 / 83.7% |
| u11150 sensitivity decreased when covariates included | Extended Data Fig. 9a | **Holds** — 80.8 to 80.3% (all genes), 54.2 to 52.3% (HV) |
| Scrambled labels drop prediction to chance | Fig. 6b,c | **Holds** — balanced accuracy 48–55% |
| Accuracy values in the heatmap | Fig. 6c | **Changes, but no claim turns on it.** All-gene + Cov moves at most 0.24 pp (largest: u11150 83.7 to 83.9%). HV + Cov moves more: u39566 55.3 to 59.6%, u11150 77.3 to 79.2%. No cell crosses the 70% line the Results claims rest on, and the three chance-level viruses stay there. Both rows without covariates are identical |
| The gene-level analysis: u10's enriched GO terms, u11150's CTSL and its two terms, u102540's inflammatory terms, and the genes named in the Results (FCN1, MAPK11, CTSL, CD14) | Extended Data Fig. 10a,b | **Fails.** The paper reported only u10's three terms as significant (adj. P = 0.0076, 0.0076, 0.0248) and stated explicitly that the P values for u11150 and u102540 were not significant; the refit reproduces that characterisation. What changes is that u10's three terms no longer reach significance once labels are restored, and that the genes behind all of them drop out: CTSL carried both u11150 terms alone, and they disappear from the output entirely; CD14 and RGCC drop from u102540's, which fall from rank 5 and 7 to 110 and 109 of about 180, leaving SLAMF1. None of the four named genes appears in the corrected lists. Both panels are redrawn: [Extended Data Fig. 10a](Extended_Data_Fig_10a_refit.pdf) with the same thresholds but different genes passing, and [Extended Data Fig. 10b](Extended_Data_Fig_10b_refit.pdf) with no term crossing P = 0.05 |

### Detailed error descriptions

`Notebooks/Figure_8/Figure_8bc/logisticRegression.py` line 289 selects the covariate rows with a boolean mask, which returns them in the original matrix order, while line 277 stacks the gene block positives-first. In `plot_logistic_regression_results.ipynb` cell 44, `results_dict['weights'][ind, :num_genes]` takes column 0, the intercept (written at lines 441-443), in place of the last gene, shifting every label by one; it should read `[ind, 1:num_genes + 1]`. [logisticRegression_refit.py](logisticRegression_refit.py) is the script used for the refit, with both corrected and marked `CORRECTION`.

### Other corrections

- [Figure 2a](Fig_2a.csv). The first panel skipped a measured case mistaken for a control. The reported correlation uses 22 of 23 cases. The last panel shows 18 samples, while the caption says 19.
- [Figure 2b](Fig_2b.csv). The archived species table gives 287,137 correct assignments out of 296,561 (96.82%). The text reports 96.76%.
- [Figure 4c](Fig_4c.csv). Each bar shows the distribution of cell–ID detections across categories within an order. The Results on page 107 describe fractions of reads within a category.
- [Figure 6b](Fig_6bc.csv) and [Figure 6c](Fig_6c.pdf). The three rightmost mean accuracies in Fig. 6b exceeded the stated 50% benchmark (56.4%, 60.1%, 59.2%). These means alone do not establish statistical significance. Because the test sets contained many more negative than positive cells, accuracy should be read alongside sensitivity and specificity in Extended Data Fig. 9a. In Fig. 6c the fourth entry in the bottom row should read **55.3%** in place of 53.3%; the refit gives 59.6% for that entry.
- [Extended Data Figure 8c](Extended_Data_Fig_8c.pdf). Extended Data Fig. 7b of the [preprint (v3)](https://www.biorxiv.org/content/10.1101/2023.12.11.571168v3.full.pdf) and the saved notebook plots show separate masked and unmasked counts. The version in Nature Biotechnology instead repeated the unmasked diagram on both sides.
- Figure 4d. The caption points to Extended Data Fig. 10b for the blank sequencing reagent read counts. Those counts are in Extended Data Fig. 8a; Extended Data Fig. 10b is the enrichment analysis.
- Extended Data Figure 10b. The caption cites reference 89 for the Benjamini–Hochberg correction. Reference 89 is Wick et al. on Bandage; the Benjamini–Hochberg reference is 83.

Files from the refit: [Fig_6bc.csv](Fig_6bc.csv) and [Extended_Data_Fig_9a.csv](Extended_Data_Fig_9a.csv) (both carry archived and refit rows), [Extended_Data_Fig_10b.csv](Extended_Data_Fig_10b.csv) (refit columns added), [refit_logreg_hv_gene_weights.csv](refit_logreg_hv_gene_weights.csv), [refit_logreg_all_gene_weights.csv](refit_logreg_all_gene_weights.csv), [Fig_6c_refit.pdf](Fig_6c_refit.pdf), [Extended_Data_Fig_10a_refit.pdf](Extended_Data_Fig_10a_refit.pdf) and [Extended_Data_Fig_10b_refit.pdf](Extended_Data_Fig_10b_refit.pdf). Every other file in this folder is derived from the archived record alone.

[Reproduce the figures and tables](corrections.ipynb) · [Verify the archived records](archive_check.py)
