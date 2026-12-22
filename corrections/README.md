# Corrections

Figure numbers refer to [Luebbert et al., *Nature Biotechnology* **44**, 100–109 (2026)](https://doi.org/10.1038/s41587-025-02614-y).

### Figure 6 and Extended Data Figures 9–10

**Donor and time point.** The [training code](../Notebooks/Figure_8/Figure_8bc/logisticRegression.py#L272-L291) grouped cells by class but kept donor and time point in the original order. In the highly variable gene models with covariates, [791,094 of 1,211,616 training rows](training_rows.csv) (65.3%) had the wrong donor, time point, or both. Cells recur across runs and models. **The effect on prediction accuracy remains unknown until the models are refitted.**

**Gene labels.** The [export](../Notebooks/Figure_8/Figure_8bc/plot_logistic_regression_results.ipynb) counted the intercept as the first gene coefficient, shifting the labels by one and omitting the last coefficient. The [relabelled table](archived_weights_relabelled.csv) restores all 2,822 genes in each of seven series. This error occurred after prediction and did not change the scores. The table still reflects the original fits. All three significant terms in Extended Data Fig. 10b relied on [the same two displaced gene labels](Extended_Data_Fig_10b.csv). The enrichment analysis must be repeated after refitting.

### [Figure 6b](Fig_6bc.csv) and [Figure 6c](Fig_6c.pdf)

The three rightmost mean accuracies in Fig. 6b exceeded the stated 50% benchmark (56.4%, 60.1%, 59.2%). These means alone do not establish statistical significance. In Fig. 6c the fourth entry in the bottom row should read **55.3%** in place of 53.3%.

### [Extended Data Figure 8c](Extended_Data_Fig_8c.pdf)

Both diagrams showed the unmasked counts. Restoring the masked diagram on the left changes [nine of 15 regions](Extended_Data_Fig_8c.csv). The total for u202260 is 17,649 cells with masking and 218,334 without.

### Other corrections

- [Figure 2a](Fig_2a.csv). The first panel skipped a measured case mistaken for a control. The reported correlation uses 22 of 23 cases. The last panel shows 18 samples, while the caption says 19.
- [Figure 2b](Fig_2b.csv). The archived species table gives 287,137 correct assignments out of 296,561 (96.82%). The text reports 96.76%.
- [Figure 4c](Fig_4c.csv). Each bar shows the distribution of cell–ID detections across categories within an order. The Results on page 107 describe fractions of reads within a category.
- The blank libraries cited in Fig. 4d appear in Extended Data Fig. 8a. The Benjamini–Hochberg reference in Extended Data Fig. 10b is 83.

[Reproduce the figures and tables](corrections.ipynb) · [Verify the archived records](archive_check.py)
