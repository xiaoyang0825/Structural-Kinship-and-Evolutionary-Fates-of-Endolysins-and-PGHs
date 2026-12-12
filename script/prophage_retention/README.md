# Prophage gene retention across the completeness gradient

[analyze_retention.py](analyze_retention.py) compares prophage genome size and CheckV completeness by intact endolysin status. It also estimates how detection of endolysin and five phage hallmark genes varies with prophage completeness.

The analysis uses the [full cohort](../../data/prophage_retention/) for group medians. The length density is displayed up to 100 kb. The six regressions use 113,275 individual prophages with lengths up to 100 kb. Each model relates gene detection (0 or 100%) to CheckV completeness (%). Two-sided slope tests are adjusted together using the Benjamini–Hochberg procedure.

<details>
<summary>Run the analysis</summary>

From the repository root, use Python 3 with NumPy, pandas and SciPy installed.

```bash
python3 script/prophage_retention/analyze_retention.py
```

The script reads the compressed table directly and writes results to `results/prophage_retention/`.

- `endolysin_status.tsv` and `density_profiles.tsv` report group sizes, medians and density profiles. The profiles use 300 bins over 0–100 and Gaussian smoothing with a standard deviation of two bins.
- `marker_regression.tsv` reports ordinary least-squares slopes, intercepts, Pearson correlations, and raw and adjusted P values. The log₁₀ columns preserve very small probabilities.
- `marker_bins.tsv` gives detection percentages in one-percentage-point completeness bins with at least 30 records. The final bin includes 100% completeness.
- `marker_fits.tsv` contains the fitted detection percentages and pointwise 95% confidence intervals for the mean response.

</details>
