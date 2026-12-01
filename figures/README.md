# Toy Monte Carlo Figures

This directory contains the ten figures produced by the toy Monte Carlo study, corresponding to the ten fitted parameters (`a1`–`a10`). Each figure summarises the results obtained from 500 independently generated and fitted pseudo-experiments.

## Figure Layout

Each figure consists of three panels:

- **Fitted Parameter Values:** Shows the distribution of fitted values across the pseudo-experiments, with a vertical reference line marking the assumed true parameter value. This allows the spread and any displacement of the fitted values relative to the true value to be examined.
- **Fitted Parameter Uncertainties:** Shows the distribution of the uncertainties estimated by the fitting procedure across the pseudo-experiments. This illustrates how consistently the fit estimates the precision of each parameter.
- **Pull Distributions:** Shows the distribution of pulls, calculated from the difference between each fitted value and the true value, divided by its estimated uncertainty. A Gaussian distribution is overlaid for comparison.

## Purpose of the Figures

Together, the figures provide a visual assessment of the performance of the fitting procedure.

The fitted-value distributions help identify potential parameter bias, while the pull distributions provide information about both bias and uncertainty calibration. In particular, the pull mean indicates whether fitted values are systematically displaced from the true value, while the pull width helps assess whether the estimated uncertainties are appropriately sized.

## Figure Files

Ten PNG files are generated, one for each fitted parameter:

- `toy_study_a1.png`
- `toy_study_a2.png`
- `toy_study_a3.png`
- `toy_study_a4.png`
- `toy_study_a5.png`
- `toy_study_a6.png`
- `toy_study_a7.png`
- `toy_study_a8.png`
- `toy_study_a9.png`
- `toy_study_a10.png`

All figures are generated automatically when `Statistical Analysis.py` is run. The script saves the generated PNG files in the current working directory; the copies included in this repository are stored in this `figures/` directory.
