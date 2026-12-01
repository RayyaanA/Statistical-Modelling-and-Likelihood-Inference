# Statistical Modelling and Likelihood Inference

## Overview

This project investigates statistical modelling and parameter estimation using a four-dimensional dataset. A ten-parameter probability density model is constructed and fitted to the measured data using maximum-likelihood estimation.

The analysis uses a binned Poisson negative log-likelihood and the `iminuit` minimisation package to estimate the model parameters and their uncertainties. The fitted results are then examined through covariance and correlation matrices, comparisons with theoretical predictions, and a bias correction.

A toy Monte Carlo study is also performed to investigate the reliability of the parameter estimates and their uncertainties.

## Methods

The project covers the following methods:

- **Four-dimensional modelling:** Construction of a probability density function using four linear terms and six pairwise interaction terms, controlled by ten parameters.
- **Data binning:** Conversion of the measured data into a four-dimensional histogram.
- **Maximum-likelihood estimation:** Construction and minimisation of a binned Poisson negative log-likelihood using `iminuit`.
- **Uncertainty analysis:** Extraction of parameter uncertainties and examination of the covariance matrix, including its eigenvalues and determinant.
- **Correlation analysis:** Calculation of the parameter correlation matrix to identify strongly correlated observables.
- **Theory comparison:** Comparison of selected fitted parameters with theoretical predictions, expressed in terms of their combined uncertainties.
- **Bias correction:** Adjustment of a fitted parameter using an independently estimated experimental bias and its uncertainty.
- **Toy Monte Carlo study:** Generation and fitting of 500 pseudo-experiments to investigate parameter bias and uncertainty coverage.

## Toy Monte Carlo Results

The toy Monte Carlo study generates 500 pseudo-experiments using the fitted probability density function. Each simulated dataset is fitted using the same likelihood model and minimisation procedure as the original data.

For each of the ten parameters, the analysis produces a figure containing three panels:

1. **Fitted parameter values:** Distribution of fitted values across the pseudo-experiments, compared with the assumed true value.
2. **Fitted uncertainties:** Distribution of the estimated parameter uncertainties.
3. **Pull distributions:** Distribution of the normalised differences between fitted and true parameter values, compared with a Gaussian distribution.

The pull mean is used to investigate possible parameter bias, while the pull width is used to assess whether the estimated uncertainties are appropriately calibrated.

The ten resulting figures are available in the `plots/` directory.

## Repository Structure

```text
Statistical-Modelling-and-Likelihood-Inference/
│
├── statistical_modelling.py
├── README.md
│
└── plots/
    ├── toy_study_a1.png
    ├── toy_study_a2.png
    ├── ...
    └── toy_study_a10.png
```

## Requirements

The project uses:

- Python
- NumPy
- Matplotlib
- iminuit

## Running the Code

Run the main Python script:

```bash
python statistical_modelling.py
```

The script performs the parameter fitting, uncertainty and correlation analysis, theoretical comparisons, bias correction and toy Monte Carlo study. It also saves the toy fit results and generates one three-panel PNG figure for each parameter.

## Skills Demonstrated

- Python programming and numerical computation
- Statistical modelling and probability density functions
- Maximum-likelihood estimation
- Poisson statistics
- Parameter estimation and uncertainty propagation
- Covariance and correlation analysis
- Monte Carlo simulation
- Statistical validation using pull distributions
