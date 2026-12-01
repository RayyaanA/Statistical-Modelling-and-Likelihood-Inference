# Statistical Modelling and Likelihood Inference

## Overview

This project investigates statistical modelling and parameter estimation using a four-dimensional dataset. A ten-parameter probability density model is constructed and fitted to the measured data using maximum-likelihood estimation.

The analysis implements a binned Poisson negative log-likelihood and uses `iminuit` to estimate the model parameters and their uncertainties. The fitted results are examined through covariance and correlation analysis, comparisons with theoretical predictions and an experimental bias correction.

A toy Monte Carlo study is also performed, generating and fitting 500 pseudo-experiments to investigate parameter bias and assess the reliability of the estimated uncertainties.

## Objectives

- Construct a ten-parameter probability density model describing a four-dimensional dataset.
- Implement a binned Poisson negative log-likelihood for parameter estimation.
- Determine the best-fit values and uncertainties for all ten model parameters using numerical minimisation.
- Examine the covariance matrix and identify correlations between fitted parameters.
- Compare selected fitted parameters with theoretical predictions and evaluate their agreement.
- Apply an experimental bias correction to one of the fitted parameters.
- Generate 500 toy Monte Carlo pseudo-experiments to investigate parameter bias and the reliability of estimated uncertainties using pull distributions.

## Methods

### 1. Four-dimensional probability density model

A probability density function is constructed using four measured variables: `theta_k`, `theta_l`, `phi` and `qsq`.

The model contains ten parameters, comprising four linear terms and six pairwise interaction terms between the measured variables. These terms are combined into a polynomial, which is exponentiated to produce an unnormalised probability density.

The model is evaluated over a four-dimensional grid constructed using the centres of the histogram bins. The resulting density is normalised across the grid before being used to calculate expected event counts.

### 2. Data binning and maximum-likelihood estimation

The measured data are converted into a four-dimensional histogram using `numpy.histogramdd`, with each bin representing a combination of intervals across the four measured variables.

A binned Poisson negative log-likelihood is constructed by comparing the observed event counts in each bin with the expected counts predicted by the model.

The expected count in each bin is calculated by multiplying the normalised model probability by the total number of observed events. The parameter values are then determined by minimising the negative log-likelihood.

The `iminuit` package is used for numerical optimisation. The MIGRAD algorithm determines the best-fit parameter values, while HESSE estimates their uncertainties using the curvature of the likelihood around its minimum.

### 3. Uncertainty and correlation analysis

The covariance matrix obtained from the minimisation provides information about the uncertainties and correlations between the fitted parameters.

The diagonal elements represent the parameter variances, while the off-diagonal elements describe covariance between pairs of parameters.

The eigenvalues and determinant of the covariance matrix are also examined. The covariance matrix is then converted into a correlation matrix to identify parameter pairs with absolute correlation coefficients greater than 0.60.

### 4. Comparison with theoretical predictions and bias correction

The fitted values of parameters `a5` and `a9` are compared with their theoretical predictions.

The differences between the fitted and theoretical values are expressed in units of their combined uncertainties, allowing their agreement to be assessed quantitatively.

An independently estimated experimental bias is also applied to the fitted value of `a5`. The corrected estimate is obtained by subtracting the bias, with the fitting and bias uncertainties combined in quadrature.

### 5. Toy Monte Carlo study

A toy Monte Carlo study is performed using the fitted probability density function as the underlying model. A total of 500 pseudo-experiments are generated using multinomial sampling, with each simulated dataset containing the same total number of events as the original dataset.

Each pseudo-experiment is independently fitted using the same likelihood model, parameter limits and minimisation procedure as the original data fit.

The fitted values and estimated uncertainties are recorded for all ten parameters. These results are used to construct pull distributions, calculated by dividing the difference between each toy's fitted value and the assumed true value by its estimated uncertainty.

The pull means and standard deviations are examined to investigate possible parameter bias and assess uncertainty calibration. A pull mean close to zero indicates little evidence of bias, while a pull width close to one indicates that the estimated uncertainties are consistent with the observed spread of fitted values.

## Results

The analysis produces best-fit estimates and uncertainties for all ten model parameters, alongside the covariance and correlation matrices.

The comparisons with theoretical predictions give:

| Parameter | Fitted value | Theoretical prediction | Difference |
|---|---:|---:|---:|
| a5 | -0.023161 ± 0.034677 | 0.07861 ± 0.00243 | 2.93 sigma |
| a9 | 0.041879 ± 0.013675 | 0.061072 ± 0.000957 | 1.40 sigma |

The fitted value of `a5` differs from its theoretical prediction by approximately 2.93 standard deviations, while `a9` differs by approximately 1.40 standard deviations.

After applying the independently estimated bias correction, the updated estimate of `a5` is:

**a5 = -0.020861 ± 0.039303**

The correlation analysis identifies parameter pairs with absolute correlation coefficients exceeding 0.60.

The toy Monte Carlo study provides a further assessment of all ten parameters through the distributions of fitted values, estimated uncertainties and pulls across the 500 pseudo-experiments. The pull means and widths are used to investigate possible bias and assess the reliability of the fitted uncertainties.

## Figures

The toy Monte Carlo analysis produces ten figures, one for each fitted parameter (`a1` to `a10`).

Each figure contains three panels:

1. **Fitted parameter values:** Distribution of fitted values across the pseudo-experiments, with a reference line indicating the generating parameter value.
2. **Fitted uncertainties:** Distribution of the estimated parameter uncertainties across the pseudo-experiments.
3. **Pull distributions:** Distribution of normalised deviations between fitted and generating parameter values, compared with a Gaussian distribution.

The ten figures are saved individually in the [`figures/`](figures/) directory, named `toy_study_a1.png` through `toy_study_a10.png`. For further details about the figures and their interpretation, see the [figures documentation](figures/README.md).

## Technologies

- **Python** — implementation of the statistical analysis and numerical modelling.
- **NumPy** — numerical calculations, four-dimensional histogram construction, grid generation and Monte Carlo sampling.
- **Matplotlib** — visualisation of parameter estimates, uncertainties and pull distributions.
- **iminuit** — numerical minimisation using MIGRAD and parameter uncertainty estimation using HESSE.

## Running the Code

The main analysis is contained in `statistical_modelling.py`.

Ensure that Python and the required packages are installed, and that the original dataset, `student_dataset_11.npz`, is located in the same working directory as the Python script.

Install the required packages using:

```bash
python -m pip install numpy matplotlib iminuit
```

Run the analysis using:

```bash
python statistical_modelling.py
```

The script performs the original data fit, parameter uncertainty and correlation analysis, theoretical comparisons, bias correction and toy Monte Carlo study.

It also saves the toy fit results and generates ten three-panel PNG figures in the current working directory. The copies of these figures included in this repository are stored in the [`figures/`](figures/) directory.

## Skills Demonstrated

- Python programming and numerical computation
- Statistical modelling and probability density functions
- Maximum-likelihood estimation
- Binned Poisson statistics
- Numerical optimisation and parameter estimation
- Parameter uncertainty analysis
- Covariance and correlation analysis
- Comparison of fitted parameters with theoretical predictions
- Monte Carlo simulation and pseudo-experiments
- Statistical validation using pull distributions

---

*Academic project completed as part of the Imperial College London Year 1 Statistics of Measurement module, 2025-2026.*
