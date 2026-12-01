# Statistical Modelling and Likelihood Inference

## Overview

This project investigates statistical modelling and parameter estimation using a four-dimensional dataset. A ten-parameter probability density model is constructed and fitted to the measured data using maximum-likelihood estimation.

The analysis implements a binned Poisson negative log-likelihood and uses `iminuit` to estimate the model parameters and their uncertainties. The fitted parameters are then examined through covariance and correlation analysis, comparisons with theoretical predictions and an experimental bias correction.

A toy Monte Carlo study is also performed, generating and fitting 500 pseudo-experiments to investigate parameter bias and assess the reliability of the estimated uncertainties.

## Objectives

- Construct a ten-parameter probability density model describing the four-dimensional dataset.
- Implement a binned Poisson negative log-likelihood for parameter estimation.
- Determine the best-fit values and uncertainties for all ten model parameters using numerical minimisation.
- Examine the covariance matrix and identify correlations between fitted parameters.
- Compare selected fitted parameters with theoretical predictions and evaluate their agreement.
- Apply an independently determined experimental bias correction to one of the fitted parameters.
- Generate 500 toy Monte Carlo pseudo-experiments to investigate parameter bias and the coverage of estimated uncertainties using pull distributions.

## Methods

### 1. Four-dimensional probability density model

A probability density function is constructed using the four measured variables: \(\theta_k\), \(\theta_l\), \(\phi\) and \(q^2\).

The model contains ten parameters, comprising four linear terms and six pairwise interaction terms between the variables. These are combined into a polynomial exponent:

\[
\begin{aligned}
P ={}& a_1\theta_k+a_2\theta_l+a_3\phi+a_4q^2\\
&+a_5\theta_k\theta_l+a_6\theta_k\phi
+a_7\theta_kq^2\\
&+a_8\theta_l\phi+a_9\theta_lq^2
+a_{10}\phi q^2
\end{aligned}
\]

The unnormalised probability density is defined as:

\[
f(\theta_k,\theta_l,\phi,q^2)=e^P
\]

The model is evaluated over a four-dimensional grid constructed from the centres of the histogram bins. The resulting density is normalised across the grid before being used to calculate the expected event counts.

### 2. Data binning and maximum-likelihood estimation

The measured data are converted into a four-dimensional histogram using `numpy.histogramdd`, with each bin representing a combination of intervals across the four measured variables.

A binned Poisson negative log-likelihood is then constructed by comparing the observed event counts in each bin with the expected counts predicted by the model.

The expected count in each bin is calculated by multiplying the normalised model probability by the total number of observed events.

The negative log-likelihood is minimised using `iminuit`, with the MIGRAD algorithm used to determine the best-fit parameter values. HESSE is subsequently applied to estimate the parameter uncertainties from the curvature of the likelihood around its minimum.

### 3. Uncertainty and correlation analysis

The covariance matrix returned by the minimisation provides information about the uncertainties and correlations between the fitted parameters.

The diagonal elements give the squared parameter uncertainties, while the off-diagonal elements describe the covariance between pairs of parameters.

The eigenvalues and determinant of the covariance matrix are also examined to assess its mathematical properties. The covariance matrix is then converted into a correlation matrix, allowing parameter pairs with absolute correlation coefficients greater than 0.60 to be identified.

### 4. Comparison with theoretical predictions and bias correction

The fitted values of parameters \(a_5\) and \(a_9\) are compared with their theoretical predictions.

The difference between each fitted value and its theoretical prediction is expressed in units of the combined uncertainty, allowing the level of agreement to be assessed.

An independently determined experimental bias is also applied to the fitted value of \(a_5\). The corrected estimate is calculated by subtracting the estimated bias, with the fit and bias uncertainties combined in quadrature.

### 5. Toy Monte Carlo study and pull distributions

A toy Monte Carlo study is performed using the fitted probability density function as the underlying model. A total of 500 pseudo-experiments are generated using multinomial sampling, with each simulated dataset containing the same total number of events as the original dataset.

Each pseudo-experiment is independently fitted using the same likelihood function, parameter limits and minimisation procedure as the original data fit.

For each parameter, the fitted values and estimated uncertainties are recorded. The results are then used to construct pull distributions, defined as:

\[
\text{Pull}=\frac{\text{Fitted value}-\text{True value}}
{\text{Estimated uncertainty}}
\]

The mean and standard deviation of each pull distribution are examined to investigate parameter bias and uncertainty calibration.

A pull mean close to zero indicates little evidence of bias, while a pull width close to one indicates that the estimated uncertainties are consistent with the spread of the fitted values. Deviations from these values can indicate bias or under- or over-estimation of uncertainties.

## Results

The analysis produces best-fit estimates and uncertainties for all ten model parameters, alongside the covariance and correlation matrices.

The comparisons with theoretical predictions give:

| Parameter | Fitted value | Theoretical prediction | Difference |
|---|---:|---:|---:|
| \(a_5\) | \(-0.023161 \pm 0.034677\) | \(0.07861 \pm 0.00243\) | \(2.93\sigma\) |
| \(a_9\) | \(0.041879 \pm 0.013675\) | \(0.061072 \pm 0.000957\) | \(1.40\sigma\) |

The \(a_5\) result differs from its theoretical prediction by approximately 2.93 standard deviations, whereas the \(a_9\) result differs by approximately 1.40 standard deviations.

After applying the independently estimated bias correction, the updated estimate of \(a_5\) is:

\[
a_5=-0.020861\pm0.039303
\]

The correlation analysis identifies parameter pairs with absolute correlation coefficients exceeding 0.60.

The toy Monte Carlo study provides a further assessment of all ten parameters through the distributions of fitted values, estimated uncertainties and pulls across the 500 pseudo-experiments. The pull means and widths are used to identify possible bias and assess uncertainty coverage.

## Figures

The toy Monte Carlo analysis produces ten figures, one for each fitted parameter. Each figure contains three panels:

1. **Fitted values:** Distribution of parameter estimates across the pseudo-experiments, with a reference line showing the assumed true value.
2. **Fitted uncertainties:** Distribution of the estimated parameter uncertainties across the pseudo-experiments.
3. **Pull distribution:** Distribution of normalised fit deviations, compared with a Gaussian curve.

### Parameter \(a_1\)

![Toy Monte Carlo results for a1](plots/toy_study_a1.png)

### Parameter \(a_2\)

![Toy Monte Carlo results for a2](plots/toy_study_a2.png)

### Parameter \(a_3\)

![Toy Monte Carlo results for a3](plots/toy_study_a3.png)

### Parameter \(a_4\)

![Toy Monte Carlo results for a4](plots/toy_study_a4.png)

### Parameter \(a_5\)

![Toy Monte Carlo results for a5](plots/toy_study_a5.png)

### Parameter \(a_6\)

![Toy Monte Carlo results for a6](plots/toy_study_a6.png)

### Parameter \(a_7\)

![Toy Monte Carlo results for a7](plots/toy_study_a7.png)

### Parameter \(a_8\)

![Toy Monte Carlo results for a8](plots/toy_study_a8.png)

### Parameter \(a_9\)

![Toy Monte Carlo results for a9](plots/toy_study_a9.png)

### Parameter \(a_{10}\)

![Toy Monte Carlo results for a10](plots/toy_study_a10.png)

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
    ├── toy_study_a3.png
    ├── toy_study_a4.png
    ├── toy_study_a5.png
    ├── toy_study_a6.png
    ├── toy_study_a7.png
    ├── toy_study_a8.png
    ├── toy_study_a9.png
    └── toy_study_a10.png
```

---

*Academic project completed as part of the Imperial College London Statistics of Measurement module.*
