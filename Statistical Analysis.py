# Statistical Modelling and Likelihood Inference

# This script fits a ten-parameter model to a four-dimensional dataset
# using a binned Poisson negative log-likelihood.

# The workflow includes:
# - Loading and binning the measured data.
# - Defining and normalising a four-dimensional probability density model.
# - Estimating model parameters using maximum-likelihood fitting with iminuit.
# - Examining parameter uncertainties and correlations using the covariance matrix.
# - Comparing selected fitted parameters with theoretical predictions.
# - Running pseudo-experiments to investigate parameter bias and uncertainty
#   coverage using pull distributions.

#The original dataset is not included in this repository.

import sys
import numpy as np
import matplotlib.pyplot as plt
from iminuit import Minuit

# ------------------------------
# Configuration
# ------------------------------

# Name of the dataset file to read containing the original measured dataset.
DATASET_FILENAME = "student_dataset_11.npz"

# Names of the ten model parameters to be estimated during the fit.
# Keeping these in a single list ensures a consistent parameter order
# throughout the likelihood function, fitting procedure and output.
PARAM_NAMES = ["a1", "a2", "a3", "a4", "a5",
               "a6", "a7", "a8", "a9", "a10"]

# Physical or analysis constraints applied to selected parameters
# during minimisation. Parameters not listed here remain unconstrained.
PARAM_LIMITS = {
    "a4":  (0.0, 0.5),
    "a7":  (0.0, 0.2),
    "a10": (0.0, 0.2),
}

# ------------------------------
# Load data and binning
# ------------------------------

# Load the measured dataset and extract the four variables used
# in the four-dimensional model. The dataset also contains the
# parameter names and bin edges needed for the analysis.
data = np.load(DATASET_FILENAME, allow_pickle=True)

theta_k_data = data["theta_k"]
theta_l_data = data["theta_l"]
phi_data     = data["phi"]
qsq_data     = data["qsq"]

# Extract the parameter labels and bin edges from the dataset.
# The bin edges define the intervals used to construct the
# four-dimensional histogram and evaluate the model.
param_names_in_file = list(data["param_names"])
theta_k_edges = data["theta_k_edges"]
theta_l_edges = data["theta_l_edges"]
phi_edges     = data["phi_edges"]
qsq_edges     = data["qsq_edges"]

print("[INFO] Loaded dataset:", DATASET_FILENAME)
print("[INFO] Parameters in file:", param_names_in_file)

# ------------------------------
# Grid for PDF evaluation
# ------------------------------

# Calculate the centre of each bin in all four dimensions.
# The model is evaluated at these bin centres to construct
# its probability density over the four-dimensional grid.
theta_k_centers = 0.5 * (theta_k_edges[:-1] + theta_k_edges[1:])
theta_l_centers = 0.5 * (theta_l_edges[:-1] + theta_l_edges[1:])
phi_centers     = 0.5 * (phi_edges[:-1]     + phi_edges[1:])
qsq_centers     = 0.5 * (qsq_edges[:-1]     + qsq_edges[1:])

# Generate coordinate arrays for every combination of bin centres.
# Using indexing="ij" preserves the order of the four dimensions,
# matching the structure of the data histogram.
Tk, Tl, Ph, Q2 = np.meshgrid(
    theta_k_centers,
    theta_l_centers,
    phi_centers,
    qsq_centers,
    indexing="ij",
)

# ------------------------------
# 4D polynomial PDF in a-space
# ------------------------------

def poly_4d(theta_k, theta_l, phi, qsq, a):

# Construct the polynomial exponent using ten parameters.
# The model includes four linear terms, one for each measured
# variable, and six interaction terms representing pairwise
# combinations of the variables.
# The resulting polynomial is used as the exponent of the
# probability density function.

    (a1, a2, a3, a4, a5,
     a6, a7, a8, a9, a10) = a
    return (
        a1  * theta_k
        + a2  * theta_l
        + a3  * phi
        + a4  * qsq
        + a5  * theta_k * theta_l
        + a6  * theta_k * phi
        + a7  * theta_k * qsq
        + a8  * theta_l * phi
        + a9  * theta_l * qsq
        + a10 * phi * qsq
    )

# Evaluate the unnormalised probability density over the
# four-dimensional grid.
# Exponentiating the polynomial ensures that the model
# produces non-negative values. The resulting density is
# normalised later when calculating the expected bin counts.
def pdf_unnorm_grid_a(a):
    p_vals = poly_4d(Tk, Tl, Ph, Q2, a)
    # Evaluate the full polynomial for the supplied parameter values.
    return np.exp(p_vals)

# ------------------------------
# Build 4D data histogram
# ------------------------------

# Convert the measured data into a four-dimensional histogram.
# Each event is assigned to a bin according to its values in
# theta_k, theta_l, phi and qsq. The resulting histogram contains
# the observed event count in each combination of bins.

def build_4D_hist(theta_k, theta_l, phi, qsq):
    hist, _ = np.histogramdd(
        sample=(theta_k, theta_l, phi, qsq),
        bins=(theta_k_edges, theta_l_edges, phi_edges, qsq_edges),
    )
    return hist

# Construct the observed four-dimensional histogram.
# This provides the measured bin counts used in the likelihood fit.
data_hist = build_4D_hist(theta_k_data, theta_l_data, phi_data, qsq_data)
print("[INFO] Data histogram shape:", data_hist.shape)

# ------------------------------
# Binned Poisson NLL in a-space
# ------------------------------

def nll_binned_factory_a(data_hist):

    # Create a binned Poisson negative log-likelihood function.
    # The observed histogram is flattened into a one-dimensional
    # array, while the model PDF is evaluated over the same grid.
    # The normalised PDF is multiplied by the total number of observed
    # events to obtain the expected count in each bin.
    # The negative log-likelihood is then calculated by comparing
    # the expected and observed counts across all bins. The
    # parameter-independent log-factorial term is omitted because
    # it does not affect the fitted parameter values.
    
    data_counts = data_hist.ravel()
    n_events = data_counts.sum()

    def nll_binned(a1, a2, a3, a4, a5, a6, a7, a8, a9, a10):
        a = np.array([a1, a2, a3, a4, a5, a6, a7, a8, a9, a10])
        f_grid = pdf_unnorm_grid_a(a)
        f_flat = f_grid.ravel()

        total_f = np.sum(f_flat)
        if total_f <= 0 or not np.isfinite(total_f):
            return 1e12  # large penalty

        # Normalise the model so that its probabilities sum to one
        # across the complete four-dimensional grid.
        pdf_flat = f_flat / total_f
        # Convert the normalised probabilities into expected bin
        # counts, keeping the total event count fixed to the data.
        E = n_events * pdf_flat
        O = data_counts               # Observed counts per bin.

        # Exclude bins with zero expected counts to avoid taking
        # the logarithm of zero in the likelihood calculation.
        mask = E > 0
        E_masked = E[mask]
        O_masked = O[mask]

        # Calculate the binned Poisson negative log-likelihood:
        # NLL = sum(E - O * log(E)).
        # The omitted log(O!) term is independent of the model parameters.
        return np.sum(E_masked - O_masked * np.log(E_masked + 1e-12))

    return nll_binned

nll = nll_binned_factory_a(data_hist)

# ------------------------------
# Fit with Minuit in a-space
# ------------------------------

# Initial guesses for the ten model parameters.
# Starting all parameters at zero provides a simple initial point
# for the numerical minimisation.
initial_a = np.zeros(10)

# Associate each parameter name with its corresponding initial value
# so that Minuit can identify and optimise the parameters individually.
p0 = {name: val for name, val in zip(PARAM_NAMES, initial_a)}

# Initialise the Minuit minimiser using the binned negative log-likelihood
# function and the initial parameter values.
m = Minuit(nll, **p0)
m.errordef = Minuit.LIKELIHOOD  # NLL minimization

# Apply the specified parameter limits to constrain the fit
# to physically or analytically allowed parameter ranges.
for name, lim in PARAM_LIMITS.items():
    m.limits[name] = lim

# Run MIGRAD to find the parameter values that minimise the NLL.
# HESSE then estimates the parameter uncertainties using the curvature
# of the likelihood function around the minimum.
print("\n[INFO] Starting MIGRAD fit...")
m.migrad()
print("[INFO] MIGRAD finished.")
print("[INFO] Running HESSE for errors...")
m.hesse()
print("[INFO] HESSE finished.\n")

# Extract and print the fitted values and their 1-sigma uncertainties
# for all ten parameters.
print("Fitted parameter values and 1σ uncertainties:")
for name in m.parameters:
    value = m.values[name]
    error = m.errors[name]
    print(f"{name}: {value:.6f} ± {error:.6f}")

# ------------------------------
# Print fit results and error matrix
# ------------------------------

# Display the fitted parameter values and uncertainties again,
# together with the minimum negative log-likelihood value.
print("\nFit results (a-space):")
for name in m.parameters:
    print(f"  {name} = {m.values[name]:.6f} ± {m.errors[name]:.6f}")

print(f"\n[INFO] Minimum NLL: {m.fval:.2f}")

# Extract the covariance matrix from Minuit.
# Its diagonal elements contain the squared parameter uncertainties,
# while the off-diagonal elements describe correlations between parameters.
cov = m.covariance
cov_np = np.array(cov)

print("\nCovariance (error) matrix:")
print(cov)
print("Covariance matrix shape:", cov_np.shape)

# Calculate the eigenvalues of the covariance matrix to check
# whether it is positive definite, which is an important property
# of a valid covariance matrix.
eigvals = np.linalg.eigvalsh(cov_np)
print("Eigenvalues of covariance:", eigvals)
print("Is positive definite? ", np.all(eigvals > 0))
print("Determinant:", np.linalg.det(cov_np))

# ------------------------------
# Compare fitted parameters with theory
# ------------------------------

# Store the fitted values and uncertainties for a5 and a9.
# These are compared with their corresponding theoretical predictions.
a5_fit = -0.023161
a5_err = 0.034677

a9_fit = 0.041879
a9_err = 0.013675

# Store the theoretical predictions and their uncertainties.
a5_th = 0.07861
a5_th_err = 0.00243

a9_th = 0.061072
a9_th_err = 0.000957

# Calculate the difference between each fitted value and its theoretical
# prediction in units of the combined uncertainty (number of sigma).
# The uncertainties are combined in quadrature, assuming independence.
z_a5 = (a5_fit - a5_th) / np.sqrt(a5_err**2 + a5_th_err**2)
z_a9 = (a9_fit - a9_th) / np.sqrt(a9_err**2 + a9_th_err**2)

print(f"\na5 theory comparison: {z_a5:.2f} sigma")
print(f"a9 theory comparison: {z_a9:.2f} sigma")

# Bias correction for a5.
# Store the estimated bias and its uncertainty, obtained from
# a separate sample of events.
bias = -0.0023
bias_err = 0.0185

# Correct the fitted a5 value by subtracting the estimated bias.
# Combine the original fit uncertainty and bias uncertainty in quadrature.
a5_corr = a5_fit - bias
a5_corr_err = np.sqrt(a5_err**2 + bias_err**2)

print(f"Bias-corrected a5 = {a5_corr:.6f} ± {a5_corr_err:.6f}")

# ------------------------------
# Correlation matrix
# ------------------------------

# Convert the covariance matrix into a correlation matrix by dividing
# each covariance by the product of the corresponding parameter uncertainties.
# This gives correlation coefficients between -1 and +1.
cov = np.array(m.covariance)
sigma = np.sqrt(np.diag(cov))
corr = cov / np.outer(sigma, sigma)

print("\nCorrelation matrix:")
print("      " + " ".join([f"{name:>8}" for name in PARAM_NAMES]))
for i, name in enumerate(PARAM_NAMES):
    row = " ".join([f"{corr[i, j]:8.3f}" for j in range(len(PARAM_NAMES))])
    print(f"{name:>5} {row}")

# Identify parameter pairs with an absolute correlation above 60%.
# Only check pairs where j > i to avoid repeating the same pair.
threshold = 0.60
print(f"\nParameter pairs with |correlation| > {threshold:.2f}:")
found_any = False
for i in range(len(PARAM_NAMES)):
    for j in range(i + 1, len(PARAM_NAMES)):
        if abs(corr[i, j]) > threshold:
            found_any = True
            print(f"{PARAM_NAMES[i]} -- {PARAM_NAMES[j]} : {corr[i, j]:.3f}")

if not found_any:
    print("No parameter pairs exceed the threshold.")

# Toy Monte Carlo configuration.
# Set the number of pseudo-experiments and a fixed random seed
# to make the simulation reproducible.
N_TOYS = 500
RNG_SEED = 12345
OUTPUT_RESULTS = "toy_fit_results.txt"

# ------------------------------
# Fit helper
# ------------------------------

# Define a reusable function to fit a generated histogram using
# the same likelihood model, parameter limits and minimisation procedure
# as the original dataset.
def fit_histogram(hist, initial_values):
    nll = nll_binned_factory_a(hist)
    p0 = {name: val for name, val in zip(PARAM_NAMES, initial_values)}

    m = Minuit(nll, **p0)
    m.errordef = Minuit.LIKELIHOOD

    for name, lim in PARAM_LIMITS.items():
        m.limits[name] = lim

    m.migrad()
    m.hesse()

    # Extract the fitted values and uncertainties in the same
    # parameter order used throughout the analysis.
    values = np.array([m.values[name] for name in PARAM_NAMES], dtype=float)
    errors = np.array([m.errors[name] for name in PARAM_NAMES], dtype=float)

    return m, values, errors

# ------------------------------
# Build toy generator
# ------------------------------

# Initialise the random-number generator using the fixed seed.
rng = np.random.default_rng(RNG_SEED)

# Use the fitted values from the original data fit as the assumed
# true parameter values for generating the pseudo-experiments.
fit_values = np.array([m.values[name] for name in PARAM_NAMES])
truth_a = fit_values.copy()
n_events = int(data_hist.sum())

# Evaluate and normalise the probability density using the fitted
# parameter values. This provides the bin probabilities used
# to generate the simulated datasets.
f_truth = pdf_unnorm_grid_a(truth_a).ravel()
pdf_truth = f_truth / np.sum(f_truth)

# Store the number of bins and original histogram shape so that
# generated counts can be reshaped into the four-dimensional structure.
n_bins = pdf_truth.size
hist_shape = data_hist.shape

# Allocate arrays to store the fitted values, uncertainties and
# success status for each of the 500 pseudo-experiments.
# NaN values allow unsuccessful or missing fits to be identified.
toy_fit_values = np.full((N_TOYS, len(PARAM_NAMES)), np.nan)
toy_fit_errors = np.full((N_TOYS, len(PARAM_NAMES)), np.nan)
toy_status = np.zeros(N_TOYS, dtype=int)

# ------------------------------
# Run toys
# ------------------------------

# Generate and fit 500 pseudo-experiments using the fitted PDF.
for itoy in range(N_TOYS):
    # Generate multinomial event counts using the fitted bin probabilities.
    # Each toy has the same total number of events as the original dataset.
    toy_counts_flat = rng.multinomial(n_events, pdf_truth)
    toy_hist = toy_counts_flat.reshape(hist_shape)

    # Fit each generated histogram, using the original fitted values
    # as the starting point for the minimisation.
    try:
        m_toy, vals, errs = fit_histogram(toy_hist, truth_a)

        toy_fit_values[itoy, :] = vals
        toy_fit_errors[itoy, :] = errs

        # Record whether Minuit considers the fit valid.
        toy_status[itoy] = int(m_toy.valid)

    except Exception as e:
        # Record failed fits without interrupting the remaining toys.
        print(f"[WARNING] Toy {itoy} failed with exception: {e}")
        toy_status[itoy] = 0

    # Display progress after every 50 pseudo-experiments.
    if (itoy + 1) % 50 == 0:
        print(f"[INFO] Finished {itoy + 1}/{N_TOYS} toys")

# ------------------------------
# Save toy results
# ------------------------------

# Save the fitted values, uncertainties, assumed true values
# and fit-status flags so the results can be analysed later
# without having to repeat all the computationally expensive fits.
np.savez(
    OUTPUT_RESULTS,
    param_names=np.array(PARAM_NAMES),
    truth_a=truth_a,
    fit_values=toy_fit_values,
    fit_errors=toy_fit_errors,
    fit_status=toy_status,
)

print(f"\n[INFO] Saved toy results to {OUTPUT_RESULTS}")

# ------------------------------
# Gaussian summary from moments
# ------------------------------

# Define a function to calculate the mean and standard deviation
# of a pull distribution, excluding any invalid values.
def summarize_pull(pulls):
    pulls = pulls[np.isfinite(pulls)]
    if len(pulls) == 0:
        return np.nan, np.nan, 0
    mean = np.mean(pulls)
    sigma = np.std(pulls, ddof=1)
    return mean, sigma, len(pulls)

# ------------------------------
# Plot per parameter
# ------------------------------

# Select the toy experiments with successful fits.
valid_mask = toy_status.astype(bool)


# Analyse each of the ten parameters separately.
for ip, pname in enumerate(PARAM_NAMES):
    vals = toy_fit_values[:, ip]
    errs = toy_fit_errors[:, ip]

    # Exclude unsuccessful fits, non-finite results and non-positive
    # uncertainties before calculating the pull distributions.
    mask = valid_mask & np.isfinite(vals) & np.isfinite(errs) & (errs > 0)
    vals = vals[mask]
    errs = errs[mask]

    # Calculate the pull for each toy: the difference between the
    # fitted and assumed true value, divided by the fitted uncertainty.
    pulls = (vals - truth_a[ip]) / errs

    # Summarise the pull distribution and calculate the average
    # fitted value, spread of fitted values and average fit uncertainty.
    pull_mean, pull_sigma, n_good = summarize_pull(pulls)
    val_mean = np.mean(vals) if len(vals) else np.nan
    val_std = np.std(vals, ddof=1) if len(vals) > 1 else np.nan
    err_mean = np.mean(errs) if len(errs) else np.nan

    # Create three plots for each parameter:
    # fitted values, fitted uncertainties and the pull distribution.
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))

    # Plot the distribution of fitted values and mark the assumed
    # true value with a vertical reference line.
    axes[0].hist(vals, bins=30, histtype="step", linewidth=1.8)
    axes[0].axvline(truth_a[ip], color="red", linestyle="--", label="truth")
    axes[0].set_title(f"{pname}: fitted values")
    axes[0].set_xlabel("fit value")
    axes[0].set_ylabel("toys")
    axes[0].legend()

    # Plot the distribution of the estimated parameter uncertainties.
    axes[1].hist(errs, bins=30, histtype="step", linewidth=1.8)
    axes[1].set_title(f"{pname}: fitted errors")
    axes[1].set_xlabel("fit uncertainty")
    axes[1].set_ylabel("toys")

    # Plot the pull distribution, comparing it with a Gaussian
    # constructed using the measured mean and standard deviation.
    axes[2].hist(pulls, bins=30, density=True, histtype="step", linewidth=1.8)
    x = np.linspace(-5, 5, 400)
    if np.isfinite(pull_mean) and np.isfinite(pull_sigma) and pull_sigma > 0:
        gauss = (1.0 / (np.sqrt(2 * np.pi) * pull_sigma)) * np.exp(
            -0.5 * ((x - pull_mean) / pull_sigma) ** 2
        )
        axes[2].plot(x, gauss, label=f"mean={pull_mean:.2f}, sigma={pull_sigma:.2f}")
    axes[2].axvline(0, color="red", linestyle="--")
    axes[2].set_title(f"{pname}: pull distribution")
    axes[2].set_xlabel("(fit - truth) / error")
    axes[2].set_ylabel("density")
    axes[2].legend()

    # Adjust the plot layout, save the three panels for this parameter
    # as a PNG file and close the figure to free memory.
    plt.tight_layout()
    plt.savefig(f"toy_study_{pname}.png", dpi=150)
    plt.close()

    # Print numerical summaries for this parameter and flag possible
    # bias or problems with the estimated uncertainties.
    print(f"\nParameter {pname}")
    print(f"  truth value      = {truth_a[ip]:.6f}")
    print(f"  mean fitted      = {val_mean:.6f}")
    print(f"  std fitted       = {val_std:.6f}")
    print(f"  mean fit error   = {err_mean:.6f}")
    print(f"  pull mean        = {pull_mean:.3f}")
    print(f"  pull width       = {pull_sigma:.3f}")
    print(f"  successful toys  = {n_good}")

    # Flag a possible bias if the mean pull is noticeably different from zero.
    if np.isfinite(pull_mean) and abs(pull_mean) > 0.2:
        print("  [FLAG] Possible bias: pull mean noticeably shifted from 0")
    # A pull width above one suggests uncertainties may be underestimated,
    # while a width below one suggests they may be overestimated.
    if np.isfinite(pull_sigma):
        if pull_sigma > 1.1:
            print("  [FLAG] Uncertainties may be underestimated (under-coverage)")
        elif pull_sigma < 0.9:
            print("  [FLAG] Uncertainties may be overestimated (over-coverage)")

print("\n[INFO] Done. One PNG file per parameter has been written.")

# -----------------------------
# The code uses iMinuit to fit the data in four measured parameters - theta_k, theta_l, phi and qsq - to the 10 physics observables a1-a10 we wish to measure and gives the error matrix 
# -----------------------------
# 1. What are the 1sigma uncertainties for each of the observables a1 - a10 ?
# -----------------------------
# 2. The theoretical prediction for [a5] is [0.07861+-0.00243] and for [a9] is [0.061072+-0.000957], state how many sigma apart your fit values and these theory predictions are and whether you therefore think they are in agreement or not? 
# -----------------------------
# 3. Using a separate, unrelated sample of events, it is determined that the experiment gives a bias on the observable [a5]: [-0.0023+-0.0185]. What is your updated estimate of [a5]?
# -----------------------------
# 4. Which of the observables are correlated at a level > 60% ?
# -----------------------------
# -----------------------------
# 5. By generating toy experiments from the fitted PDF, establish which variables have a bias and/or under(over-)cover the uncertainties by fitting a Gaussian to the pull distribution
# -----------------------------