Bayesian SIRS Model with Waterborne Transmission and Intervention
---------------------------------------------------------------------

This repository contains the Stan model files, an R script, and the dataset for fitting Bayesian SIRS epidemic models with both person-to-person and waterborne transmission.
An extended version of the model includes an intervention parameter to represent reduced waterborne transmission after week 52 (e.g., following a water sanitation campaign).

---------------------------------------------------------------------
File Descriptions

1. sirs_baseline_model.stan
   The baseline SIRS model that includes both person-to-person and waterborne transmission pathways.
   It estimates the total reproduction number (R₀), the proportion of person-to-person transmission, and the case reporting rate.

2. sirs_intervention_model.stan
   An extended version of the baseline model that introduces an additional parameter, intervention, representing the fractional reduction in waterborne transmission after week 52.

3. fit_sirs_models.R
   The main R script for model fitting, diagnostics, and comparison.
   It performs MCMC sampling using RStan, prior predictive checks, posterior predictive validation, and model comparison (WAIC and LOO).

4. epi_data.csv
   Weekly surveillance dataset used as model input.
   Each row corresponds to one epidemiological week and contains:
   - week: epidemiological week number (1–104)
   - cases: reported weekly case counts
   - water: measured pathogen concentration in water samples
   The first 51 weeks represent the pre-intervention period with rising infection and water contamination.
   After week 52, the intervention (e.g., sanitation campaign) is assumed to reduce waterborne transmission.

---------------------------------------------------------------------
Model Overview

The model describes an SIRS (Susceptible–Infectious–Recovered–Susceptible) process that incorporates both person-to-person and waterborne transmission.
It tracks the movement of individuals between health states and the accumulation of pathogen concentration in the environment (e.g., contaminated water).
The system is represented by the following coupled ordinary differential equations (ODEs):

dS/dt = B*N + ω*R - (λp + λw + μ)*S
dI/dt = (λp + λw)*S - (δ + μ)*I
dR/dt = δ*(1 - α)*I - (ω + μ)*R
dW/dt = γ*I - ξ*W
dCumInc/dt = (λp + λw)*S

State variables:
- S(t): number of susceptible individuals
- I(t): number of infectious individuals
- R(t): number of recovered (temporarily immune) individuals
- W(t): concentration of the pathogen in water
- CumInc(t): cumulative number of new infections over time
The total population is N = S + I + R.

Parameters:
B: Birth rate (replenishes susceptibles)
μ: Natural mortality rate
δ: Recovery rate of infected individuals
α: Case fatality ratio
ω: Rate of immunity loss (R → S)
γ: Pathogen shedding rate (from I to W)
ξ: Decay rate of pathogens in water
R₀: Basic reproduction number
R₀p, R₀w: Contributions to R₀ from person-to-person and waterborne transmission respectively

Transmission dynamics:
The force of infection — the rate at which susceptibles become infected — has two components:

1. Person-to-person transmission:
   λp = βp * I, where βp = R₀p * (μ + δ) / N
   Infection risk increases with the number of infectious individuals.

2. Waterborne transmission:
   λw = βw * W, where βw = R₀w * (μ + δ) * ξ / (γ * N)
   Infection risk depends on environmental contamination (W), which accumulates through shedding (γ * I) and decays at rate ξ.

Intervention mechanism:
In the intervention model, an additional parameter intervention (0–1) represents the proportional reduction in waterborne transmission after week 52.
Mathematically:
λw(t) =
    βw * W,                         if t ≤ 52
    βw * W * (1 - intervention),    if t > 52

intervention = 0 → no change (no reduction in λw)
intervention = 0.5 → 50% reduction in waterborne transmission after week 52
intervention = 1 → complete elimination of waterborne spread post-intervention
This parameter captures public health actions such as water purification or sanitation campaigns.

Interpretation:
- Before week 52, both transmission modes drive infection dynamics.
- After week 52, the waterborne contribution is reduced, reflecting intervention effects.
- The cumulative incidence (CumInc) tracks total infections and is used to compute model-predicted weekly case counts.

---------------------------------------------------------------------
Key Parameters

- R_0 : Basic reproduction number
- R_0p_prop : Proportion of transmission due to person-to-person spread
- f : Reporting rate (fraction of cases that are observed)
- intervention : (Intervention model only) Fractional reduction in waterborne transmission after week 52

---------------------------------------------------------------------
Analysis Steps (fit_sirs_models.R)

1. Load and preprocess the weekly case and water data (epi_data.csv).
2. Fit the baseline SIRS model (sirs_baseline_model.stan).
3. Perform a prior predictive check.
4. Fit a case-only model (excluding water data).
5. Fit the intervention model (sirs_intervention_model.stan).
6. Generate posterior predictive plots for both cases and water concentrations.
7. Check MCMC diagnostics and traceplots.
8. Compare model performance using WAIC and LOO criteria.

---------------------------------------------------------------------
Dependencies

This project requires the following R packages:
- rstan
- ggplot2
- loo
- brms
- gridExtra

Example installation:
install.packages(c("rstan", "ggplot2", "loo", "brms", "gridExtra"))

---------------------------------------------------------------------
Author

Jiwei Fu (Justin)
University of Oxford
MSc Modelling for Global Health (2025)

---------------------------------------------------------------------
