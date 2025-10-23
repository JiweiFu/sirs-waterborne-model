functions {
  // Define the SIRS model with a waterborne transmission component
  real[] sirs_w(real t, real[] y, real[] theta, real[] x_r, int[] x_i) {
    // State variables
    real S = y[1];         // Susceptible population
    real I = y[2];         // Infected population
    real R = y[3];         // Recovered population
    real W = y[4];         // Pathogen concentration in water
    real CumInc = y[5];    // Cumulative incidence

    // Transmission parameters from theta
    real R_0p = theta[1];  // Person-to-person R0
    real R_0w = theta[2];  // Waterborne R0

    // Fixed parameters from data
    real B = x_r[1];       // Birth rate
    real mu = x_r[2];      // Mortality rate
    real delta = x_r[3];   // Recovery rate
    real alpha = x_r[4];   // Case fatality risk
    real omega = x_r[5];   // Waning immunity rate
    real gamma = x_r[6];   // Shedding rate to water
    real xi = x_r[7];      // Decay rate of water pathogen

    real N = S + I + R;    // Total population

    // Transmission rates
    real beta_p = R_0p * (mu + delta) / N; // P2P transmission rate
    real beta_w = R_0w * (mu + delta) * xi / gamma / N; // Waterborne transmission rate
    real lambda_p = beta_p * I;   // Force of infection (P2P)
    real lambda_w = beta_w * W;   // Force of infection (water)

    // ODEs
    real dS_dt = B * N + omega * R - (lambda_p + lambda_w + mu) * S;
    real dI_dt = (lambda_p + lambda_w) * S - (delta + mu) * I;
    real dR_dt = delta * (1 - alpha) * I - (omega + mu) * R;
    real dW_dt = gamma * I - xi * W;
    real dCumInc_dt = (lambda_p + lambda_w) * S;

    return {dS_dt, dI_dt, dR_dt, dW_dt, dCumInc_dt};
  }

  // Solve the SIRS model using rk45 integrator
  matrix solve_ode(real[] ts, real[] y0, real[] theta, data real[] x_r, data int[] x_i) {
    return to_matrix(integrate_ode_rk45(sirs_w, y0, 0.0, ts, theta, x_r, x_i));
  }
}

data {
  int<lower=1> n_weeks;                 // Total number of weeks to simulate
  int<lower=0, upper=n_weeks> n_water;  // Number of water measurements
  real<lower=0> B;                      // Birth rate
  real<lower=0> mu;                     // Mortality rate
  real<lower=0> delta;                  // Recovery rate
  real<lower=0> alpha;                  // Case fatality
  real<lower=0> omega;                  // Immunity waning rate
  real<lower=0> gamma;                  // Shedding rate
  real<lower=0> xi;                     // Pathogen decay rate
  real<lower=0> N0;                     // Initial population size
  real<lower=0, upper=1> f_w;           // Scaling for water observations

  array[5] real y0;                     // Initial state vector
  array[n_weeks] int cases;            // Weekly case data
  array[n_water] int water;            // Water concentration observations
  int compute_likelihood;              // Flag for whether to compute likelihood
}

transformed data {
  array[7] real x_r;      // Packed real inputs for the ODE system
  array[0] int x_i;       // No integer inputs to the ODE system
  array[n_weeks] real ts; // Time points

  x_r[1] = B;
  x_r[2] = mu;
  x_r[3] = delta;
  x_r[4] = alpha;
  x_r[5] = omega;
  x_r[6] = gamma;
  x_r[7] = xi;

  for (ii in 1:n_weeks) ts[ii] = ii;
}

parameters {
  real<lower=0> R_0m1;              // R0 - 1 (log-normal prior for R0)
  real<lower=0, upper=1> R_0p_prop; // Proportion of transmission from P2P
  real<lower=0, upper=1> f;         // Case reporting probability
}

transformed parameters {
  real R_0 = 1 + R_0m1;                // Reconstructed total R0
  real R_0p = R_0 * R_0p_prop;         // P2P component of R0
  real R_0w = R_0 * (1 - R_0p_prop);   // Waterborne component of R0
  array[2] real theta = {R_0p, R_0w};  // Parameter vector for ODE solver

  array[n_weeks, 5] real<lower=0> y;   // ODE output: S, I, R, W, CumInc
  array[n_weeks] real<lower=0> mcases; // Model-predicted case counts
  array[n_water] real<lower=0> mwater; // Model-predicted water concentrations

  y = integrate_ode_rk45(sirs_w, y0, 0.0, ts, theta, x_r, x_i);

  mcases[1] = y[1, 5] * f;
  for (ii in 2:n_weeks)
    mcases[ii] = (y[ii, 5] - y[ii - 1, 5]) * f;

  if (n_water > 0)
    for (ii in (n_weeks - n_water + 1):n_weeks)
      mwater[ii - n_weeks + n_water] = y[ii, 4] * f_w;
}

model {
  // Priors
  R_0m1 ~ lognormal(log(3) - 0.5, 1);   // Prior for R0 - 1
  R_0p_prop ~ beta(2,2);                // Prior for proportion P2P
  f ~ beta(1, 9);                       // Sparse reporting prior

  // Likelihood
  if (compute_likelihood == 1) {
    for (ii in 1:n_weeks)
      cases[ii] ~ poisson(mcases[ii]);
    if (n_water > 0)
      for (ii in 1:n_water)
        water[ii] ~ poisson(mwater[ii]);
  }
}

generated quantities {
  vector[n_weeks] log_lik;                    // Log-likelihood vector
  array[n_weeks] real<lower=0> pred_cases;    // Posterior predictive samples for cases
  array[n_water] real<lower=0> pred_water;    // Posterior predictive samples for water

  for (ii in 1:n_weeks) {
    pred_cases[ii] = poisson_rng(mcases[ii]);
    log_lik[ii] = poisson_lpmf(cases[ii] | mcases[ii]);
  }
  for (ii in 1:n_water)
    pred_water[ii] = poisson_rng(mwater[ii]);
}
