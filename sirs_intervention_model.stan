// Define the ODE system for SIRS model with waterborne and person-to-person transmission
functions {
  real[] sirs_w(real t, real[] y, real[] theta, real[] x_r, int[] x_i) {
    // Compartments
    real S = y[1];  // Susceptible
    real I = y[2];  // Infected
    real R = y[3];  // Recovered
    real W = y[4];  // Pathogen concentration in water
    real CumInc = y[5];  // Cumulative incidence

    // Transmission parameters
    real R_0p = theta[1];  // person-to-person R0
    real R_0w = theta[2];  // waterborne R0
    real intervention = theta[3];  // effect of intervention

    // Epidemiological constants
    real B = x_r[1];
    real mu = x_r[2];
    real delta = x_r[3];
    real alpha = x_r[4];
    real omega = x_r[5];
    real gamma = x_r[6];
    real xi = x_r[7];

    real N = S + I + R;  // Total population

    // Force of infection
    real beta_p = R_0p * (mu + delta) / N;
    real beta_w = R_0w * (mu + delta) * xi / gamma / N;
    real lambda_p = beta_p * I;
    real lambda_w = beta_w * W;

    // Intervention reduces waterborne transmission after week 52
    if (t > 52) {
      lambda_w = lambda_w * (1 - intervention);
    }

    // ODEs
    real dS_dt = B * N + omega * R - (lambda_p + lambda_w + mu) * S;
    real dI_dt = (lambda_p + lambda_w) * S - (delta + mu) * I;
    real dR_dt = delta * (1 - alpha) * I - (omega + mu) * R;
    real dW_dt = gamma * I - xi * W;
    real dCumInc_dt = (lambda_p + lambda_w) * S;

    return {dS_dt, dI_dt, dR_dt, dW_dt, dCumInc_dt};
  }

  // Solve the ODE using RK45 method
  matrix solve_ode(real[] ts, real[] y0, real[] theta, data real[] x_r, data int[] x_i) {
    return to_matrix(integrate_ode_rk45(sirs_w, y0, 0.0, ts, theta, x_r, x_i));
  }
}

data {
  // Input dimensions
  int<lower=1> n_weeks;
  int<lower=0, upper=n_weeks> n_water;

  // Fixed parameters
  real<lower=0> B, mu, delta, alpha, omega, gamma, xi, N0;
  real<lower=0, upper=1> f_w;  // Reporting rate for water data

  // Initial conditions and observations
  array[5] real y0;
  array[n_weeks] int cases;
  array[n_water] int water;

  int compute_likelihood;  // Binary flag for prior predictive check
}

transformed data {
  array[7] real x_r;  // Vector of constants for ODE
  array[0] int x_i;
  x_r[1] = B; x_r[2] = mu; x_r[3] = delta; x_r[4] = alpha;
  x_r[5] = omega; x_r[6] = gamma; x_r[7] = xi;

  // Weekly time points
  array[n_weeks] real ts;
  for (ii in 1:n_weeks) ts[ii] = ii;
}

parameters {
  // Main parameters to be estimated
  real<lower=0> R_0m1;  // Offset for total R0
  real<lower=0, upper=1> R_0p_prop;  // Proportion of R0 from person-to-person
  real<lower=0, upper=1> f;  // Reporting proportion
  real<lower=0, upper=1> intervention;  // Waterborne reduction after week 52
}

transformed parameters {
  // Recalculate R0 and components
  real R_0 = 1 + R_0m1;
  real R_0p = R_0 * R_0p_prop;
  real R_0w = R_0 * (1 - R_0p_prop);

  // Parameter vector for ODE
  array[3] real theta = {R_0p, R_0w, intervention};

  // Solve ODE
  array[n_weeks, 5] real<lower=0> y = integrate_ode_rk45(sirs_w, y0, 0.0, ts, theta, x_r, x_i);

  // Predicted observed cases and water
  array[n_weeks] real<lower=0> mcases;
  array[n_water] real<lower=0> mwater;

  mcases[1] = y[1, 5] * f;
  for (ii in 2:n_weeks)
    mcases[ii] = (y[ii, 5] - y[ii - 1, 5]) * f;

  if (n_water > 0) {
    for (ii in (n_weeks - n_water + 1):n_weeks)
      mwater[ii - n_weeks + n_water] = y[ii, 4] * f_w;
  }
}

model {
  // Priors
  intervention ~ beta(2, 2);
  R_0m1 ~ lognormal(log(3) - 0.5, 1);
  R_0p_prop ~ beta(2, 2);
  f ~ beta(1, 9);

  // Likelihood (conditional)
  if (compute_likelihood == 1) {
    for (ii in 1:n_weeks)
      cases[ii] ~ poisson(mcases[ii]);
    if (n_water > 0) {
      for (ii in 1:n_water)
        water[ii] ~ poisson(mwater[ii]);
    }
  }
}

generated quantities {
  // Log-likelihood and predicted draws
  vector[n_weeks] log_lik;
  array[n_weeks] real<lower=0> pred_cases;
  array[n_water] real<lower=0> pred_water;

  for (ii in 1:n_weeks) {
    pred_cases[ii] = poisson_rng(mcases[ii]);
    log_lik[ii] = poisson_lpmf(cases[ii] | mcases[ii]);
  }
  for (ii in 1:n_water) {
    pred_water[ii] = poisson_rng(mwater[ii]);
  }
}
