
library(rstan)
 library(ggplot2)
 library(gridExtra)
 install.packages("brms")
 library(brms)
 library(loo)
rstan_options(auto_write = TRUE)
## rstan_options(javascript = FALSE)
options(mc.cores = parallel::detectCores())

## Load data
dat <- read.csv("/Users/justin/Desktop/model_fitting_assigment/epi_data.csv")
water.vec <- dat[!is.na(dat[, 3]), 3]

# Fixed parameters
n_weeks_data <- nrow(dat)
n_weeks_water <- length(water.vec)
B <- 1 / 75 / 52 
mu <- 1 / 75 / 52
delta <- 7 / 4 # 4 days
alpha <- 1 / 1000
omega <- 1 / 52
gamma <- 1
xi <- 1 / 10
f_w <- 1e-2

## initial conditions
N0 <- 1e5
y0 <- c(
  S = N0 - 1,
  I = 1,
  R = 0
)
y0["W"] <- 0
y0["CumInc"] <- 0

## data for Stan
data <- list(
  n_weeks = n_weeks_data,
  n_water = n_weeks_water,
  B = B,
  mu = mu,
  delta = delta,
  alpha = alpha,
  omega = omega,
  gamma = gamma,
  xi = xi,
  N0 = N0,
  f_w = f_w,
  y0 = y0,
  cases = dat[, 2],
  water = water.vec,
  compute_likelihood = 1
)

## number of MCMC steps
niter <- 4000
nwarmup <- 2000
nchains <- 4

## Run the Stan model
model1samples <- stan(
  "model1.stan",
  iter = niter,
  warmup = nwarmup,
  data = data,
  chains = nchains,
  cores = nchains,
  seed = 31415,
  refresh = 100,
)

# Define core parameters for posterior summaries
pars = c("R_0m1", "R_0p_prop", "f")
pars_trans <- c("R_0", "R_0p", "R_0w")


# Print summary of posterior samples for core parameters
print(model1samples, pars = pars)

# Density plots for posterior samples
stan_dens(model1samples, pars = pars)
stan_dens(model1samples, pars = pars, separate_chains = TRUE)
stan_dens(model1samples, pars = pars_trans)


# Extract and plot predicted case values over time
t <- 1:length(data$cases)
smr_pred_case <- cbind(
  as.data.frame(summary(model1samples, pars = "pred_cases", probs = c(0.05, 0.5, 0.95))$summary),
  t = t,
  cases = data$cases
)
colnames(smr_pred_case) <- make.names(colnames(smr_pred_case))

# Plot posterior predictive distribution for cases
ggplot(smr_pred_case, aes(x = t)) +
  geom_ribbon(aes(ymin = X5., ymax = X95.), fill = "steelblue", alpha = 0.35) +
  geom_line(aes(y = X50.), color = "steelblue") +
  geom_point(aes(y = cases)) +
  labs(x = "Week", y = "Number of Cases", title = "Posterior Predictive Distribution of Weekly Cases (Baseline Model)")

# Extract and plot predicted water values
t_water <- 1:length(data$water)
smr_pred_water <- cbind(
  as.data.frame(summary(model1samples, pars = "pred_water", probs = c(0.05, 0.5, 0.95))$summary),
  t_water,
  water = data$water
)
colnames(smr_pred_water) <- make.names(colnames(smr_pred_water))

# Plot posterior predictive distribution for water measurements
ggplot(smr_pred_water, aes(x = t_water)) +
  geom_ribbon(aes(ymin = X5., ymax = X95.), fill = "steelblue", alpha = 0.35) +
  geom_line(aes(y = X50.), color = "steelblue") +
  geom_point(aes(y = water)) +
  labs(x = "Week", y = "Water Measurements", title = "Posterior Predictive Distribution of Water Measurements (Baseline Model)")

# Run HMC diagnostics and traceplots for the model
check_hmc_diagnostics(model1samples)
traceplot(model1samples, pars = pars)


# Perform prior predictive check (disable likelihood)
data$compute_likelihood <- 0
model_prior <- stan_model("model1.stan")
fit_sir_prior <- sampling(model_prior, data = data, chains = 4, seed = 0)
s_prior <- rstan::extract(fit_sir_prior)

# Plot prior distribution of R0
ggplot(tibble(r = s_prior$R_0)) +
  geom_density(aes(x = r), fill = "orange", alpha = 0.6) +
  geom_vline(xintercept = c(1, 10), color = "red", linetype = 2) +
  scale_x_log10() +
  scale_y_continuous(expand = expansion(c(0, .05))) +
  labs(x = "Basic reproduction number (log)", y = "Prior density")


# Refit the model using only case data (drop water data)
data$n_water <- 0
data$water <- numeric(0)
data$compute_likelihood <- 1

# Fit Stan model without water data
model1caseonly <- stan(
  "model1.stan",
  iter = niter,
  warmup = nwarmup,
  data = data,
  chains = nchains,
  cores = nchains,
  seed = 31415,
  refresh = 100
)

# Extract and print posterior for case-only model
s_caseonly <- rstan::extract(model1caseonly)
print(model1caseonly, pars = c("R_0m1", "R_0p_prop", "f"))
stan_dens(model1caseonly, pars = c("R_0m1", "R_0p_prop", "f"))
stan_dens(model1caseonly, pars = c("R_0", "R_0p", "R_0w"))

# Posterior predictions for case-only model
smr_pred_case_only <- cbind(
  as.data.frame(summary(model1caseonly, pars = "pred_cases", probs = c(0.05, 0.5, 0.95))$summary),
  t = t,
  cases = data$cases
)
colnames(smr_pred_case_only) <- make.names(colnames(smr_pred_case_only))

# Plot case-only predictions
ggplot(smr_pred_case_only, aes(x = t)) +
  geom_ribbon(aes(ymin = X5., ymax = X95.), fill = "steelblue", alpha = 0.35) +
  geom_line(aes(y = X50.), color = "steelblue") +
  geom_point(aes(y = cases)) +
  labs(x = "Week", y = "Number of Cases", title = "Posterior Predictive Distribution of Weekly Cases (Case-Only Model)")


  
# Re-insert water data to fit the intervention model
data$n_water = n_weeks_water
data$water = water.vec
data$compute_likelihood = 1

# Fit intervention model with post-week-52 intervention effect
model2 <- stan(
  "question8.stan",
  iter = niter,
  warmup = nwarmup,
  data = data,
  chains = nchains,
  cores = nchains,
  seed = 31415,
  refresh = 100
)

# Print and check posterior summaries and diagnostics
print(model2, pars = c("R_0m1", "R_0p_prop", "f", "intervention", "R_0", "R_0p", "R_0w"))
check_hmc_diagnostics(model2)
traceplot(model2, pars = c("R_0m1", "R_0p_prop", "f", "intervention", "R_0", "R_0p", "R_0w"))

# Posterior predictions for intervention model: cases
pred_case_intervention <- cbind(
  as.data.frame(summary(model2, pars = "pred_cases", probs = c(0.05, 0.5, 0.95))$summary),
  t = t,
  cases = data$cases
)
colnames(pred_case_intervention) <- make.names(colnames(pred_case_intervention))

# Plot intervention model predictions for cases
ggplot(pred_case_intervention, aes(x = t)) +
  geom_ribbon(aes(ymin = X5., ymax = X95.), fill = "steelblue", alpha = 0.35) +
  geom_line(aes(y = X50.), color = "steelblue") +
  geom_point(aes(y = cases)) +
  labs(x = "Week", y = "Number of Cases", title = "Posterior Predictive Distribution of Weekly Cases (Intervention Model)")

# Posterior predictions for intervention model: water
t_water <- 1:length(data$water)
pred_water_intervention <- cbind(
  as.data.frame(summary(model2, pars = "pred_water", probs = c(0.05, 0.5, 0.95))$summary),
  t_water,
  water = data$water
)
colnames(pred_water_intervention) <- make.names(colnames(pred_water_intervention))

# Plot water predictions for intervention model
ggplot(pred_water_intervention, aes(x = t_water)) +
  geom_ribbon(aes(ymin = X5., ymax = X95.), fill = "steelblue", alpha = 0.35) +
  geom_line(aes(y = X50.), color = "steelblue") +
  geom_point(aes(y = water)) +
  labs(x = "Week", y = "Water Measurements", title = "Posterior Predictive Distribution of Water Measurements (Intervention Model)")

# Save models to disk
saveRDS(model2, file = "question8_intervention_model.rds")
saveRDS(model1samples, file = "The Baseline model.rds")
saveRDS(fit_sir_prior, file = "The model for testing the Priors.rds")
saveRDS(model1caseonly, file = "The Baseline model without water.rds")

# Compare models using WAIC and LOO
install.packages("loo")
library(loo)
loglik_base <- extract_log_lik(model1samples, merge_chains = FALSE)
loglik_inter <- extract_log_lik(model2, merge_chains = FALSE)

loo_base <- loo(loglik_base)
loo_inter <- loo(loglik_inter)
loo_compare(loo_base, loo_inter)

# Compute WAIC
waic_result1 <- waic(loglik_base)
waic_result2 <- waic(loglik_inter)
loo_compare(waic_result1, waic_result2)





  
  
  
 

