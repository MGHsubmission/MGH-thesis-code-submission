data {
  int<lower=0, upper=1> run_estimation;
  int<lower=1> N_samples;
  int<lower=1> N_intervals;
  int<lower=1> N_patients;
  int<lower=1> N_abx_groups;

  array[N_patients] int<lower=1, upper=N_samples> patient_first_sample;
  array[N_intervals] int<lower=1, upper=N_samples> sample_before;
  array[N_intervals] int<lower=1, upper=N_samples> sample_after;
  array[N_samples] int<lower=0, upper=1> previous_censored;

  vector<lower=0>[N_intervals] delta_t;
  matrix[N_intervals, N_abx_groups] abx_group_matrix;

  vector[N_samples] y_abs;
  vector<lower=0>[N_samples] sigma_abs_obs;
  array[N_samples] int<lower=0, upper=1> abs_censored;

  real z_first_prior_mean;
  real<lower=1e-6> z_first_prior_sd;
  real<lower=1e-6> alpha_prior_scale;
  real<lower=1e-6> beta_prior_scale;
  real<lower=1e-6> sigma_process_prior_scale;
  real<lower=1e-6> sigma_swab_prior_scale;
}

parameters {
  real beta_global_abs;
  real<lower=1e-4> tau_beta_abs;
  vector[N_abx_groups] beta_raw;
  real alpha_abs;
  real<lower=1e-4> sigma_process_abs;
  real<lower=1e-4> sigma_swab_abs;
  vector[N_patients] z_first_abs;
  vector[N_intervals] eta_abs;

  // Excess non-quantification component. The persistence coefficient allows
  // non-quantification at one sample to predict the next without forcing the
  // continuous abundance observation variance to absorb that dependence.
  real zi_intercept;
  real zi_persistence;
}

transformed parameters {
  vector[N_abx_groups] beta_abs = beta_global_abs + tau_beta_abs * beta_raw;
  vector[N_samples] z_abs = rep_vector(0, N_samples);

  for (p in 1:N_patients) {
    z_abs[patient_first_sample[p]] = z_first_abs[p];
  }

  for (m in 1:N_intervals) {
    int before = sample_before[m];
    int after = sample_after[m];
    z_abs[after] =
      z_abs[before]
      + alpha_abs * delta_t[m]
      + abx_group_matrix[m] * beta_abs
      + sqrt(delta_t[m]) * sigma_process_abs * eta_abs[m];
  }
}

model {
  alpha_abs ~ normal(0, alpha_prior_scale);
  beta_global_abs ~ normal(0, beta_prior_scale);
  tau_beta_abs ~ normal(0, beta_prior_scale);
  beta_raw ~ std_normal();
  sigma_process_abs ~ normal(0, sigma_process_prior_scale);
  sigma_swab_abs ~ normal(0, sigma_swab_prior_scale);
  z_first_abs ~ normal(z_first_prior_mean, z_first_prior_sd);
  eta_abs ~ std_normal();

  zi_intercept ~ normal(-1, 2);
  zi_persistence ~ normal(0, 1.5);

  if (run_estimation == 1) {
    for (n in 1:N_samples) {
      real sigma_total = sqrt(square(sigma_abs_obs[n]) + square(sigma_swab_abs));
      real zi_logit = zi_intercept + zi_persistence * previous_censored[n];

      if (abs_censored[n] == 1) {
        target += log_sum_exp(
          bernoulli_logit_lpmf(1 | zi_logit),
          bernoulli_logit_lpmf(0 | zi_logit)
            + normal_lcdf(y_abs[n] | z_abs[n], sigma_total)
        );
      } else {
        target += bernoulli_logit_lpmf(0 | zi_logit)
          + normal_lpdf(y_abs[n] | z_abs[n], sigma_total);
      }
    }
  }
}

generated quantities {
  vector[N_samples] log_lik;

  for (n in 1:N_samples) {
    real sigma_total = sqrt(square(sigma_abs_obs[n]) + square(sigma_swab_abs));
    real zi_logit = zi_intercept + zi_persistence * previous_censored[n];

    if (abs_censored[n] == 1) {
      log_lik[n] = log_sum_exp(
        bernoulli_logit_lpmf(1 | zi_logit),
        bernoulli_logit_lpmf(0 | zi_logit)
          + normal_lcdf(y_abs[n] | z_abs[n], sigma_total)
      );
    } else {
      log_lik[n] = bernoulli_logit_lpmf(0 | zi_logit)
        + normal_lpdf(y_abs[n] | z_abs[n], sigma_total);
    }
  }
}
