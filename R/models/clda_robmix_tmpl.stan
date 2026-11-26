functions {
  /* Compute column means of a matrix
  *
  * @param x: Matrix to calculate column means of.
  *
  * @return Vector of column means of x.
  */
  vector col_means(matrix x) {
    int k = cols(x);
    vector[k] means_x;
    for (i in 1:k) {
      means_x[i] = mean(x[, i]);
    }
    return means_x;
  }

  /* Mean-center predictors
  *
  * @param x: Design matrix without intercept term.
  * @param x_means: Vector of column means of x.
  *
  * @return Mean-centerd matrix.
  */
  matrix center_predictors(matrix x, vector x_means) {
    int n = rows(x);
    return x - rep_matrix(x_means', n);
  }

  /* Compute (unnormalized) log-likelihood
  *
  * @param y: vector of responses
  * @param xc: centered predictors (without intercept)
  * @param z: subject-effects design matrix
  * @param j: array of subject identifiers
  * @param intercept: intercept (from mean-centered parametrization)
  * @param b: population-level effects
  * @param u_ subject-specific effects
  * @param sd_err: standard deviation
  * 
  * @return (Unnormalized) Log-likelihood 
  */
  real calc_loglik(vector y, matrix xc, matrix z, array[] int j,
                   real intercept, vector b, matrix u, real sd_err) {
    // Initialize term for intercept and subject-specific effects
    vector[num_elements(y)] alpha = intercept + rows_dot_product(z, u[j]);
    
    // Compute log-likelihood
    return normal_id_glm_lpdf(y | xc, alpha, b, sd_err);
  }

  /* Compute correlated subject-level effects
  * 
  * @param z: matrix of unscaled subject-level effects
  * @param sd: vector of standard deviation parameters
  * @param L: cholesky factor correlation matrix
  * 
  * @return Matrix of scaled subject-level effects
  */
  matrix scale_u_cor(matrix z, vector sd, matrix L) {
    // u is stored in another dimension order than z
    return transpose(diag_pre_multiply(sd, L) * z);
  }
  
  /* Robust mixture prior
  *
  * This version of the robust mixture prior is based on a parametric approximation  
  * using a student-t distribution.
  *
  * @param y: latent variable/parameter to which the prior is applied to
  * @param w_inf: mixture weight of the informative component
  * @param mu: ocation parameter for both (informative and robust) components of the prior
  * @param sigma_inf: scale parameter of the informative component's distribution
  * @param nu_inf: shape parameter (degrees of freedom) of the informative component's distribution
  * @param sigma_rob: scale parameter of the robust component's distribution
  * @param nu_rob: shape parameter (degrees of freedom) of the robust component's distribution
  */
  real robmix_lpdf(real y, real w_inf, real mu,
                   real sigma_inf, real nu_inf,
                   real sigma_rob, real nu_rob) {
    real lp_inf = student_t_lpdf(y | nu_inf, mu, sigma_inf);
    
    // Non-robustified MAP prior
    if (sigma_rob == 0) {
      return lp_inf;
    }
    
    // rMAP prior
    real lp_rob;
    if (is_inf(nu_rob)) {
      lp_rob = normal_lpdf(y | mu, sigma_rob);
    } else {
      lp_rob = student_t_lpdf(y | nu_rob, mu, sigma_rob);
    }
    return log_mix(w_inf, lp_inf, lp_rob);
  }
}

data {
  // Number of observations
  int<lower=1> N;
  // Number of subjects
  int<lower=1> M;
  // Response variable
  vector[N] Y;
  // Number of population-level effects
  int<lower=1> K;
  // Number of population-level effects specific to treatment group
  int<lower=0> K_grp;
  // Population-level design matrix
  matrix[N, K] X;
  // Number of population-level effects after centering
  int<lower=1> Kc;
  // Number of subject-specific ("random") effects
  int<lower=1> Q;
  // Subject indicators
  array[N] int<lower=1> J;
  // Subject-level predictors
  // Subject-level predictors
  matrix[N, Q] Z;
  // Number of subject-level correlations
  int<lower=1> NC;
  // Robust mixture prior parameters
  matrix[K_grp + 1, 6] X_robmix;
}

transformed data {
  // Centered version of X without an intercept
  vector[Kc] means_X = col_means(X[, 2:K]);
  matrix[N, Kc] Xc = center_predictors(X[, 2:K], means_X);
}

parameters {
  // Regression coefficients
  real intercept;
  vector[Kc] b;
  // Residual standard deviation
  real<lower=0> sd_err;
  // Standard deviations of subject-specific effects
  vector<lower=0>[Q] sd_u;
  // Standardized subject-specific effects
  matrix[Q, M] z;
  // Cholesky factor of correlation matrices
  cholesky_factor_corr[Q] L_u;
}

transformed parameters {
  // Actual subject-specific effects
  matrix[M, Q] u = scale_u_cor(z, sd_u, L_u);
  // Actual intercept
  // Here instead of in `generated quantities` to set prior on it
  real b_intercept = intercept - dot_product(means_X, b);
}

model {
  // Robust mixture prior
  ${prior_robmix}
  
  // Remaining priors
  b[(K_grp + 1):Kc] ~ ${prior_b_trt};
  sd_err ~ ${prior_sd_err};
  to_vector(z) ~ std_normal();
  sd_u ~ ${prior_sd_u};
  L_u ~ ${prior_L_u};

  // Likelihood
  target += calc_loglik(Y, Xc, Z, J, intercept, b, u, sd_err);
}

generated quantities {
  // Compute subject-level correlations
  corr_matrix[Q] Cor_u = multiply_lower_tri_self_transpose(L_u);
  vector<lower=-1,upper=1>[NC] cor_u;
  // Extract upper diagonal of correlation matrix
  int pos = 1;
  for (k in 1:Q) {
    for (j in 1:(k - 1)) {
      cor_u[pos] = Cor_u[j, k];
      pos += 1;
    }
  }
  
  // Separate regression coefficients belonging to treatment group
  vector[K_grp] b_ref; 
  vector[K_grp] b_trt;
  if (K_grp > 0) {
    b_ref = b[1:K_grp];
    b_trt = b[(K_grp + 1):Kc];
  }
}
