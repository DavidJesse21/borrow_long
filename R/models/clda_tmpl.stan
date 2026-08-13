functions {
  /* Compute column means of a matrix
  * Args:
  *   x: matrix to calculate column means of
  * Returns:
  *   vector of column means of x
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
  * Args:
  *   x: design matrix without intercept term
  *   x_means: vector of column means of x
  * Returns:
  *   Mean-centerd matrix  
  */
  matrix center_predictors(matrix x, vector x_means) {
    int n = rows(x);
    int kc = cols(x);
    matrix[n, kc] xc;
    for (i in 1:kc) {
      xc[, i] = x[, i] - x_means[i];
    }
    return xc;
  }

  /* Compute (unnormalized) log-likelihood
  * Args:
  *   y: vector of responses
  *   xc: centered predictors (without intercept)
  *   j: array of subject identifiers
  *   intercept: intercept (from mean-centered parametrization)
  *   b: population-level effects
  *   sd_err: standard deviation
  *   u_i: i'th subject-specific effect
  *   z_i: i'th vector of predictor values corresponding to u_i
  * Returns:
  *   (unnormalized) log-likelihood 
  */
  real calc_loglik(vector y, matrix xc, array[] int j,
                   real intercept, vector b, real sd_err,
                   <%=funs_loglik_uz_args%>) {
    int n = num_elements(y);
    // Initialize term for intercept and subject-specific effects
    vector[n] alpha = rep_vector(0.0, n);
    alpha += intercept;
    // Add subject-specific effect
    for (i in 1:n) {
      alpha[i] += <%=funs_loglik_uz_calc%>;
    }
    // Compute log-likelihood
    return normal_id_glm_lpdf(y | xc, alpha, b, sd_err);
  }

  /* Compute correlated subject-level effects
  * Args:
  *   z: matrix of unscaled subject-level effects
  *   sd: vector of standard deviation parameters
  *   L: cholesky factor correlation matrix
  * Returns:
  *   matrix of scaled subject-level effects
  */
  matrix scale_u_cor(matrix z, vector sd, matrix L) {
    // u is stored in another dimension order than z
    return transpose(diag_pre_multiply(sd, L) * z);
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
  // (Essentially splitting up the design matrix into vectors)
  <%=data_Z_vectors%>
  // Number of subject-level correlations
  int<lower=1> NC;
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
  matrix[M, Q] u;
  // Using vectors speeds up indexing in loops (brms)
  <%=trafoparams_u_init%>
  // Compute actual subject-specific effects
  u = scale_u_cor(z, sd_u, L_u);
  <%=trafoparams_u_get%>
  // Actual intercept
  // Here instead of in `generated quantities` to set prior on it
  real b_intercept = intercept - dot_product(means_X, b);
}

model {
  // Priors
  b_intercept ~ <%=model_prior_intercept%>;
  if (K_grp > 1) {
    b[1:K_grp] ~ <%=model_prior_b_ref%>;
    b[(K_grp + 1):Kc] ~ <%=model_prior_b_trt%>;
  } else {
    b ~ <%=model_prior_b_ref%>;
  }
  sd_err ~ <%=model_prior_sd_err%>;
  to_vector(z) ~ std_normal();
  sd_u ~ <%=model_prior_sd_u%>;
  L_u ~ <%=model_prior_L_u%>;

  // Likelihood
  target += calc_loglik(
    Y, Xc, J,
    intercept, b, sd_err,
    <%=model_loglik_uZ_args%>
  );
}

generated quantities {
  // Compute subject-level correlations
  corr_matrix[Q] Cor_u = multiply_lower_tri_self_transpose(L_u);
  vector<lower=-1,upper=1>[NC] cor_u;
  // Extract upper diagonal of correlation matrix
  for (k in 1:Q) {
    for (j in 1:(k - 1)) {
      cor_u[choose(k - 1, 2) + j] = Cor_u[j, k];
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
