box::use(
  R6[R6Class],
  chk = checkmate,
  brew[brew],
  fs,
  stats[model.matrix, as.formula, sd, na.omit],
  data.table[...]
)

box::use(
  ./clda_splines[CldaSplineModel],
  ./priors_rmap[li_mixfit_to_array]
)


#' CldaSplineModel
#' 
#' @description
#' A constrained longitudinal data analysis (cLDA) model based on natural cubic 
#' splines for modelling the trajectories over time to compare two or more 
#' treatment groups.
#' As a simpler case, a linear model can also be estimated by specifying 
#' `num_inner_knots = 0`.
#' 
#' 
#' @details
#' 
#' ## Prior specification
#' 
#' Priors must be specified for six (6) different classes of parameters, including:
#' - `b_trt`: The regression coefficients for the treatment effects
#' - `sd_err`: The residual standard deviation
#' - `sd_u`: The standarad deviations of the subject-specific effects
#' - `L_u`: The Cholesky factor of the correlation matrix of the
#'            subject-specific effects
#' 
#' @export
CldaSplineRobmixModel = R6Class(
  "CldaSplineRobmixModel",
  inherit = CldaSplineModel,
  
  public = list(
    priors_robmix = NULL,
    
    #' @description
    #' Create a new CldaSplineModel object
    #' 
    #' @param data See documentation of `set_data()` method.
    #' @param vars See documentation of `set_data()` method.
    #' @param visit (`numeric()`)\cr
    #'   Unique and sorted vector of scheduled visits.
    #' @param priors See documentation of `set_priors()` method.
    #' @param priors_robmix See documentationf of `set_priors_robmix()` method.
    #' @param num_inner_knots (`numeric(1)`)\cr
    #'   The number of inner knots for the splines.
    #' @param stan_tmpl_file (`character(1)`)\cr
    #'   Path of the Stan template file.
    #' @param stan_dir (`character(1)`)\cr
    #'   Directory for storing Stan files (code file, model executable).
    #'   By default (`NULL`) a temporary directory is created for this.
    #' @param compile (`logical(1)`)\cr
    #'   Whether or not to directly compile the model.
    #' @param ... (`any`)\cr
    #'   Additional arguments passed to `cmdstanr::cmdstan_model()`.
    initialize = function(data,
                          vars = list(outcome = "y", time = "time", trt = "trt", id = "usubjid"),
                          visits,
                          priors,
                          priors_robmix,
                          num_inner_knots = 2,
                          stan_tmpl_file = fs$path("R", "models", "clda_robmix_tmpl", ext = "stan"),
                          stan_dir = NULL,
                          compile = FALSE,
                          ...) {
      # Check and set file paths
      chk$assert_true(fs$file_exists(stan_tmpl_file))
      chk$assert_string(stan_dir, null.ok = TRUE)
      if (is.null(stan_dir)) {
        self$stan_dir = fs$file_temp("clda_robmix")
      } else {
        self$stan_dir = stan_dir
      }
      if (!fs$dir_exists(self$stan_dir)) fs$dir_create(self$stan_dir)
      self$stan_tmpl_file = stan_tmpl_file
      self$stan_file = fs$path(self$stan_dir, "clda_robmix", ext = "stan")
      
      # Check misc
      chk$assert_count(num_inner_knots)
      chk$assert_flag(compile)
      
      # Set up model specification, write Stan file, and create CmdStanModel object
      self$visits = visits
      private$num_inner_knots = num_inner_knots
      self$set_data(data, vars)
      self$set_priors_robmix(priors_robmix)
      self$set_priors(priors)
      
      return(invisible(self))
    },
    
    
    #' @description
    #' Set (new) priors for the model
    #' 
    #' @param priors (`list()`)\cr
    #'   A named list of strings containing the following elements:
    #'   - `b_trt`: prior for the vector of regression coefficients
    #'   - `sd_err`: prior for the residual standard deviation
    #'   - `sd_u`: prior for the standard deviations of the subject-specific effects
    #'   - `L_u`: prior for the (Cholesky factor of the) correlation matrix of the
    #'            subject-specific effects
    set_priors = function(priors, update = TRUE, compile = FALSE, ...) {
      chk$assert_list(priors, types = "character", len = 4)
      chk$assert_set_equal(names(priors), c("b_trt", "sd_err", "sd_u", "L_u"))
      chk$assert_flag(update)
      
      self$priors = priors
      
      if (update) {
        private$write_stan_file()
        self$update_stan_model(compile = compile, ...)
      } else {
        return(invisible(self))
      }
    },
    
    #' @description 
    #' Set (new) robust mixture priors for the model
    #' 
    #' @param priors_robmix (`robmix`)\cr
    #'   A robust mixture prior object either returned by `mixfit_multiple()`, 
    #'   `robustify_multiple()`, or `robustify_student_t()`.
    set_priors_robmix = function(priors_robmix) {
      if (is.null(private$robmix_type)) {
        chk$assert_multi_class(priors_robmix, c("robmix_mixfit", "robmix_student_t"))
        private$robmix_type = class(priors_robmix)[[1]]
      } else {
        chk$assert_class(priors_robmix, private$robmix_type)
      }
      if (inherits(priors_robmix, "robmix_mixfit")) {
        chk$assert_true(length(priors_robmix) == ncol(self$spline) + 1)
      }
      if (inherits(priors_robmix, "robmix_student_t")) {
        chk$assert_true(nrow(priors_robmix) == ncol(self$spline) + 1)
      }
      
      self$priors_robmix = priors_robmix
      return(invisible(self))
    },
    
    #' @description
    #' Prepare the data list required for the Stan program
    make_standata = function() {
      # Remove NA rows for Stan
      dt = na.omit(self$data)
      
      # Design matrices for population and subject-specific effects
      X = model.matrix(self$formula, data = dt)
      Z = model.matrix(self$re_formula, data = dt)
      
      # Prepare Stan data
      standata = list(
        N = nrow(dt),
        M = uniqueN(dt[[self$vars$id]]),
        Y = dt[[self$vars$outcome]],
        X = X,
        K = ncol(X),
        Kc = ncol(X) - 1,
        K_grp = if (is.null(self$vars$trt)) 0 else (ncol(X) - 1) / 2,
        Q = ncol(Z),
        J = as.integer(factor(dt[[self$vars$id]])),
        NC = ncol(Z) * (ncol(Z) - 1) / 2
      )
      
      # Data for subject-specific effects needs to be provided as separate vectors
      standata_re = lapply(1:ncol(Z), \(j) Z[, j])
      names(standata_re) = paste0("Z_", 1:ncol(Z))
      
      # "Data"/Parameters for robust mixture priors
      if (private$robmix_type == "robmix_mixfit") {
        standata_robmix = list(
          K_robmix = ncol(self$priors_robmix[[1]]),
          X_robmix = li_mixfit_to_array(self$priors_robmix, stan = TRUE),
          student_robmix = as.integer(attr(self$priors_robmix, "rob_student"))
        )
      } else if (private$robmix_type == "robmix_student_t") {
        standata_robmix = list(
          X_robmix = as.matrix(self$priors_robmix[, -1])
        )
      }
      
      # Put everything together
      standata = c(standata, standata_re, standata_robmix)
      
      return(standata)
    }
  ),
  
  private = list(
    # Determines which kind of robmix prior will/can be used
    # (either mixture or student-t approximation).
    robmix_type = NULL,
    
    # Write the Stan file for the specified model
    write_stan_file = function() {
      Z = model.matrix(self$re_formula, data = self$data)
      Q = ncol(Z)
      
      # functions block
      funs_loglik_uz_args = sprintf("vector u_%d, vector z_%d", 1:Q, 1:Q) |>
        paste0(collapse = ",\n                   ")
      
      funs_loglik_uz_calc = sprintf("u_%d[j[i]] * z_%d[i]", 1:Q, 1:Q) |>
        paste0(collapse = " + ")
      
      # data block
      data_Z_vectors = sprintf("vector[N] Z_%d;", 1:Q) |>
        paste0(collapse = "\n  ")
      
      if (private$robmix_type == "robmix_mixfit") {
        data_robmix = c(
          "int<lower=1> K_robmix;",
          "array[K_grp + 1] matrix[K_robmix, 3] X_robmix;",
          "int student_robmix;"
        ) |>
          paste0(collapse = "\n  ")
      } else if (private$robmix_type == "robmix_student_t") {
        data_robmix = "matrix[K_grp + 1, 6] X_robmix;"
      }
      
      # transformed parameters block
      trafoparams_u_init = sprintf("vector[M] u_%d;", 1:Q) |>
        paste0(collapse = "\n  ")
      
      trafoparams_u_get = sprintf("u_%d = u[, %d];", 1:Q, 1:Q) |>
        paste0(collapse = "\n  ")
      
      # model block (priors)
      if (private$robmix_type == "robmix_mixfit") {
        robmix_names = names(self$priors_robmix)
        robmix_i = seq_along(robmix_names)
        model_prior_robmix = sprintf(
          "%s ~ robmix1(X_robmix[%d, , 1], X_robmix[%d, , 2], X_robmix[%d, , 3], student_robmix);",
          robmix_names, robmix_i, robmix_i, robmix_i
        ) |>
          paste0(collapse = "\n  ")
      } else if (private$robmix_type == "robmix_student_t") {
        robmix_names = self$priors_robmix$variable
        robmix_i = 1:nrow(self$priors_robmix)
        robmix_str_args = c(
          list(
            "%s ~ robmix2(X_robmix[%s, 1], X_robmix[%s, 2], X_robmix[%s, 3], X_robmix[%s, 4], X_robmix[%s, 5], X_robmix[%s, 6]);",
            robmix_names
          ),
          rep(list(robmix_i), 6)
        )
        model_prior_robmix = do.call(sprintf, robmix_str_args) |>
          paste0(collapse = "\n  ")
      }
      
      model_prior_b_trt = sprintf(
        "b[%s:Kc] ~ %s;",
        nrow(self$priors_robmix), self$priors$b_trt
      )
      
      model_prior_sigma = self$priors$sd_err
      model_prior_sd_u = self$priors$sd_u
      model_prior_L_u = self$priors$L_u
      
      # model block (likelihood)
      model_loglik_uZ_args = sprintf("u_%d, Z_%d", 1:Q, 1:Q) |>
        paste0(collapse = ",\n    ")
      
      # Write Stan file
      brew(self$stan_tmpl_file, self$stan_file)
      
      return(self$stan_file)
    }
  )
)
