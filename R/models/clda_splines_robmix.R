box::use(
  R6[R6Class],
  chk = checkmate,
  fs,
  stats[model.matrix, na.omit],
  data.table[...]
)

box::use(
  ./clda_splines[CldaSplineModel],
  ./templating[write_stan_file]
)


#' CldaSplineRobmixModel
#'
#' @description
#' A constrained longitudinal data analysis (cLDA) model based on natural cubic
#' splines, where the control group intercept and trajectory parameters are given
#' a robust mixture prior (rMAP) based on a student-t parametric approximation.
#' Treatment group effects receive separate user-specified priors.
#' A linear model can be estimated by setting `num_inner_knots = 0`.
#'
#' @details
#'
#' ## Prior specification
#'
#' Control group priors are specified via `priors_robmix`, a `robmix_student_t`
#' object as returned by `robustify_student_t()`. It must have one row per
#' control-arm parameter: the intercept plus one per spline basis column
#' (`ncol(self$spline) + 1` rows total, or `2` rows for a linear model).
#'
#' Additional priors must be specified for four (4) remaining parameter classes:
#' - `b_trt`: Regression coefficients for the treatment effects
#' - `sd_err`: The residual standard deviation
#' - `sd_u`: Standard deviations of the subject-specific effects
#' - `L_u`: Cholesky factor of the correlation matrix of the subject-specific effects
#'
#' @export
CldaSplineRobmixModel = R6Class(
  "CldaSplineRobmixModel",
  inherit = CldaSplineModel,
  
  public = list(
    #' @field priors_robmix (`robmix_student_t`)\cr
    #'   Robust mixture prior object for the control arm parameters, as returned
    #'   by `robustify_student_t()`. One row per control-arm parameter.
    priors_robmix = NULL,
    
    #' @description
    #' Create a new `CldaSplineRobmixModel` object.
    #'
    #' @param data (`data.frame`)\cr
    #'   Trial data. Must contain columns named in `vars`.
    #' @param vars (`list(4)`)\cr
    #'   Named list with elements `outcome` (`character(1)`), `time` (`character(1)`),
    #'   `trt` (`character(1)` or `NULL`), and `id` (`character(1)`).
    #' @param visits (`numeric()`)\cr
    #'   Unique and sorted vector of scheduled visits.
    #' @param priors (`list(4)`)\cr
    #'   Named list of Stan prior strings (see `$set_priors()`).
    #' @param priors_robmix (`robmix_student_t`)\cr
    #'   Robust mixture prior for the control arm (see `$set_priors_robmix()`).
    #' @param num_inner_knots (`integer(1)`)\cr
    #'   Number of inner knots for the spline. Use `0` for a linear model.
    #' @param stan_tmpl_file (`character(1)`)\cr
    #'   Path to the Stan template file. Defaults to `stan/clda_robmix_tmpl.stan`.
    #' @param stan_dir (`character(1)` or `NULL`)\cr
    #'   Directory for generated/compiled Stan files. A temporary directory is
    #'   used when `NULL`.
    #' @param compile (`logical(1)`)\cr
    #'   Whether to compile the Stan model immediately after writing it.
    #' @param ... Additional arguments forwarded to `cmdstan_model()`.
    #' @returns A new `CldaSplineRobmixModel` object (invisibly).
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
      self$set_priors(priors, compile = compile, ...)
      
      return(invisible(self))
    },
    
    #' @description
    #' Set or update the prior specifications and optionally rewrite/recompile
    #' the Stan model.
    #'
    #' @param priors (`list(4)`)\cr
    #'   Named list of Stan prior strings. Required elements: `b_trt`
    #'   (`character(1)`), `sd_err` (`character(1)`), `sd_u` (`character(1)`),
    #'   `L_u` (`character(1)`). Each value is a Stan distribution expression
    #'   (RHS of the tilde), e.g. `"normal(0, 1)"`.
    #' @param update (`logical(1)`)\cr
    #'   If `TRUE` (default), regenerate the Stan file and call
    #'   `$update_stan_model()`.
    #' @param compile (`logical(1)`)\cr
    #'   Whether to compile the Stan model after updating it.
    #' @param ... Additional arguments forwarded to `cmdstan_model()`.
    #' @returns The object itself (invisibly).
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
    #' Set or update the robust mixture prior for the control arm parameters.
    #'
    #' @param priors_robmix (`robmix_student_t`)\cr
    #'   A `robmix_student_t` object as returned by `robustify_student_t()`.
    #'   Must have one row per control-arm parameter: the intercept plus one per
    #'   spline basis column (`ncol(self$spline) + 1` rows, or `2` for a linear model).
    #' @returns The object itself (invisibly).
    set_priors_robmix = function(priors_robmix) {
      chk$assert_class(priors_robmix, "robmix_student_t")
      n_ref = if (is.null(self$spline)) 1L else ncol(self$spline)
      chk$assert_true(nrow(priors_robmix) == n_ref + 1L)
      
      self$priors_robmix = priors_robmix
      return(invisible(self))
    },
    
    #' @description
    #' Assemble the list of data objects required by the Stan model.
    #' @returns (`list()`)\cr
    #'   Named list suitable for passing to `$mcmc_sample()`.
    make_standata = function() {
      dt = na.omit(self$data)
      
      X = model.matrix(self$formula, data = dt)
      Z = model.matrix(self$re_formula, data = dt)
      
      standata = list(
        N = nrow(dt),
        M = uniqueN(dt[[self$vars$id]]),
        Y = dt[[self$vars$outcome]],
        X = X,
        Z = Z,
        K = ncol(X),
        Kc = ncol(X) - 1,
        K_grp = if (is.null(self$vars$trt)) 0 else (ncol(X) - 1) / 2,
        Q = ncol(Z),
        J = as.integer(factor(dt[[self$vars$id]])),
        NC = ncol(Z) * (ncol(Z) - 1) / 2,
        # Drop the `variable` character column; remaining 6 columns are the
        # student-t rMAP parameters: w_inf, mu, sigma_inf, nu_inf, sigma_rob, nu_rob
        X_robmix = as.matrix(self$priors_robmix[, -1])
      )
      
      return(standata)
    }
  ),
  
  private = list(
    write_stan_file = function() {
      # Build prior statement block for control arm parameters
      # (b_intercept and reference group spline coefficients)
      robmix_names = self$priors_robmix$variable
      robmix_i = seq_along(robmix_names)
      prior_robmix = do.call(
        sprintf,
        c(
          list(
            "%s ~ robmix(X_robmix[%s, 1], X_robmix[%s, 2], X_robmix[%s, 3], X_robmix[%s, 4], X_robmix[%s, 5], X_robmix[%s, 6]);",
            robmix_names
          ),
          rep(list(robmix_i), 6)
        )
      ) |>
        paste(collapse = "\n  ")
      
      subs = list(
        prior_robmix = prior_robmix,
        prior_b_trt  = self$priors$b_trt,
        prior_sd_err = self$priors$sd_err,
        prior_sd_u   = self$priors$sd_u,
        prior_L_u    = self$priors$L_u
      )
      write_stan_file(self$stan_tmpl_file, self$stan_file, subs)
      return(self$stan_file)
    }
  )
)
