box::use(
  splines2[nsk],
  R6[R6Class],
  chk = checkmate,
  brew[brew],
  fs,
  stats[model.matrix, as.formula, na.omit],
  data.table[uniqueN],
  cmdstanr[cmdstan_model]
)

box::use(
  ./helpers[make_knot_locations]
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
#' @details
#' 
#' ## Prior specification
#' 
#' Priors must be specified for six (6) different classes of parameters, including:
#' - `b_intercept`: The (common) intercept/mean value at baseline
#' - `b_ref`: The regression coefficients for the reference/control group
#' - `b_trt`: The regression coefficients for the treatment effects
#' - `sd_err`: The residual standard deviation
#' - `sd_u`: The standarad deviations of the subject-specific effects
#' - `L_u`: The Cholesky factor of the correlation matrix of the
#'            subject-specific effects
#' 
#' ## Scheduled visits
#' 
#' When initializing the model object, a vector of scheduled visits needs to be provided.
#' This is only relevant for defining the spline basis and, in fact, only the first 
#' (usually 0) and last visits need to be supplied.
#' Statistical inference is not restricted to the specified visits then.
#' 
#' @export
CldaSplineModel = R6Class(
  "CldaSplineModel",

  public = list(
    data = NULL,
    vars = NULL,
    visits = NULL,
    priors = NULL,
    formula = NULL,
    re_formula = NULL,
    spline = NULL,
    stan_dir = NULL,
    stan_tmpl_file = NULL,
    stan_file = NULL,
    stan_model = NULL,

    #' @description
    #' Create a new CldaSplineModel object
    #' 
    #' @param data See documentation of `set_data()` method.
    #' @param vars See documentation of `set_data()` method.
    #' @param visit (`numeric()`)\cr
    #'   Unique and sorted vector of scheduled visits.
    #' @param priors See documentation of `set_priors()` method.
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
                          num_inner_knots = 2,
                          stan_tmpl_file = fs$path("R", "models", "clda_tmpl", ext = "stan"),
                          stan_dir = NULL,
                          compile = FALSE,
                          ...) {
      # Check and set file paths
      chk$assert_true(fs$file_exists(stan_tmpl_file))
      chk$assert_string(stan_dir, null.ok = TRUE)
      if (is.null(stan_dir)) {
        self$stan_dir = fs$file_temp("clda")
      } else {
        self$stan_dir = stan_dir
      }
      if (!fs$dir_exists(self$stan_dir)) fs$dir_create(self$stan_dir)
      self$stan_tmpl_file = stan_tmpl_file
      self$stan_file = fs$path(self$stan_dir, "clda", ext = "stan")
      
      # Check misc
      chk$assert_numeric(visits, lower = 0, finite = TRUE, unique = TRUE, sorted = TRUE)
      chk$assert_count(num_inner_knots)
      chk$assert_flag(compile)
      
      # Set up model specification, write Stan file, and create CmdStanModel object
      self$visits = visits
      private$num_inner_knots = num_inner_knots
      self$set_data(data, vars)
      self$set_priors(priors)
      
      return(invisible(self))
    },

    #' @description
    #' Set (new) data to be analyzed
    #' 
    #' @param data (`data.frame()`)\cr
    #'   The data that should be analyzed.
    #' @param vars (`list()`)\cr
    #'   A named list of strings containing the following elements:
    #'   - `outcome`: name of the outcome variable
    #'   - `time`: name of the time variable
    #'   - `trt`: name of the treatment variable
    #'   - `id`: name of the variable identifying subjects
    set_data = function(data, vars = NULL) {
      if (is.null(vars)) vars = self$vars
      
      chk$assert_list(vars, types = c("character", "null"), len = 4)
      chk$assert_set_equal(names(vars), c("outcome", "time", "trt", "id"))
      chk$assert_data_frame(data, min.cols = 3)
      chk$assert_subset(unlist(vars, use.names = FALSE), colnames(data))
      
      # Also check that data types are correct
      chk$assert_numeric(data[[vars$outcome]])
      chk$assert_numeric(data[[vars$time]])
      if (!is.null(vars$trt)) chk$assert_factor(data[[vars$trt]])
      # ID variable not clear how to check, so no checks

      # Assign new objects
      self$data = data
      self$vars = vars
      
      # Update model definition (if it changes)
      private$define_model(private$num_inner_knots, self$vars, self$visits)
      
      return(invisible(self))
    },

    #' @description
    #' Set (new) priors for the model
    #' 
    #' @param priors (`list()`)\cr
    #'   A named list of strings containing the following elements:
    #'   - `b_intercept`: prior for the b_intercept
    #'   - `b_ref`: prior for the control/reference group regression coefficients
    #'   - `b_trt`: prior for the treatment group regression coefficients
    #'   - `sd_err`: prior for the residual standard deviation
    #'   - `sd_u`: prior for the standard deviations of the subject-specific effects
    #'   - `L_u`: prior for the (Cholesky factor of the) correlation matrix of the
    #'            subject-specific effects
    set_priors = function(priors, update = TRUE, compile = FALSE, ...) {
      chk$assert_list(priors, types = "character", len = 6)
      chk$assert_set_equal(
        names(priors),
        c("b_intercept", "b_ref", "b_trt", "sd_err", "sd_u", "L_u")
      )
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
    #' Compile the Stan model.
    #' @param ... (`Any`)\cr
    #'   Arguments passed to `CmdStanModel$compile()` method except for `dir`.
    compile_stan_model = function(...) {
      self$stan_model$compile(dir = self$stan_dir, ...)
      return(invisible(self))
    },

    #' @description
    #' Update the Stan model.
    #' Primarily used when setting new priors.
    update_stan_model = function(compile = FALSE, ...) {
      self$stan_model = cmdstan_model(
        self$stan_file,
        compile = compile,
        dir = self$stan_dir,
        ...
      )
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

      # Put everything together
      standata = c(standata, standata_re)

      return(standata)
    },
    
    #' @description
    #' Run Stan's MCMC sampling algorithm.
    #' By default (`NULL`) data is created via `make_standata()` method.
    #' See `cmdstanr::sample()` method for detailed documentation of this and all other arguments.
    mcmc_sample = function(data = NULL,
                           chains = 4,
                           parallel_chains = 4,
                           iter_warmup = 1000,
                           iter_sampling = 1000,
                           refresh = 1000,
                           show_exceptions = FALSE,
                           ...) {
      if (length(self$stan_model$exe_file()) == 0) {
        stop("Stan model needs to be compiled first.")
      }
      
      if (is.null(data)) {
        data = self$make_standata()
      }
      
      self$stan_model$sample(
        data = data,
        chains = chains,
        parallel_chains = parallel_chains,
        iter_warmup = iter_warmup,
        iter_sampling = iter_sampling,
        refresh = refresh,
        show_exceptions = show_exceptions,
        ...
      )
    }
  ),
  

  private = list(
    # Number of inner knots for the spline
    # Set once at model initialization and must not be changed afterwards
    num_inner_knots = NULL,
    
    # Setup spline object and model formulas
    define_model = function(num_inner_knots, vars, visits) {
      # Create model formulas and spline object
      if (num_inner_knots == 0) {
        # Estimate an ordinary linear model in case of 0 knots
        spline_knots = NULL
        spline_obj = NULL
        
        form_str = sprintf("%s ~ 1 + %s", vars$outcome, vars$time)
        if (!is.null(vars$trt)) {
          form_str = sprintf("%s + %s:%s", form_str, vars$trt, vars$time)
        }
        form = as.formula(form_str)
        
        re_form = as.formula(sprintf("~ 1 + %s", vars$time))
      } else {
        # Estimate a spline model
        spline_knots = make_knot_locations(visits, num_inner_knots)
        inner_knots = spline_knots$inner_knots
        boundary_knots = spline_knots$boundary_knots
        spline_obj = nsk(
          visits,
          knots = spline_knots$inner_knots,
          Boundary.knots = spline_knots$boundary_knots
        )
        
        form_str = sprintf(
          "%s ~ 1 + nsk(%s, knots = inner_knots, Boundary.knots = boundary_knots)",
          vars$outcome, vars$time
        )
        if (!is.null(vars$trt)) {
          form_str = sprintf(
            "%s + %s:(nsk(%s, knots = inner_knots, Boundary.knots = boundary_knots))",
            form_str, vars$trt, vars$time
          )
        }
        form = as.formula(form_str)
        
        re_form = as.formula(sprintf(
          "~ 1 + nsk(%s, knots = inner_knots, Boundary.knots = boundary_knots)",
          vars$time
        ))
      }

      self$spline = spline_obj
      self$formula = form
      self$re_formula = re_form

      return(invisible(self))
    },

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

      # transformed parameters block
      trafoparams_u_init = sprintf("vector[M] u_%d;", 1:Q) |>
        paste0(collapse = "\n  ")

      trafoparams_u_get = sprintf("u_%d = u[, %d];", 1:Q, 1:Q) |>
        paste0(collapse = "\n  ")

      # model block (priors)
      model_prior_intercept = self$priors$b_intercept
      model_prior_b_ref = self$priors$b_ref
      model_prior_b_trt = self$priors$b_trt
      model_prior_sd_err = self$priors$sd_err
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


