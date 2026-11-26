box::use(
  splines2[nsk],
  R6[R6Class],
  chk = checkmate,
  fs,
  stats[model.matrix, as.formula, na.omit],
  data.table[uniqueN],
  cmdstanr[cmdstan_model]
)

box::use(
  ./helpers[make_knot_locations],
  ./templating[write_stan_file]
)


#' CldaSplineModel
#'
#' @description
#' A constrained longitudinal data analysis (cLDA) model based on natural cubic
#' splines for modelling trajectories over time to compare two or more treatment
#' groups. A linear model can be estimated by setting `num_inner_knots = 0`.
#'
#' @details
#'
#' ## Prior specification
#'
#' Priors must be specified for six (6) parameter classes:
#' - `b_intercept`: The common intercept/mean value at baseline
#' - `b_ref`: Regression coefficients for the reference/control group
#' - `b_trt`: Regression coefficients for the treatment effects
#' - `sd_err`: The residual standard deviation
#' - `sd_u`: Standard deviations of the subject-specific effects
#' - `L_u`: Cholesky factor of the correlation matrix of the subject-specific effects
#'
#' ## Scheduled visits
#'
#' A vector of scheduled visits must be provided at initialization to define the
#' spline basis. Only the first (typically 0) and last visits are strictly
#' required. Statistical inference is not restricted to those time points.
#'
#' @export
CldaSplineModel = R6Class(
  "CldaSplineModel",
  
  public = list(
    #' @field data (`data.frame`)\cr
    #'   Trial data passed to the model.
    data = NULL,
    
    #' @field vars (`list(4)`)\cr
    #'   Named list with elements `outcome`, `time`, `trt`, and `id` identifying
    #'   the corresponding column names in `data`.
    vars = NULL,
    
    #' @field visits (`numeric()`)\cr
    #'   Unique, sorted vector of scheduled visits used to define the spline basis.
    visits = NULL,
    
    #' @field priors (`list(6)`)\cr
    #'   Named list of prior specification strings for the Stan model.
    #'   Elements: `b_intercept`, `b_ref`, `b_trt`, `sd_err`, `sd_u`, `L_u`.
    priors = NULL,
    
    #' @field formula (`formula`)\cr
    #'   Population-level model formula (set by `set_data()`).
    formula = NULL,
    
    #' @field re_formula (`formula`)\cr
    #'   Subject-level (random-effects) model formula (set by `set_data()`).
    re_formula = NULL,
    
    #' @field spline (`matrix` or `NULL`)\cr
    #'   Spline basis matrix evaluated at `visits`. `NULL` when `num_inner_knots = 0`.
    spline = NULL,
    
    #' @field stan_dir (`character(1)`)\cr
    #'   Directory where the generated Stan file and compiled executable are stored.
    stan_dir = NULL,
    
    #' @field stan_tmpl_file (`character(1)`)\cr
    #'   Path to the Stan template file.
    stan_tmpl_file = NULL,
    
    #' @field stan_file (`character(1)`)\cr
    #'   Path to the generated (prior-filled) Stan file.
    stan_file = NULL,
    
    #' @field stan_model (`CmdStanModel`)\cr
    #'   The \pkg{cmdstanr} model object. `NULL` until `update_stan_model()` has been called.
    stan_model = NULL,
    
    #' @description
    #' Create a new `CldaSplineModel` object.
    #'
    #' @param data (`data.frame`)\cr
    #'   Trial data. Must contain columns named in `vars`.
    #' @param vars (`list(4)`)\cr
    #'   Named list with elements `outcome` (`character(1)`), `time` (`character(1)`),
    #'   `trt` (`character(1)` or `NULL`), and `id` (`character(1)`).
    #' @param visits (`numeric()`)\cr
    #'   Unique and sorted vector of scheduled visits.
    #' @param priors (`list(6)`)\cr
    #'   Named list of Stan prior strings (see `$set_priors()`).
    #' @param num_inner_knots (`integer(1)`)\cr
    #'   Number of inner knots for the spline. Use `0` for a linear model.
    #' @param stan_tmpl_file (`character(1)`)\cr
    #'   Path to the Stan template file. Defaults to `stan/clda_tmpl.stan`.
    #' @param stan_dir (`character(1)` or `NULL`)\cr
    #'   Directory for generated/compiled Stan files. A temporary directory is
    #'   used when `NULL`.
    #' @param compile (`logical(1)`)\cr
    #'   Whether to compile the Stan model immediately after writing it.
    #' @param ... Additional arguments forwarded to `cmdstan_model()`.
    #' @returns A new `CldaSplineModel` object (invisibly).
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
      self$set_priors(priors, compile = compile, ...)
      
      return(invisible(self))
    },
    
    #' @description
    #' Set or update the data and variable mapping.
    #'
    #' @param data (`data.frame`)\cr
    #'   New data frame. Must contain all columns named in `vars`.
    #' @param vars (`list(4)` or `NULL`)\cr
    #'   Variable mapping (see `$initialize()`). If `NULL`, the existing
    #'   mapping in `self$vars` is reused.
    #' @returns The object itself (invisibly).
    set_data = function(data, vars = NULL) {
      if (is.null(vars)) vars = self$vars
      
      chk$assert_list(vars, types = c("character", "null"), len = 4)
      chk$assert_set_equal(names(vars), c("outcome", "time", "trt", "id"))
      chk$assert_data_frame(data, min.cols = 3)
      chk$assert_subset(unlist(vars, use.names = FALSE), colnames(data))
      
      chk$assert_numeric(data[[vars$outcome]])
      chk$assert_numeric(data[[vars$time]])
      if (!is.null(vars$trt)) chk$assert_factor(data[[vars$trt]])
      
      self$data = data
      self$vars = vars
      
      private$define_model(private$num_inner_knots, self$vars, self$visits)
      
      return(invisible(self))
    },
    
    #' @description
    #' Set or update the prior specifications and optionally rewrite/recompile
    #' the Stan model.
    #'
    #' @param priors (`list(6)`)\cr
    #'   Named list of Stan prior strings. Required elements: `b_intercept`
    #'   (`character(1)`), `b_ref` (`character(1)`), `b_trt` (`character(1)`),
    #'   `sd_err` (`character(1)`), `sd_u` (`character(1)`), `L_u` (`character(1)`).
    #'   Each value is a Stan distribution expression (RHS of the tilde), e.g.
    #'   `"normal(0, 1)"`.
    #' @param update (`logical(1)`)\cr
    #'   If `TRUE` (default), regenerate the Stan file and call
    #'   `$update_stan_model()`.
    #' @param compile (`logical(1)`)\cr
    #'   Whether to compile the Stan model after updating it.
    #' @param ... Additional arguments forwarded to `cmdstan_model()`.
    #' @returns The object itself (invisibly).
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
    #' Compile the Stan model executable.
    #' @param ... Additional arguments forwarded to `$compile()`.
    #' @returns The object itself (invisibly).
    compile_stan_model = function(...) {
      self$stan_model$compile(dir = self$stan_dir, ...)
      return(invisible(self))
    },
    
    #' @description
    #' (Re-)load the Stan model from `self$stan_file` via \pkg{cmdstanr}.
    #' @param compile (`logical(1)`)\cr
    #'   Whether to compile the model.
    #' @param ... Additional arguments forwarded to `cmdstan_model()`.
    #' @returns The object itself (invisibly).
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
        NC = ncol(Z) * (ncol(Z) - 1) / 2
      )
      
      return(standata)
    },
    
    #' @description
    #' Draw posterior samples via Hamiltonian Monte Carlo.
    #' @param data (`list()` or `NULL`)\cr
    #'   Stan data list. If `NULL`, `$make_standata()` is called automatically.
    #' @param chains (`integer(1)`)\cr
    #'   Number of Markov chains.
    #' @param parallel_chains (`integer(1)`)\cr
    #'   Number of chains to run in parallel.
    #' @param iter_warmup (`integer(1)`)\cr
    #'   Number of warmup iterations per chain.
    #' @param iter_sampling (`integer(1)`)\cr
    #'   Number of sampling iterations per chain.
    #' @param refresh (`integer(1)`)\cr
    #'   Interval (in iterations) at which progress is printed.
    #' @param show_exceptions (`logical(1)`)\cr
    #'   Whether to print Stan exception messages.
    #' @param ... Additional arguments forwarded to `$sample()`.
    #' @returns A `CmdStanMCMC` object.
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
    # Number of inner knots — set once at initialization
    num_inner_knots = NULL,
    
    define_model = function(num_inner_knots, vars, visits) {
      if (num_inner_knots == 0) {
        spline_obj = NULL
        
        form_str = sprintf("%s ~ 1 + %s", vars$outcome, vars$time)
        if (!is.null(vars$trt)) {
          form_str = sprintf("%s + %s:%s", form_str, vars$trt, vars$time)
        }
        form = as.formula(form_str)
        
        re_form = as.formula(sprintf("~ 1 + %s", vars$time))
      } else {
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
    
    write_stan_file = function() {
      subs = list(
        prior_b_intercept = self$priors$b_intercept,
        prior_b_ref       = self$priors$b_ref,
        prior_b_trt       = self$priors$b_trt,
        prior_sd_err      = self$priors$sd_err,
        prior_sd_u        = self$priors$sd_u,
        prior_L_u         = self$priors$L_u
      )
      write_stan_file(self$stan_tmpl_file, self$stan_file, subs)
      return(self$stan_file)
    }
  )
)
