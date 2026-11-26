box::use(glue[glue])


#' Render a Stan template file and write the result to disk
#'
#' @description
#' Reads a Stan template file containing `${variable_name}` placeholders,
#' substitutes them with the values supplied in `subs`, and writes the
#' rendered Stan code to `stan_file`.
#'
#' @param stan_tmpl_file (`character(1)`)\cr
#'   Path to the Stan template file (uses `${...}` as placeholder delimiters).
#' @param stan_file (`character(1)`)\cr
#'   Path where the rendered Stan file will be written.
#' @param subs (`list()`)\cr
#'   Named list mapping placeholder names to their replacement strings.
#'
#' @returns (`character(1)`)\cr
#'   The rendered Stan code as a single string.
#'
#' @export
write_stan_file = function(stan_tmpl_file, stan_file, subs) {
  tmpl = paste0(readLines(stan_tmpl_file), collapse = "\n")
  stan_code = glue(tmpl, .open = "${", .close = "}", .envir = list2env(subs))
  write(stan_code, file = stan_file)
  return(stan_code)
}
