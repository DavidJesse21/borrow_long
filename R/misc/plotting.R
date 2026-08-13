#' Okabe & Ito color palette
#' 
#' @param which (`numeric()` or `character()`)\cr
#'   A vector of integer IDs or of names for subsetting the color palette.
#' @param unname (`logical(1)`)\cr
#'   Whether to unname the resulting vector.
#' 
#' @export
pal_oi = function(which = NULL, unname = TRUE) {
  li_pal_oi = c(
    orange = "#E69F00",
    light_blue = "#56B4E9",
    green = "#009E73",
    yellow = "#F0E442",
    blue = "#0072B2",
    red = "#D55E00",
    purple = "#CC79A7",
    grey = "#999999",
    black = "#000000",
    sky_blue = "#56B4E9",
    dark_yellow = "#F5C710"
  )
  
  out = if (is.null(which)) li_pal_oi else li_pal_oi[which]
  out = if (unname) unname(out) else out
  
  return(out)
}
