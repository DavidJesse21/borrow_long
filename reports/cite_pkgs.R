box::use(
  fs,
  knitr[write_bib]
)

pkgs = c(
  "base",
  "survival",
  "splines2",
  "cmdstanr",
  "renv",
  "batchtools",
  "mmrm"
)

file = fs$path("reports", "packages", ext = "bib")
write_bib(pkgs, file)
