# R Project

## Purpose and Overview

This is a research-based R project to implement and test new statistical methods in R.
Commonly, this includes the following steps/sub-tasks:
- Implementing one or more statistical methods in R as functions/modules
- Running simulation studies or similar experiments
- Illustrating the method(s) with practical examples

## Project Management

- git for version control
- R programming language (version 4.5.1)
- R package `renv` for R package management
- R package `box` for writing custom R functions/modules and for importing functions from other packages

## Project Structure

- `R/`: "Production-ready" R code in form of `box` modules
- `renv/`: `renv` related files; no need to touch or modify anything inside this
- `reports/`: R (or other) scripts that produce outputs (e.g. plots or tables)
- `simulations/`: Code for running simulation studies (usually using a high-performance-computing cluster)
- `playground/`: A place for testing new/immature ideas

## Coding Style

- Largely follow common R style guides like the tidyverse one
- Use `=` for assignments instead of `<-`
- When using the pipe, use the base R one (`|>`)
- Use hanging-indent when writing functions, i.e.
```r
# Good
long_function_name = function(a = "a long argument",
                              b = "another argument",
                              c = "another long argument") {
  # As usual code is indented by two spaces.
}
```
- When in conflict, have a preference for concise over expressive and verbose function names

## Core Stack & Key Libraries.

- **Basics**: Base R functions for simple tasks and whenever sufficient
  - Exception: Use `data.table` alternatives when available, e.g. `fifelse()` instead of `ifelse()`
- **Data wrangling**: `data.table`
- **Visualisation**: `ggplot2` and/or extension packages thereof
- **Modular code**: `box` for writing mature R functions as modules
- **Function documentation**: `roxygen2`
- **File management**: `fs`
- **High-performance computing**: `batchtools`

## House Rules

### R

- Never use `library()` to load R packages
  - Exception: file `deps.R` (used for tracking addtional package dependencies)
- Do not call functions via `pkg::fun()`
  - Exception: packages for development, e.g. `renv` or `box`
- Load functions/packages via `box::use()`
  - Prefer loading explicit functions, e.g. `box::use(MASS[glm.nb])`
  - Import all functions only for major packages, e.g. `box::use(data.table[...])` or `box::use(ggplot2[...])`
  - Importing a package (potentially creating an alias) is also fine, e.g. `box::use(fs)` or `box::use(bt = batchtools)`
  - Use separate `box::use()` blocks for importing custom functions/modules and functions from R packages
- Cleaning the environment
  - `rm(list = ls())` to delete all objects in the environment
  - `box::purge_cache()` to empty the box cache and reload modules afterwards

### Git

You are strictly prohibited from modifying the Git repository state.

- **ALLOWED Commands (Read-Only):** 
  - `git status`
  - `git log`
  - `git diff`
  - `git show`
  - `git branch --list`
  - (Any command that strictly retrieves information without modifying files or git refs)

- **FORBIDDEN Commands (Mutating):**
  - NEVER execute `git add`, `git commit`, `git push`, or `git pull`.
  - NEVER use `git checkout`, `git switch`, `git merge`, `git rebase`, or `git reset`.
  - NEVER run any command that modifies the index, local commits, or remote repositories.

If changes need to be staged, committed, or pushed, instruct the user to run those git commands manually.
