source("renv/activate.R")

# Very simplified version to differentiate between OS for repository setting
get_cran_repo = function() {
  if (Sys.info()[["sysname"]] != "Linux") {
    return("https://packagemanager.posit.co/cran/latest")
  }
  
  lines = readLines("/etc/os-release", warn = FALSE)
  id_line = lines[startsWith(lines, "ID=")]
  id = sub('^ID="?([^"]+)"?', '\\1', id_line)
  
  # For Ubuntu systems
  if (id == "ubuntu") {
    codename_line = lines[startsWith(lines, "UBUNTU_CODENAME")]
    codename = sub("^UBUNTU_CODENAME=", "", codename_line)
    repo = sprintf(
      "https://packagemanager.posit.co/cran/__linux__/%s/latest",
      codename
    )
    return(repo)
  } else {
    # Otherwise, just fall back to source code
    return("https://packagemanager.posit.co/cran/latest")
  }
}

# Options
options(
  repos = c(
    CRAN = get_cran_repo(),
    stan = "https://stan-dev.r-universe.dev"
  ),
  renv.lockfile.version = 1
)
