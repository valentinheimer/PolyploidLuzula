# -----------------------------------------------------------------------------
# config/paths.R  —  machine-aware paths for R (mirrors config/paths.sh)
#
# Sourced automatically by the project .Rprofile, so in any R session started
# in this repo you can use:  paths$data, paths$results, paths$machine
#   read.csv(file.path(paths$data, "samples.csv"))
# -----------------------------------------------------------------------------

local({
  project_name <- "PolyploidLuzula"   # keep identical to PROJECT_NAME in paths.sh

  machine <- Sys.getenv("PROJECT_MACHINE", unset = "")
  if (!nzchar(machine)) {
    machine <- if (Sys.info()[["sysname"]] == "Darwin") {
      "mac"
    } else if (dir.exists("/mnt/zidshare")) {
      "linux"
    } else {
      "leo5"
    }
  }

  data_root <- switch(machine,
    linux = "/mnt/zidshare/FG_Biodiversität/Valentin/Projects",
    mac   = "/Volumes/AG_Botanik/FG_Biodiversität/Valentin/Projects",
    leo5  = file.path(Sys.getenv("SCRATCH"), "Projects"),
    stop("paths.R: unknown machine '", machine, "'")
  )

  if (!dir.exists(data_root)) {
    warning("paths.R: data root not found: ", data_root, " (drive not mounted?)")
  }

  paths <<- list(
    machine   = machine,
    data_root = data_root,
    data      = file.path(data_root, project_name, "data"),
    results   = file.path(data_root, project_name, "results"),
    repo      = normalizePath(".")
  )
})
