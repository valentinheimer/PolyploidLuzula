# -----------------------------------------------------------------------------
# One-time per machine (Linux box, Mac, Leo5): R packages VS Code needs.
#   Rscript setup/install_r_tooling.R
# radian itself is a Python program — install it separately (see README).
# -----------------------------------------------------------------------------

repos <- "https://cloud.r-project.org"

pkgs <- c(
  "languageserver",  # autocompletion, hover help, go-to-definition in VS Code
  "httpgd",          # interactive plot viewer in VS Code (back on CRAN since 2026)
  "jsonlite",        # used by vscode-R's session watcher
  "rlang",
  "lintr",           # optional: style/bug warnings
  "styler"           # optional: auto-formatting
)

missing <- setdiff(pkgs, rownames(installed.packages()))
if (length(missing)) install.packages(missing, repos = repos)

# Fallback if httpgd ever fails to install from CRAN again:
if (!requireNamespace("httpgd", quietly = TRUE)) {
  install.packages("httpgd",
    repos = c("https://nx10.r-universe.dev", repos))
}

# For opening your old JupyterLab R notebooks in VS Code (optional):
# install.packages("IRkernel", repos = repos); IRkernel::installspec()

cat("\nInstalled:\n")
print(sapply(pkgs, requireNamespace, quietly = TRUE))
