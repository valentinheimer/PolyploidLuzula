# Example script: works unchanged on the Linux machine, the Mac and Leo5.
# `paths` comes from config/paths.R (loaded by .Rprofile in interactive sessions).
if (!exists("paths")) source("config/paths.R")   # for Rscript / SLURM runs

message("Running on: ", paths$machine)
message("Data dir:   ", paths$data)

# x <- read.csv(file.path(paths$data, "samples.csv"))
# ... analysis ...
# write.csv(res, file.path(paths$results, "summary.csv"), row.names = FALSE)

# Plots open in the httpgd viewer inside VS Code when run interactively:
plot(1:10, main = paste("Hello from", paths$machine))
