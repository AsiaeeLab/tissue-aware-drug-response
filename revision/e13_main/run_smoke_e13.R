#!/usr/bin/env Rscript
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1L])
code_dir <- dirname(normalizePath(script))
source(file.path(code_dir, "init.R"))
run_experiment("smoke", commandArgs(TRUE))
