library(shiny)
library(shinydashboard)
library(shinycssloaders)

library(data.table)
library(stringr)
library(Biostrings)

library(httr)
library(jsonlite)
library(DT)
library(ggplot2)
library(plotly)
library(umap)
library(dbscan)

library(reticulate)

if (!dir.exists(miniconda_path())) {
  message("Miniconda not found. Installing...")
  install_miniconda()
}

use_miniconda("r-reticulate", required = TRUE)

if (!py_module_available("MixMHCpred")) {
  message("MixMHCpred not installed. Installing from GitHub...")
  
  conda_install(
    envname = "r-reticulate",
    packages = "git+https://github.com/dnieuw/MixMHCpred.git",
    pip = TRUE
  )
}

MixMHCpred <- import("MixMHCpred")

#Source data
source("R/country_to_continent.R")
source("R/HLA_data.R")


#Source modules
source("R/modules/welcome_module.R")
source("R/modules/assay_data_module.R")
source("R/modules/mutation_data_module.R")
source("R/modules/predictions_data_module.R")
source("R/modules/freq_data_module.R")

source("R/modules/downloader_module.R")

options(shiny.maxRequestSize = 20 * 1024^2)
options(shiny.reactlog = TRUE)

