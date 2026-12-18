#This script is meant to provide setup required for the subsequent R scripts to function.

#You will first need to set your working directory.
#I have my folder saved under /Documents, but feel free to adjust this!
#You will also need to replace [YOUR USERNAME]
setwd("C:/Users/[YOUR USERNAME]/Documents/BIO589_Proteomics")

#Defines the main table we'll be continuously pulling data from
table_4 <- "data/Supplemental_Table_4.xlsx"

#Installs and loads the required packages (only if missing!)
packages <- c("readxl", "ggplot2", "tidyxl", "tidyr", "pheatmap", "VennDiagram", "BiocManager")

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

bioc_packages <- c("clusterProfiler")

for (bioc_pkg in bioc_packages) {
  if (!requireNamespace(bioc_pkg, quietly = TRUE)) install.packages(bioc_pkg)
}

library(readxl)
library(tidyxl)
library(dplyr)
library(tidyr)
library(pheatmap)
library(VennDiagram)
library(ggplot2)
library(clusterProfiler)
library(grid)