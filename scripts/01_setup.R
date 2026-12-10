#You will first need to set your working directory
#I have my folder saved under /Documents, but you can adjust this command!
setwd("C:/Users/[Your username]/Documents/BIO589_Proteomics")


#Installs and loads the required packages
install.packages(c("tidyverse", "pheatmap"))
library(tidyverse)
library(pheatmap)

#Defines variables to be used for later in the analysis
days <- c("D3", "D7", "D10", "D14")
day_labels <- c("Day 3", "Day 7", "Day 10", "Day 14")

#Defines analysis thresholds
fc_upper <- 1.5
fc_lower <- 0.5
alpha <- 0.05
min_peptides <- 1
heatmap_limit <- 2

#Creates the 'figures' directory
dir.create("figures", showWarnings = FALSE)