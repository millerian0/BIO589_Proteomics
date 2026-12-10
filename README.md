## **PURPOSE:**
This code is intended to process the proteomics dataset (PRIDE accession PXD001409) which was used to build a paper by Koh et. al, 2013. The paper analyzes proteomic data in Brassica napus plants between control and drought conditions. It attempts (it looks a bit off) to reproduce the heatmap found on Figure 3B, as well as generate volcano plots for each time point. All 32 .RAW files were processed using Thermo Fisher's Proteome Discoverer software (v.3.4.0.249), the output of which is found under the 'data' directory.

## **SETUP:**
To run this code, you will need an updated version of RStudio (this code was built on v.4.4.1), as well as a few packages: tidyverse and pheatmap. Once run, the R scripts should automatically install and load these modules onto your computer.

## **INPUT:**
The input files, which are a collection of tab-delimited .txt files, were extracted from the Proteome Discoverer software after processing all raw data. Not all of these data are used in this analysis (in fact, only 'Proteins_Normalized.txt' is used), but future analyses (especially GO/KEGG) can make use of the extraneous data.

## **USAGE:**
Open a fresh workspace in RStudio, then navigate to the 'scripts' directory. You will find four scripts numbered from 01-04. Open these in RStudio, then run them sequentially. Importantly, you will first need to set your working directory to wherever you've installed the files - instructions are included in the first script. 01 installs and loads the required packages. 02 prepares the data to be processed and converted into figures. 03 generates the heatmap, and 04 generates the volcano plots.

## **OUTPUT:**
In the 'figures' directory, two .png files will be produced. 'Heatmap.png' is our heatmap, while 'Volcano_plots.png' includes volcano plots for each timepoint.
