## **PURPOSE:**

This code is intended to reprocess the proteomics dataset ([PRIDE accession PXD001409](https://www.ebi.ac.uk/pride/archive/projects/PXD001409)) used to construct the paper written by [Koh et. al, 2013](https://doi.org/10.1021/pr501323d). In this paper, the authors analyze proteomic changes in *Brassica napus* (a.k.a canola) between plants experiencing drought and no drought stress across four timepoints: day 3, day 7, day 10, and day 14.

The first version of this code attempted to reproduce this paper's results using the raw data published on PRIDE (PRoteomics IDEntifications). All 32 raw mass spec data files were fed into Thermo Fisher's Proteome Discoverer software (v.3.4.0.249). Many, many different parameters were altered across multiple analyses of the raw data, but I always came up short of the paper's reported protein findings of 1976. I averaged only around \~400 proteins discovered, and I was not able to discover why. (If you'd like to see some of my previous descent into madness, you can view all of the different analyses I attempted in the `/data/old` directory.)

Therefore, although it's a bit less interesting than before, this new version of the code scraps the Proteome Discoverer analysis altogether, and instead uses the paper's official protein abundance findings instead, found in the supplemental figures. It reproduces figures 3A and 3B (a Venn diagram and heatmap, respectively) from the paper, while also providing some novel GO analysis.

## **SETUP:**

R (v.4.4.1) was used to write and run all uploaded code. The packages *readx1, ggplot2, tidyx1, tidyr, pheatmap, VennDiagram,* and *clusterProfiler* are all required to run each script; `scripts/01_setup.R` will automatically install and load any missing packages for you!

## **INPUT:**

Only one input file is required to run this analysis: `data/Supplemental_Table_4.xlsx`. This is the supplemental data I discussed earlier. It contains the full list of all 1976 identified proteins, including each proteins' sequence ID, various GO information, and significant fold changes between drought and control treatments.

## **USAGE:**

To run this analysis, open a fresh workspace in RStudio, then navigate to the `scripts` directory. Here, you will find four scripts:
- `01_setup.R`: establishes the working directory, defines the input file, and installs/loads the required R packages.
- `02_heatmap.R`: finds fold-change data for all differentially abundant proteins, then generates an illustrative heatmap.
- `03_venn_diagram.R`: generates a Venn diagram which provides an alternative way to visualize the previous data across each timepoint.
- `04_GO_analysis.R`: extracts GO information from the input file, then performs an over-representation analysis. FDR-significant terms are visualized via a dot plot.

Open each script, then run them sequentially in numerical order. Importantly, for `01_setup.R`, you will first need to set your working directory; instructions are provided.

## **OUTPUT:**

Output files are generated for two directories.
- In the `figures` directory, three *.png* files are produced - `Heatmap.png`, `Venn_Diagram.png`, and `GO.png`. Below, you can find images of each.
- In the `results` directory, two *.csv* files are written - `GO_significant.csv` is a list of all discovered FDR-significant data, while `Venn_diagram.csv` describes which proteins overlap with each timepoint.


![Figures](figures/Figures.jpg)
**A)** Heatmap - displays differentially expressed proteins between drought and control treatments. Changes are visualized through color. Red indicates protein upregulation, while green indicates protein downregulation. This heatmap looks a bit different from the one published in the paper. I suspect it's due to differences in how our dendrograms are organized (but to be honest, I'm not sure how to fix that). **B)** Venn diagram - displays the same data as the heatmap, showing the number of differentially expressed proteins between stressed and control plants, but groups them into how much each timepoint overlaps with one another. **C)** Dot plot - displays the GO over-representation analysis from Table 4. The size of each dot correlates with how enriched each biological process is in that timepoint, while the color indicates its statistical relevance. This data shows that the plants experiencing drought show an upregulation of all kinds of various stress-related pathways.
