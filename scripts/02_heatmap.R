#Make sure you run 01_setup.R before attempting to run this script!

protein_data <- read_excel(table_4, range = "A2:R1978")

#Selects only the proteins that have cluster assignments (are differentially abundant) from column 18
selected <- which(!is.na(protein_data[[18]]))
de_proteins <- protein_data[selected, ]

#Grabs drought/control fold change data from columns 10, 12, 14 and 16
fc_columns <- c(10, 12, 14, 16)
heatmap_matrix <- as.matrix(de_proteins[, fc_columns])

#Assigns row names (B. napus sequence IDs) and column names (timepoints)
rownames(heatmap_matrix) <- de_proteins[[2]]
colnames(heatmap_matrix) <- c("D3", "D7", "D10", "D14")

#Converts fold changes to log2 fold changes
heatmap_matrix <- log2(heatmap_matrix)

#Identifies significant changes from the Execel file
#Masks nonsignificant changes (assigns them a black color)
#Significant changes are colored on a gradient from red (negative) to green (positive)
#Colors are assigned from the background color of the Excel cells
cells <- xlsx_cells(table_4)
formats <- xlsx_formats(table_4)
fill_colors <- formats$local$fill$patternFill$fgColor$rgb
cells$fill <- fill_colors[cells$local_format_id]
excel_rows <- selected + 2
for (i in seq_along(fc_columns)) {
  significant_rows <- cells$row[
    cells$col == fc_columns[i] &
      cells$fill %in% c("FFFF0000", "FF00B050")
  ]
  heatmap_matrix[!excel_rows %in% significant_rows, i] <- 0
}

heatmap_colors <- colorRampPalette(c("green", "black", "red"))(101)

#Following the paper's methods, the proteins were clustered according to
#Pearson correlation, and the color scale was set from -3 to +3
heatmap_plot <- pheatmap(
  heatmap_matrix,
  color = heatmap_colors,
  breaks = seq(-3, 3, length.out = 102),
  scale = "none",
  clustering_distance_rows = "correlation",
  cluster_cols = FALSE,
  clustering_method = "average",
  show_rownames = FALSE,
  angle_col = "0",
  border_color = NA,
  width = 4,
  height = 13
)

#Saves the heatmap to the 'figures' directory!
ggsave(
  "figures/Heatmap.png",
  heatmap_plot$gtable,
  width = 5,
  height = 13,
  dpi = 600,
  bg = "white"
)

grid.newpage()
grid.draw(heatmap_plot)