#Selects only the differentially abundant proteins
keep <- responsive &
  peptide_pass &
  complete.cases(log2fc_matrix)

heatmap_matrix <- log2fc_matrix[
  keep,
  ,
  drop = FALSE
]

colnames(heatmap_matrix) <- day_labels

#Creates the heatmap!
heatmap_plot <- pheatmap(
  heatmap_matrix,
  
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  
  clustering_distance_rows = "correlation",
  clustering_method = "average",
  
  scale = "none",
  
  color = colorRampPalette(
    c("#00FF00", "#000000", "#FF0000")
  )(101),
  
  breaks = seq(
    -heatmap_limit,
    heatmap_limit,
    length.out = 102
  ),
  
  legend_breaks = seq(
    -heatmap_limit,
    heatmap_limit,
    by = 1
  ),
  
  show_rownames = FALSE,
  border_color = NA,
  fontsize = 12,
  angle_col = "0",
  treeheight_row = 80,
  
  main = paste0(
    "Drought-Responsive Proteins (n = ",
    nrow(heatmap_matrix),
    ")"
  )
)

#Saves the heatmap to your 'figures' directory
ggsave(
  "figures/Heatmap.png",
  heatmap_plot$gtable,
  width = 5,
  height = 7,
  dpi = 600,
  bg = "white"
)
