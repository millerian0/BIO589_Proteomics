#This script requires that you run 01_setup.R & 02_heatmap.R first!

#Similar to the heatmap code, this finds the Excel rows that contain entries with fold-changes
get_DE <- function(column) {
  significant_rows <- cells$row[
    cells$col == column &
      cells$fill %in% c("FFFF0000", "FF00B050")
  ]
  
  #Matches the highlighted rows to the selected protein IDs
  unique(de_proteins[[2]][excel_rows %in% significant_rows])
}

#Reuses fc_columns from the previous script, and assigns each to a timepoint
protein_sets <- list(
  D3  = get_DE(fc_columns[1]),
  D7  = get_DE(fc_columns[2]),
  D10 = get_DE(fc_columns[3]),
  D14 = get_DE(fc_columns[4])
)

#Generates the Venn diagram!
venn_plot <- venn.diagram(
  x = protein_sets[c("D3", "D14", "D7", "D10")],
  filename = NULL,
  disable.logging = TRUE,
  fill = c("slateblue", "lightpink", "yellow", "green3"),
  alpha = 0.4,
  col = "black",
  lwd = 1,
  cex = 1.2,
  cat.cex = 1.2,
  cat.fontface = "bold",
  margin = 0.08
)

#Saves it to the 'figures' directory
#grid::gTree is required to convert the graphical elements to a single .png file
ggsave(
  "figures/Venn_Diagram.png",
  plot = grid::gTree(children = venn_plot),
  width = 7,
  height = 7,
  dpi = 600,
  bg = "white"
)

grid.newpage()
grid.draw(venn_plot)

#The remaining script creates a .csv file detailing which proteins overlap between each
#of the four timepoints

#Removes any duplicate protein IDs
all_DE_proteins <- unique(unlist(protein_sets, use.names = FALSE))

#Creates a new table detailing overlaps between protein IDs, descriptions, and timepoints
venn_membership <- data.frame(
  ProteinID = all_DE_proteins,
  Description = de_proteins[[5]][
    match(all_DE_proteins, de_proteins[[2]])
  ],
  Timepoints = apply(
    sapply(protein_sets, function(x) all_DE_proteins %in% x),
    1,
    function(present) paste(names(protein_sets)[present], collapse = " + ")
  )
)

write.csv(
  venn_membership,
  file.path("results/Venn_diagram.csv"),
  row.names = FALSE
)