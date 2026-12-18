#Be sure to run scripts 01, 02, and 03 before attempting to run this!

#Extract protein IDs and GO annotations from columns 2, 6, 7 and 8.
GO_data <- data.frame(
  ProteinID = protein_data[[2]],
  BP = protein_data[[6]],
  CC = protein_data[[7]],
  MF = protein_data[[8]]
)

#Reshapes some data to make it usable
#If there are any annotations delimited by semicolons, they get separated into two terms
#Any missing annotations, extra spaces, or duplicates are removed
GO_annotations <- GO_data %>%
  pivot_longer(
    cols = c(BP, CC, MF),
    names_to = "Ontology",
    values_to = "Term"
  ) %>%
  separate_rows(Term, sep = ";") %>%
  mutate(Term = trimws(Term)) %>%
  filter(!is.na(Term), Term != "") %>%
  distinct()

# 3. PERFORM GO ENRICHMENT ------------------------------------

# Run separate enrichment tests for each background, timepoint and ontology.
# Use the original protein IDs and the GO descriptions from Supplemental Table 4.

#Runs enrichment tests for the biological process, cellular component, and molecular function across each timepoint
all_proteins <- protein_data[[2]]
GO_results <- list()
for (day in names(protein_sets)) {
  for (ontology in c("BP", "CC", "MF")) {
    
    #Required for clusterProfiler's enricher() function to work
    term2gene <- GO_annotations %>%
      filter(Ontology == ontology) %>%
      dplyr::select(Term, ProteinID)
    
    #Runs enrichment of each timepoint
    enrichment <- clusterProfiler::enricher(
      gene = protein_sets[[day]],
      universe = all_proteins,
      TERM2GENE = term2gene,
      pAdjustMethod = "BH",
      pvalueCutoff = 1,
      qvalueCutoff = 1,
      minGSSize = 5,
      maxGSSize = 500
    )
    
    #Converts the output to a table
    enrichment_table <- as.data.frame(enrichment)
    
    if (nrow(enrichment_table) > 0) {
      GO_results[[paste(day, ontology, sep = "_")]] <-
        enrichment_table %>%
        mutate(
          Background = "All_detected",
          Timepoint = day,
          Ontology = ontology
        )
    }
  }
}

#Retains only FDR-significant GO terms
GO_all <- bind_rows(GO_results) %>%
  dplyr::select(Background, Timepoint, Ontology, everything())

GO_significant <- GO_all %>%
  filter(p.adjust <= 0.05)

#Saves all FDR-significant GO terms as a .csv file
write.csv(
  GO_significant,
  file.path("results/GO_significant.csv"),
  row.names = FALSE
)

#To generate the GO dot plot, I'm selecting only the five most significant BP terms per timepoint
BP_results <- GO_significant %>%
  filter(Ontology == "BP")

top_terms <- BP_results %>%
  group_by(Timepoint) %>%
  slice_min(p.adjust, n = 5, with_ties = FALSE) %>%
  ungroup() %>%
  pull(Description) %>%
  unique()

plot_data <- BP_results %>%
  filter(Description %in% top_terms) %>%
  mutate(
    Timepoint = factor(Timepoint, levels = names(protein_sets)),
    Significance = -log10(pmax(p.adjust, .Machine$double.xmin))
  )

#Saves the plot if significant values are found
if (nrow(plot_data) > 0) {
  
  GO_plot <- ggplot(
    plot_data,
    aes(x = Timepoint, y = Description)
  ) +
    geom_point(aes(size = Count, color = Significance)) +
    scale_x_discrete(drop = FALSE) +
    scale_color_gradient(low = "steelblue", high = "firebrick") +
    labs(
      title = "GO biological processes: All identified proteins",
      x = "Timepoint",
      y = NULL,
      size = "Protein count",
      color = "-log10(FDR)"
    ) +
    theme_bw()
  
  ggsave(
    "figures/GO.png",
    plot = GO_plot,
    width = 9,
    height = 7,
    dpi = 600,
    bg = "white"
  )
}

grid.newpage()
grid.draw(GO_plot)