#Assigns the relevant data
volcano_data <- bind_rows(
  lapply(days, function(day) {
    
    data.frame(
      Accession = proteins_clean$Accession,
      Description = proteins_clean$Description,
      Gene_Symbol = proteins_clean$Gene_Symbol,
      Unique_Peptides = proteins_clean$Unique_Peptides,
      Day = day,
      Fold_Change = fc_matrix[, day],
      Log2FC = log2fc_matrix[, day],
      Adj_P = p_matrix[, day],
      row.names = NULL
    )
    
  })
) %>%
  filter(
    is.finite(Log2FC),
    !is.na(Adj_P),
    Unique_Peptides >= min_peptides
  ) %>%
  mutate(
    Day = factor(
      Day,
      levels = days,
      labels = day_labels
    ),
    
    Regulation = case_when(
      Fold_Change > fc_upper & Adj_P < alpha ~ "Increased",
      Fold_Change < fc_lower & Adj_P < alpha ~ "Decreased",
      TRUE ~ "Not significant"
    )
  )

#Removes invalid/missing measurements
positive_p <- volcano_data$Adj_P[volcano_data$Adj_P > 0]

stopifnot(length(positive_p) > 0)

p_floor <- max(
  min(positive_p) / 10,
  .Machine$double.xmin
)

volcano_data <- volcano_data %>%
  mutate(
    Plot_P = if_else(Adj_P == 0, p_floor, Adj_P),
    NegLog10P = -log10(Plot_P)
  )

#Defines differential abundance
volcano_summary <- volcano_data %>%
  group_by(Day) %>%
  summarise(
    Increased = sum(Regulation == "Increased"),
    Decreased = sum(Regulation == "Decreased"),
    Not_Significant = sum(Regulation == "Not significant"),
    .groups = "drop"
  ) %>%
  mutate(
    Label = paste0(
      "Increased: ", Increased,
      "\nDecreased: ", Decreased
    )
  )

#Generates the volcano plot!
volcano_plot <- ggplot(
  volcano_data,
  aes(
    x = Log2FC,
    y = NegLog10P,
    color = Regulation
  )
) +
  
  #Plots nonsignificant proteins
  geom_point(
    data = filter(
      volcano_data,
      Regulation == "Not significant"
    ),
    size = 1.3,
    alpha = 0.5
  ) +
  
  #Plots significant proteins
  geom_point(
    data = filter(
      volcano_data,
      Regulation != "Not significant"
    ),
    size = 1.8,
    alpha = 0.85
  ) +
  
  #Adds fold-change and defines the statistical threshold
  geom_vline(
    xintercept = log2(c(fc_lower, fc_upper)),
    linetype = "dashed"
  ) +
  
  geom_hline(
    yintercept = -log10(alpha),
    linetype = "dashed"
  ) +
  
  #Annotating the figures
  geom_text(
    data = volcano_summary,
    aes(
      x = -Inf,
      y = Inf,
      label = Label
    ),
    inherit.aes = FALSE,
    hjust = -0.1,
    vjust = 1.3,
    size = 3.2,
    color = "black"
  ) +
  scale_color_manual(
    values = c(
      "Decreased" = "#4575B4",
      "Not significant" = "grey70",
      "Increased" = "#D73027"
    )
  ) +
  
  facet_wrap(~ Day, ncol = 2) +
  
  labs(
    title = "Differential Protein Abundance Under Drought",
    x = expression(log[2]~"(Drought / Control)"),
    y = expression(-log[10]~"(Adjusted p-value)"),
    color = NULL
  ) +
  
  theme_bw(base_size = 12) +
  
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    strip.text = element_text(face = "bold")
  )

print(volcano_plot)

#Saves the volcano plots to the 'figures' directory
ggsave(
  "figures/Volcano_Plots.png",
  volcano_plot,
  width = 9,
  height = 7,
  dpi = 600,
  bg = "white"
)