#Imports 'Proteins_Normalized.txt', a results file from the Proteome Discoverer analysis
proteins <- read.delim(
  "data/Proteins_Normalized.txt",
  check.names = FALSE,
  na.strings = c("", "NA", "NaN", "N/A")
)

#Standardizes all column names
colnames(proteins) <- str_squish(
  str_replace_all(colnames(proteins), "\u00A0", " ")
)

#Defines abundance ratio and p-value columns
ratio_cols <- paste0(
  "Abundance Ratio Drought ", days, " Control ", days
)

p_cols <- paste0(
  "Abundance Ratio Adj P-Value Drought ", days, " Control ", days
)

#Filters only high-confidence proteins (called 'master proteins')
proteins_clean <- proteins %>%
  filter(
    Master == "IsMasterProtein",
    `Protein FDR Confidence Combined` == "High",
    `Protein Group FDR Confidence Combined` == "High",
    `Number of Unique Peptides` >= 1
  ) %>%
  transmute(
    Accession = Accession,
    Description = Description,
    Gene_Symbol = `Gene Symbol`,
    Unique_Peptides = `Number of Unique Peptides`,
    
    FC_D3 = .data[[ratio_cols[1]]],
    FC_D7 = .data[[ratio_cols[2]]],
    FC_D10 = .data[[ratio_cols[3]]],
    FC_D14 = .data[[ratio_cols[4]]],
    
    P_D3 = .data[[p_cols[1]]],
    P_D7 = .data[[p_cols[2]]],
    P_D10 = .data[[p_cols[3]]],
    P_D14 = .data[[p_cols[4]]]
  ) %>%
  mutate(
    across(
      c(starts_with("FC_"), starts_with("P_")),
      as.numeric
    )
  )

#Creates a new matrix based on fold-change
#Tells us which proteins are being up/down-regulated from D3 --> D14
fc_matrix <- as.matrix(
  proteins_clean[, paste0("FC_", days)]
)

p_matrix <- as.matrix(
  proteins_clean[, paste0("P_", days)]
)

#Assigns row/column names
rownames(fc_matrix) <- proteins_clean$Accession
rownames(p_matrix) <- proteins_clean$Accession

colnames(fc_matrix) <- days
colnames(p_matrix) <- days

#Replaces invalid fold changes and p-values with missing values
fc_matrix[!is.finite(fc_matrix) | fc_matrix <= 0] <- NA
p_matrix[!is.finite(p_matrix) | p_matrix < 0 | p_matrix > 1] <- NA

#Applies log2 to our fold-change matrix
#Simplifies our data - doubling is +1, and halving is -1
log2fc_matrix <- log2(fc_matrix)

#Identifies differentially abundant proteins
fc_pass <- fc_matrix > fc_upper | fc_matrix < fc_lower
p_pass <- p_matrix < alpha

significant_matrix <- fc_pass & p_pass

#Identifies proteins meeting both thresholds
responsive <- rowSums(significant_matrix, na.rm = TRUE) > 0

#Applies a minimum peptide threshold
peptide_pass <- proteins_clean$Unique_Peptides >= min_peptides

#Creates a new data frame with only signficant proteins
significance_summary <- data.frame(
  Day = days,
  
  Quantified = colSums(
    !is.na(fc_matrix) & !is.na(p_matrix) & peptide_pass
  ),
  
  Fold_Change_Pass = colSums(
    fc_pass & peptide_pass,
    na.rm = TRUE
  ),
  
  P_Value_Pass = colSums(
    p_pass & peptide_pass,
    na.rm = TRUE
  ),
  
  Increased = colSums(
    fc_matrix > fc_upper & p_pass & peptide_pass,
    na.rm = TRUE
  ),
  
  Decreased = colSums(
    fc_matrix < fc_lower & p_pass & peptide_pass,
    na.rm = TRUE
  )
) %>%
  mutate(Total = Increased + Decreased)