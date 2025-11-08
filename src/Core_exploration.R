library(microbiome)
library(phyloseq)
library(qiime2R)
library(ggplot2)
library(scales)
library(hrbrthemes)
library(dplyr)
library(tibble)
library(ampvis2)

#create phyloseq objects with qiime2 outputs
ps <- qza_to_phyloseq(
  features = "results/04.qiime/ASV_table_filter_freq218_emcMB.qza",
  #tree = "../results/04.qiime/rooted-tree-iqtree.qza",
  taxonomy = "results/04.qiime/taxonomy.qza",
  metadata = "data/metadata/Metadata_R.tsv")

#Save phyloseq object
saveRDS(ps, file = "phyloseq_objeto.rds")

#load phyloseq object
objeto <- readRDS("phyloseq_objeto.rds")

#check data
microbiome::summarize_phyloseq(ps)

# Extract metadata from phyloseq object
metadat <- data.frame(phyloseq::sample_data(ps), check.names = FALSE)

# get sums
taxa_sums <- taxa_sums(ps)
# Identify ASVs with sum 0 present in all samples
zero_taxa <- taxa_names(ps)[taxa_sums == 0]
# Remove ASVs with sum 0
physeq_qiime2 <- prune_taxa(!taxa_names(ps) %in%
                              zero_taxa, ps)
# Extract metadata
metadata <- as(sample_data(physeq_qiime2), "data.frame")

# Convert Mangrove_system to factor
sample_data(physeq_qiime2)$DIke <- as.factor(sample_data(physeq_qiime2)$DIke)

# Prevalence threshol
prevalence_threshold <- 0.5

# Storage ASVs core list
core_list <- list()
locations <- levels(sample_data(physeq_qiime2)$DIke)

# Calculate core
for (loc in locations) {
  # Filter samples by mangrove system
  physeq_loc <- prune_samples(sample_data(physeq_qiime2)$DIke== loc, physeq_qiime2)
  n_samples_loc <- nsamples(physeq_loc)
  
  # Extract OTU table
  otu <- as(otu_table(physeq_loc), "matrix")
  
  # Calc prevalence
  prevalence <- rowSums(otu > 0) / n_samples_loc
  
  # Identify ASVs with prevalence >= umbral
  core_taxa <- names(prevalence)[prevalence >= prevalence_threshold]
  
  # Guardar en la lista
  core_list[[loc]] <- core_taxa
}

# Show ASVs core by mangrove system
print(lapply(core_list, length))

# checkpoint,if empty try threshold = 1
if (all(sapply(core_list, length) == 0)) {
  cat("Try prevalence = 1...\n")
  prevalence_threshold <- 1.0
  core_list <- list()
  for (loc in locations) {
    physeq_loc <- prune_samples(sample_data(physeq_qiime2)$Dique == loc, physeq_qiime2)
    n_samples_loc <- nsamples(physeq_loc)
    otu <- as(otu_table(physeq_loc), "matrix")
    prevalence <- rowSums(otu > 0) / n_samples_loc
    core_taxa <- names(prevalence)[prevalence >= prevalence_threshold]
    core_list[[loc]] <- core_taxa
  }
  print(lapply(core_list, length))
}

# Unique core ASV list
all_core_asvs <- unique(unlist(core_list))

# Create matrix presence/absence
core_matrix <- matrix(0, nrow = length(all_core_asvs), ncol = length(locations),
                      dimnames = list(all_core_asvs, locations))

# fill matrix: 
for (loc in locations) {
  core_matrix[core_list[[loc]], loc] <- 1
}

# Convert to data frame to UpSetR
core_df <- as.data.frame(core_matrix)

# Create intersection list
queries_list <- list()

library(UpSetR)
# S1MB
#queries_list <- append(queries_list, list(
 # list(query = intersects, params = list("S1MB"), color = "#36A60C",
  #     active = TRUE, query.name = "S1MB")))

# S4MB
queries_list <- append(queries_list, list(
  list(query = intersects, params = list("S4MB"), color = "#ebba23",
       active = TRUE, query.name = "S4MB")))

# S5MB
#queries_list <- append(queries_list, list(
 # list(query = intersects, params = list("S5MB"), color = "#2343c8",
  #     active = TRUE, query.name = "S5MB")))

# S6MB
#queries_list <- append(queries_list, list(
 # list(query = intersects, params = list("S6MB"), color = "#7623c8",
  #     active = TRUE, query.name = "S6MB")))

# DiMB
queries_list <- append(queries_list, list(
  list(query = intersects, params = list("DiMB"), color = "#c82382",
       active = TRUE, query.name = "DiMB")))

# Core
queries_list <- append(queries_list, list(
  list(query = intersects, params = list("S1MB", 
                                         "S4MB",
                                         "S5MB",
                                         "S6MB",
                                         "DiMB"),
       color = "#3aecf7", active = TRUE, query.name = "Core")))

# La piedad
queries_list <- append(queries_list, list(
  list(query = intersects, params = list("S4MB", "S5MB", "S6MB"),
       color = "#f1f73a", active = TRUE, query.name = "La Piedad")))

# La Piedad + Dique Miguelito
#queries_list <- append(queries_list, list(
 # list(query = intersects, params = list("S1MB", "S4MB", "S5MB", "S6MB"),
  #     color = "#68a8c8", active = TRUE, query.name = "La piedad + Dique Miguelito")))

# La Piedad + Cascadas de reforma
queries_list <- append(queries_list, list(
  list(query = intersects, params = list("DiMB", "S4MB", "S5MB", "S6MB"),
       color = "#c7ef71", active = TRUE, query.name = "La piedad + Cascadas de Reforma")))

# Dique Miguelito + Cascadas de reforma
queries_list <- append(queries_list, list(
  list(query = intersects, params = list("DiMB", "S1MB"),
       color = "#7175ef", active = TRUE, query.name = "La piedad + Cascadas de Reforma")))


## 04. UpSet plot


#library(UpSetR)
upset_plot <- upset(core_df,
                    sets = colnames(core_df),
                    order.by = "freq",
                    mainbar.y.label = "Shared ASVs",
                    sets.x.label = "ASVs per Site",
                    text.scale = 1.5,
                    point.size = 4,
                    line.size = 1.5,
                    query.legend = "bottom",
                    sets.bar.color = 
                      c("#ebba23","#c82382","#7623c8","#36A60C", "#2343c8"),
                    queries = queries_list)

# show
print(upset_plot)

### get unique ASVs per Dike
unique_asvs <- list()
for (loc in colnames(core_df)) {
  unique_asvs[[loc]] <- rownames(core_df)[rowSums(core_df == 1) == 1 & core_df[[loc]] == 1]
  cat(loc, ": Unique ASVs:", length(unique_asvs[[loc]]), "\n")
  print(head(unique_asvs[[loc]], 5))  # Show first 5
}

# Verify taxonomy
if (!is.null(tax_table(physeq_qiime2))) {
  tax_table_df <- as.data.frame(tax_table(physeq_qiime2))
  # Get taxonomy function
  get_taxonomy <- function(asv_list) {
    if (length(asv_list) > 0) {
      taxonomy <- tax_table_df[asv_list, , drop = FALSE]
      return(taxonomy)
    } else {
      return(NULL)
    }
  }
}
# Get taxonomy
taxonomy_unique <- lapply(unique_asvs, get_taxonomy)

# show first 5 unique ASVs
for (loc in names(taxonomy_unique)) {
  cat("\nFirst unique ASVs taxonomy", loc, ":\n")
  if (!is.null(taxonomy_unique[[loc]])) {
    print(head(taxonomy_unique[[loc]], 5))
  } else {
    cat("There are no unique ASVs for", loc, "\n")
  }
}

# Confirm the total number of unique ASVs
lapply(taxonomy_unique, function(x) if (!is.null(x)) nrow(x) else 0)

# Create a list to store unique asv to Phylum level
phylum_unique <- list()

# Iterate on each Mangrove system
for (loc in names(taxonomy_unique)) {
  if (!is.null(taxonomy_unique[[loc]])) {
    # Extract taxonomy phylum
    tax_df <- taxonomy_unique[[loc]]
    if ("Phylum" %in% colnames(tax_df)) {
      phylum <- tax_df$Phylum
      phylum <- phylum[!is.na(phylum)]  # Exclude NA
      phylum_unique[[loc]] <- unique(phylum)
    } else {
      cat("Phylum is not available to", loc, "\n")
      phylum_unique[[loc]] <- character(0)
    }
  } else {
    phylum_unique[[loc]] <- character(0)
  }
}

# Identify exclusive phylum for Mangrove system
all_phylums <- unique(unlist(phylum_unique))
phylum_exclusive <- list()
for (loc in names(phylum_unique)) {
  other_locations <- setdiff(names(phylum_unique), loc)
  other_phylum <- unique(unlist(phylum_unique[other_locations]))
  exclusive_phylum <- setdiff(phylum_unique[[loc]], other_phylum)
  phylum_exclusive[[loc]] <- exclusive_phylum
  cat("Exclusive phylum in", loc, ":", length(exclusive_phylum), "\n")
  if (length(exclusive_phylum) > 0) {
    print(exclusive_phylum)
  } else {
    cat("There are not exclusive phylum.\n")
  }
}

# Create a list to store unique asv to specific taxonomy level
families_unique <- list()

# Iterate on each Mangrove system
for (loc in names(taxonomy_unique)) {
  if (!is.null(taxonomy_unique[[loc]])) {
    # Extract taxonomy families
    tax_df <- taxonomy_unique[[loc]]
    if ("Family" %in% colnames(tax_df)) {
      families <- tax_df$Family
      families <- families[!is.na(families)]  # Exclude NA
      families_unique[[loc]] <- unique(families)
    } else {
      cat("Family is not available to", loc, "\n")
      families_unique[[loc]] <- character(0)
    }
  } else {
    families_unique[[loc]] <- character(0)
  }
}

# Identify exclusive family for Mangrove system
all_families <- unique(unlist(families_unique))
families_exclusive <- list()
for (loc in names(families_unique)) {
  other_locations <- setdiff(names(families_unique), loc)
  other_families <- unique(unlist(families_unique[other_locations]))
  exclusive_families <- setdiff(families_unique[[loc]], other_families)
  families_exclusive[[loc]] <- exclusive_families
  cat("Exclusive family in", loc, ":", length(exclusive_families), "\n")
  if (length(exclusive_families) > 0) {
    print(exclusive_families)
  } else {
    cat("There are not exclusive family.\n")
  }
}

# Combine taxonomy in data.frame
taxonomy_unique_df <- do.call(rbind, lapply(names(taxonomy_unique), function(loc) {
  if (!is.null(taxonomy_unique[[loc]])) {
    df <- taxonomy_unique[[loc]]
    df$Location <- loc
    df$ASV <- rownames(df)# add name asv column
    return(df)
  } else {
    return(NULL)
  }
}))

# Move columns
taxonomy_unique_df <- taxonomy_unique_df[, c("ASV", "Location", setdiff(names(taxonomy_unique_df), c("ASV", "Location")))]

# print tail table to see unique ASV 
tail(taxonomy_unique_df)

shared_asvs <- Reduce(intersect, core_list)
print(shared_asvs)

shared_taxonomy <- get_taxonomy(shared_asvs)
print(shared_taxonomy)

shared_phyla <- unique(shared_taxonomy$Phylum[!is.na(shared_taxonomy$Phylum)])
print(shared_phyla)

shared_family <- unique(shared_taxonomy$Family[!is.na(shared_taxonomy$Family)])
print(shared_family)

# Quitar todas las ASVs que pertenecen a Enterobacteriaceae
filtered_taxonomy <- shared_taxonomy[shared_taxonomy$Family != "Enterobacteriaceae",]
filtered_taxonomy
# Quitar todas las ASVs que pertenecen a Enterococaceae
filtered_taxonomy2 <- filtered_taxonomy[filtered_taxonomy$Family != "Enterococcaceae", ]

shared_phyla <- unique(filtered_taxonomy2$Phylum[!is.na(filtered_taxonomy2$Phylum)])
print(shared_phyla)

# Quitar todas las ASVs que pertenecen a Enterococaceae
filtered_taxonomy3 <- filtered_taxonomy2[filtered_taxonomy2$Genus != "Prevotella", ]


# create and extract otu table
otu_table_ampvis <- data.frame(OTU = rownames(phyloseq::otu_table(ps)@.Data),
                               phyloseq::otu_table(ps)@.Data,
                               phyloseq::tax_table(ps)@.Data,
                               check.names = FALSE)

# Metadata
meta_data_ampvis <- data.frame(phyloseq::sample_data(ps),
                               check.names = FALSE)

# change index by SampleID
meta_data_ampvis <- meta_data_ampvis %>% rownames_to_column(var = "sampleID")

# ampvis object
av2 <- amp_load(otu_table_ampvis, meta_data_ampvis)


ampv_heatmap_sar324 <- amp_heatmap(
  data = av2,
  group_by = "SampleID",
  facet_by = "DIke",
  plot_values = TRUE,
  tax_show = 30,
  showRemainingTaxa = FALSE,
  tax_aggregate = "Order",
  tax_add = "Kingdom",
  plot_colorscale = "log10",
  plot_values_size = 2.6,
  color_vector = c("#0D94DB", "#66DB0D", "#DB7F0D")
) +
  theme(
    axis.text.x = element_text(angle = 0, size = 8, vjust = 1, hjust = 0.5),
    axis.text.y = element_text(size = 9),
    legend.position = "right"
  )

ampv_heatmap_sar324
