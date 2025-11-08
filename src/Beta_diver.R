
library(qiime2R)
library(phyloseq)
library(vegan)
library(dplyr)
library(ggplot2)
library(tidyverse)
library(pairwiseAdonis)
library(reshape2)

ps <- qza_to_phyloseq(
  features = "results/04.qiime/ASV_table_filter_freq218_emcMB.qza",
  #tree = "../results/04.qiime/rooted-tree-iqtree.qza",
  taxonomy = "results/04.qiime/taxonomy.qza",
  metadata = "data/metadata/Metadata_R.tsv")

#for meta-analysis
ps <- qza_to_phyloseq(
  features = "results/meta-analisis/MB_Sedi_filter_freq218_emc.qza",
  #tree = "../results/04.qiime/rooted-tree-iqtree.qza",
  taxonomy = "results/meta-analisis/MB_Sed_tax.qza",
  metadata = "results/meta-analisis/Metadata_R_MB.tsv")

#load phyloseq object
objeto <- readRDS("phyloseq_objeto.rds")

#Mangrove system colors
loc_colors <- c("S1MB"= "#36A60C",
                "S4MB" = "#ebba23",
                "S5MB" = "#2343c8",
                "S6MB" = "#7623c8",
                "DiMB" = "#c82382",
                "RSP" = "blue",
                "LC" = "#237890")

# Extract data from phyloseq object
#library(phyloseq)
otu_data <- otu_table(ps, taxa_are_rows = TRUE)
metadata <- as(sample_data(ps), "data.frame")

sample_data <- data.frame(sample_data(ps))

set.seed(123)
bray=vegdist(t(otu_data), method = "bray")
nmds_source_bray = vegan::metaMDS(bray, trymax = 20, k = 2)

# stress
var_stress_nmds_bray <- round(nmds_source_bray$stress, 5)

# score
scores_source_bray= nmds_source_bray %>% vegan::scores()

nmds_plot_bray <- ggplot() +
  geom_point(data=data.frame(scores_source_bray) %>%
               rownames_to_column(var = "ID")%>%
               left_join(metadata, by = "ID"),
             aes(x=NMDS1, y=NMDS2,  color = Zone),
             size=5) + theme_linedraw()+
  scale_fill_manual(values = loc_colors)+
  scale_color_manual(values = loc_colors)+
  theme(axis.text = element_text(colour = "black", size = 12),
        axis.title = element_text(colour = "black", size = 12),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 12),
        legend.position = "right",
        legend.box = "vertical")+ theme_classic() +
  labs(title="Bray-Curtis distances") +
  ylab("NMDS2")+xlab("NMDS1")

## stress legend
nmds_plot_bray <- nmds_plot_bray +
  annotate("text", x = Inf, y = -Inf,
           label = paste("Stress:", var_stress_nmds_bray),
           hjust = 1.1, vjust = -1.1, size = 4)

# show plot
nmds_plot_bray
