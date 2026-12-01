# ==============================================================================
# SCRIPT 2: DOWNSTREAM ANALYSIS & VISUALIZATION 
# ==============================================================================

setwd("~/Desktop/Sequencing Data")


# ==============================================================================
# STEP 1: LOAD LIBRARIES & PHYLOSEQ OBJECT
# ==============================================================================
library(tidyverse) 
library(phyloseq)  
library(picante)   
library(microbiome) 
library(ggVennDiagram)

# Load the phyloseq object created in Script 1
in_dir <- "dada2_results_Liquid_Nitrogen"
LN_ps <- readRDS(file.path(in_dir, "Liquid_Nitrogen_phyloseq_obj.rds"))


# ==============================================================================
# STEP 1.5: COMPLETELY OVERWRITE METADATA WITH FRESH CSV
# ==============================================================================
cat("Overwriting phyloseq metadata with fresh CSV...\n")

# Load the new metadata CSV
meta_path <- "sample.metadata.csv"
new_meta <- read.csv(meta_path, stringsAsFactors = FALSE)
if (ncol(new_meta) == 1) {
  new_meta <- read.csv(meta_path, sep = "\t", stringsAsFactors = FALSE)
}
names(new_meta) <- trimws(names(new_meta))

# Find the sample ID column and set it as row names
id_col <- grep("sample_id|sampleid", names(new_meta), ignore.case = TRUE, value = TRUE)[1]
if (is.na(id_col)) stop("Could not find a sample_id column in the metadata.")

# Ensure row names match the phyloseq object's sample names. 
if (length(sample_names(LN_ps)) == nrow(new_meta)) {
  rownames(new_meta) <- sample_names(LN_ps)
} else {
  rownames(new_meta) <- new_meta[[id_col]]
}

# Overwrite the sample data in the phyloseq object
sample_data(LN_ps) <- sample_data(new_meta)

# Find your treat_day column and standardize it to "Treatment" for the plots
treat_col <- grep("treat_day", names(sample_data(LN_ps)), ignore.case = TRUE, value = TRUE)[1]
if (is.na(treat_col)) stop("Could not find a 'treat_day' column in the metadata.")

# --- SET CUSTOM FACTOR LEVELS HERE ---
sample_data(LN_ps)$Treatment <- factor(
  sample_data(LN_ps)[[treat_col]], 
  levels = c("initial", "CT_7", "CT_14", "LN_7", "LN_14")
)

cat("--- UPDATED PHYLOSEQ DATASET SUMMARY ---\n")
print(LN_ps)
cat("\n")


# ==============================================================================
# STEP 2: SEQUENCING DEPTH EVALUATION 
# ==============================================================================
LN_sample_counts <- sample_sums(LN_ps)

cat("--- SEQUENCING DEPTH SUMMARY ---\n")
cat("Min reads per sample:   ", min(LN_sample_counts), "\n")
cat("Median reads per sample:", median(LN_sample_counts), "\n")
cat("Mean reads per sample:  ", round(mean(LN_sample_counts), 2), "\n")
cat("Max reads per sample:   ", max(LN_sample_counts), "\n\n")

LN_df_seq_depth <- data.frame(
  Sample    = names(LN_sample_counts),
  Reads     = LN_sample_counts,
  Treatment = sample_data(LN_ps)$Treatment
)

LN_p_depth <- ggplot(LN_df_seq_depth, aes(x = Treatment, y = Reads, fill = Treatment)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, color = "black") +
  geom_jitter(width = 0.12, size = 2.5, alpha = 0.75) +
  labs(
    title    = "Sequencing Depth Variation Across Treatment Days",
    subtitle = "Post-QC sequence read yield per experimental day",
    x        = "Treatment Day",
    y        = "Total Read Count per Sample"
  ) +
  theme_bw() +
  theme(legend.position = "none")

print(LN_p_depth)


# ==============================================================================
# STEP 3: ALPHA DIVERSITY (Rarefied to Equal Sequencing Depth)
# ==============================================================================
set.seed(42)
LN_ps_rare <- rarefy_even_depth(LN_ps, rngseed = 42, verbose = FALSE)

LN_alpha_standard <- suppressWarnings(
  estimate_richness(LN_ps_rare, measures = c("Observed", "Shannon"))
)

LN_otu_matrix <- as(otu_table(LN_ps_rare), "matrix")
if (taxa_are_rows(LN_ps_rare)) {
  LN_otu_matrix <- t(LN_otu_matrix)
}

LN_faith_pd <- pd(LN_otu_matrix, phy_tree(LN_ps_rare), include.root = TRUE)

LN_alpha_diversity_summary <- LN_alpha_standard %>%
  mutate(
    Faith_PD  = LN_faith_pd$PD,
    Treatment = sample_data(LN_ps_rare)$Treatment
  )

cat("--- ALPHA DIVERSITY METRICS TABLE (RAREFIED) ---\n")
print(LN_alpha_diversity_summary)
cat("\n")

LN_df_alpha_long <- LN_alpha_diversity_summary %>%
  rownames_to_column(var = "Sample") %>%
  pivot_longer(
    cols      = c("Observed", "Shannon", "Faith_PD"),
    names_to  = "Metric",
    values_to = "Value"
  )

LN_df_alpha_long$Treatment <- factor(
  LN_df_alpha_long$Treatment, 
  levels = c("initial", "CT_7", "CT_14", "LN_7", "LN_14")
)

LN_p_alpha <- ggplot(LN_df_alpha_long, aes(x = Treatment, y = Value, fill = Treatment)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.75, color = "black") +
  geom_jitter(width = 0.15, size = 2.5, alpha = 0.85) +
  facet_wrap(~ Metric, scales = "free_y") +
  theme_bw() +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 10),
    legend.position = "none",
    strip.text      = element_text(face = "bold", size = 11)
  ) +
  labs(
    title    = "Alpha Diversity Metrics Across Treatment Days",
    subtitle = "Richness (Observed), Evenness/Diversity (Shannon), and Phylogenetic Diversity (Faith's PD)",
    x        = "Treatment Day",
    y        = "Metric Score"
  )

print(LN_p_alpha)


# ==============================================================================
# STEP 4: BETA DIVERSITY (PCoA on Relative Abundance Bray-Curtis)
# ==============================================================================
LN_ps_rel <- transform_sample_counts(LN_ps, function(x) x / sum(x))

LN_dist_bray <- phyloseq::distance(LN_ps_rel, method = "bray")
LN_ordination_bray <- ordinate(LN_ps_rel, method = "PCoA", distance = LN_dist_bray)

LN_p_beta <- plot_ordination(LN_ps_rel, LN_ordination_bray, color = "Treatment") +
  geom_point(size = 4.5, alpha = 0.85) +
  stat_ellipse(type = "t", linetype = 2, alpha = 0.5) +
  theme_bw() +
  labs(
    title    = "Beta Diversity: PCoA of Bray-Curtis Dissimilarity",
    subtitle = "Computed on relative abundance profiles across treatment days",
    color    = "Treatment Day"
  ) +
  theme(
    plot.title   = element_text(size = 12, face = "bold"),
    legend.title = element_text(face = "bold")
  )

print(LN_p_beta)


# ==============================================================================
# STEP 5: TAXONOMIC COMPOSITION PLOTS (Phylum, Order, Family)
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. PHYLUM LEVEL PLOT (5% Threshold)
# ------------------------------------------------------------------------------
LN_ps_phylum <- tax_glom(LN_ps_rel, taxrank = "Phylum", NArm = FALSE)
LN_df_phylum <- psmelt(LN_ps_phylum)

LN_df_phylum <- LN_df_phylum %>%
  mutate(
    Phylum = ifelse(is.na(Phylum), "Unclassified", as.character(Phylum)),
    Phylum = gsub("^[a-z]__", "", Phylum)
  )

rare_phyla <- LN_df_phylum %>%
  group_by(Phylum) %>%
  summarize(Mean_Abundance = mean(Abundance), .groups = "drop") %>%
  filter(Mean_Abundance < 0.05) %>%
  pull(Phylum)

LN_df_phylum <- LN_df_phylum %>%
  mutate(Phylum = ifelse(Phylum %in% rare_phyla, "Others < 5%", Phylum)) %>%
  group_by(Sample, Treatment, Phylum) %>%
  summarize(Abundance = sum(Abundance), .groups = "drop")

ordered_phyla <- c(setdiff(unique(LN_df_phylum$Phylum), "Others < 5%"), "Others < 5%")
LN_df_phylum$Phylum <- factor(LN_df_phylum$Phylum, levels = ordered_phyla)

LN_p_phylum <- ggplot(LN_df_phylum, aes(x = Sample, y = Abundance, fill = Phylum)) +
  geom_bar(stat = "identity", position = "stack", width = 1, color = NA) +
  facet_grid(~ Treatment, scales = "free_x", space = "free_x") + 
  xlab("Samples") + ylab("Relative Abundance") +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0.01)) +
  theme_bw() + 
  theme(
    axis.text.x = element_blank(), axis.ticks.x = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "right", legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(size = 9), panel.spacing = unit(0.2, "lines")
  ) +
  guides(fill = guide_legend(ncol = 2))

print(LN_p_phylum)


# ------------------------------------------------------------------------------
# 2. ORDER LEVEL PLOT (2% Threshold)
# ------------------------------------------------------------------------------
LN_ps_order <- tax_glom(LN_ps_rel, taxrank = "Order", NArm = FALSE)
LN_df_order <- psmelt(LN_ps_order)

LN_df_order <- LN_df_order %>%
  mutate(
    Order = ifelse(is.na(Order), "Unclassified", as.character(Order)),
    Order = gsub("^[a-z]__", "", Order)
  )

rare_orders <- LN_df_order %>%
  group_by(Order) %>%
  summarize(Mean_Abundance = mean(Abundance), .groups = "drop") %>%
  filter(Mean_Abundance < 0.02) %>%
  pull(Order)

LN_df_order <- LN_df_order %>%
  mutate(Order = ifelse(Order %in% rare_orders, "Others < 2%", Order)) %>%
  group_by(Sample, Treatment, Order) %>%
  summarize(Abundance = sum(Abundance), .groups = "drop")

ordered_orders <- c(setdiff(unique(LN_df_order$Order), "Others < 2%"), "Others < 2%")
LN_df_order$Order <- factor(LN_df_order$Order, levels = ordered_orders)

LN_p_order <- ggplot(LN_df_order, aes(x = Sample, y = Abundance, fill = Order)) +
  geom_bar(stat = "identity", position = "stack", width = 1, color = NA) +
  facet_grid(~ Treatment, scales = "free_x", space = "free_x") + 
  xlab("Samples") + ylab("Relative Abundance") +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0.01)) +
  theme_bw() + 
  theme(
    axis.text.x = element_blank(), axis.ticks.x = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "right", legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(size = 9), panel.spacing = unit(0.2, "lines")
  ) +
  guides(fill = guide_legend(ncol = 2))

print(LN_p_order)


# ------------------------------------------------------------------------------
# 3. FAMILY LEVEL PLOT (1% Threshold, With Custom Colors)
# ------------------------------------------------------------------------------
LN_ps_fam <- tax_glom(LN_ps_rel, taxrank = "Family", NArm = FALSE)
LN_df_fam <- psmelt(LN_ps_fam)

LN_df_fam <- LN_df_fam %>%
  mutate(
    Family = ifelse(is.na(Family), "Unclassified", as.character(Family)),
    Family = gsub("^[a-z]__", "", Family)
  )

rare_families <- LN_df_fam %>%
  group_by(Family) %>%
  summarize(Mean_Abundance = mean(Abundance), .groups = "drop") %>%
  filter(Mean_Abundance < 0.01) %>%
  pull(Family)

LN_df_fam <- LN_df_fam %>%
  mutate(Family = ifelse(Family %in% rare_families, "Others < 1%", Family)) %>%
  group_by(Sample, Treatment, Family) %>%
  summarize(Abundance = sum(Abundance), .groups = "drop")

ordered_families <- c(setdiff(unique(LN_df_fam$Family), "Others < 1%"), "Others < 1%")
LN_df_fam$Family <- factor(LN_df_fam$Family, levels = ordered_families)

custom_family_colors <- c(
  "67-14"                  = "#E31A1C", "Bacillaceae"            = "#1F78B4", 
  "Caulobacteraceae"       = "#33A02C", "Chitinophagaceae"       = "#FF7F00", 
  "Devosiaceae"            = "#6A3D9A", "Flavobacteriaceae"      = "#A6CEE3", 
  "Hyphomicrobiaceae"      = "#B2DF8A", "Isosphaeraceae"         = "#FDBF6F", 
  "JG30-KF-CM45"           = "#CAB2D6", "Microbacteriaceae"      = "#FB9A99", 
  "Microtrichaceae"        = "#FFFF99", "Nocardioidaceae"        = "#B15928", 
  "Paenibacillaceae"       = "#8DD3C7", "Pirellulaceae"          = "#BEBADA", 
  "Pseudomonadaceae"       = "#FB8072", "Pseudonocardiaceae"     = "#80B1D3", 
  "Rhizobiaceae"           = "#FDB462", "Rhodobacteraceae"       = "#B3DE69", 
  "Solirubrobacteraceae"   = "#FCCDE5", "Sphingomonadaceae"      = "#BC80BD", 
  "Staphylococcaceae"      = "#CCEBC5", "Thermoactinomycetaceae" = "#FFED6F", 
  "Trueperaceae"           = "#1B9E77", "Xanthomonadaceae"       = "#D95F02", 
  "Others < 1%"            = "darkgray"
)

LN_p_family <- ggplot(LN_df_fam, aes(x = Sample, y = Abundance, fill = Family)) +
  geom_bar(stat = "identity", position = "stack", width = 1, color = NA) +
  facet_grid(~ Treatment, scales = "free_x", space = "free_x") + 
  xlab("Samples") + ylab("Relative Abundance") +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0.01)) +
  scale_fill_manual(values = custom_family_colors) + 
  theme_bw() + 
  theme(
    axis.text.x = element_blank(), axis.ticks.x = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "right", legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(size = 9), panel.spacing = unit(0.2, "lines")
  ) +
  guides(fill = guide_legend(ncol = 2))

print(LN_p_family)


# ==============================================================================
# STEP 6: VENN DIAGRAMS OF SHARED FAMILIES (SPLIT BY DAY)
# ==============================================================================

LN_df_venn <- psmelt(LN_ps_fam)

LN_df_venn <- LN_df_venn %>%
  mutate(
    Family = ifelse(is.na(Family), "Unclassified", as.character(Family)),
    Family = gsub("^[a-z]__", "", Family)
  )

venn_summary <- LN_df_venn %>%
  group_by(Treatment, Family) %>%
  summarize(Mean_Abundance = mean(Abundance), .groups = "drop")


# ------------------------------------------------------------------------------
# VENN 1: DAY 7 (Initial vs Control Day 7 vs Liquid Nitrogen Day 7)
# ------------------------------------------------------------------------------
day7_groups <- c("initial", "CT_7", "LN_7")

venn_list_day7 <- lapply(day7_groups, function(trt) {
  venn_summary %>%
    filter(Treatment == trt & Mean_Abundance > 0) %>%
    pull(Family) %>%
    unique()
})
names(venn_list_day7) <- day7_groups

LN_p_venn_day7 <- ggVennDiagram(
  venn_list_day7, 
  label_alpha = 0, 
  set_color = "black"
) +
  scale_fill_gradient(low = "white", high = "#1F78B4") + 
  labs(
    title = "Shared Taxonomic Families: Day 7",
    subtitle = "Initial vs Control (CT_7) vs Liquid Nitrogen (LN_7)"
  ) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 12)
  )

print(LN_p_venn_day7)


# ------------------------------------------------------------------------------
# VENN 2: DAY 14 (Initial vs Control Day 14 vs Liquid Nitrogen Day 14)
# ------------------------------------------------------------------------------
day14_groups <- c("initial", "CT_14", "LN_14")

venn_list_day14 <- lapply(day14_groups, function(trt) {
  venn_summary %>%
    filter(Treatment == trt & Mean_Abundance > 0) %>%
    pull(Family) %>%
    unique()
})
names(venn_list_day14) <- day14_groups

LN_p_venn_day14 <- ggVennDiagram(
  venn_list_day14, 
  label_alpha = 0, 
  set_color = "black"
) +
  scale_fill_gradient(low = "white", high = "#33A02C") + # Green gradient for Day 14
  labs(
    title = "Shared Taxonomic Families: Day 14",
    subtitle = "Initial vs Control (CT_14) vs Liquid Nitrogen (LN_14)"
  ) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 12)
  )

print(LN_p_venn_day14)
