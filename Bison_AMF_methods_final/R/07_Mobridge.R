library(phyloseq)
library(tidyverse)
library(vegan)
library(betapart)
library(car)
library(emmeans)
library(multcomp)
library(pairwiseAdonis)
library(lme4)
library(lmerTest)
library(multcompView)
library(sandwich)

# shared objects ###

cols <- c(Exclosure = "#00441B", Grazed = "#74C476", Wallow = "#D2B48C")
dir.create("./output", showWarnings = FALSE)
FIG_W <- 6; FIG_H <- 5; FIG_DPI <- 300

set.seed(178)

source("./R/functions.R")

# data prep ###
# load in ps objects
ps_glom  <- readRDS("./data/physeq_objects/ps_glom.RDS")
ps       <- readRDS("./data/physeq_objects/ps_sd_clean.RDS")
ps_genus <- readRDS("./data/physeq_objects/ps_genus_sd_clean.RDS")

# making presence-absence otu tables as well as unconverted count otu tables
otu_pa    <- get_pa(ps)
otu_genus <- get_pa(ps_genus)
otu       <- get_counts(ps)
otu_genus_counts <- get_counts(ps_genus)

# Assign genus names as column names
genus_labels <- as.data.frame(tax_table(ps_genus))$Genus
tax_df_sd    <- as.data.frame(tax_table(ps_genus))
genus_labels <- ifelse(
  duplicated(tax_df_sd$Genus) | duplicated(tax_df_sd$Genus, fromLast = TRUE),
  paste0(tax_df_sd$Family, "_", tax_df_sd$Genus),
  tax_df_sd$Genus
)
colnames(otu_genus)        <- genus_labels
colnames(otu_genus_counts) <- genus_labels

stopifnot(all(rownames(otu_pa)    == rownames(otu)))
stopifnot(all(rownames(otu_genus) == rownames(otu_genus_counts)))


# generating richness column ###
# raw (untransformed) richness counts; games-howell does not need transformed data
meta <- data.frame(sample_data(ps)) |>
  mutate(
    asv_richness   = rowSums(otu_pa),
    genus_richness = rowSums(otu_genus),
    log_reads      = log(rowSums(otu)),
    treatment      = factor(treatment,
                            levels = c("Exclosure", "Grazed", "Wallow"))
  )

zero_read_samples <- rownames(meta)[rowSums(otu) == 0]

if (length(zero_read_samples) > 0) {
  cat("\nRemoving", length(zero_read_samples), "sample(s) with zero reads:\n")
  print(zero_read_samples)
} else {
  cat("\nNo zero-read samples found.\n")
}

keep_samples <- rowSums(otu) > 0

meta             <- meta[keep_samples, , drop = FALSE]
otu              <- otu[keep_samples, , drop = FALSE]
otu_pa           <- otu_pa[keep_samples, , drop = FALSE]
otu_genus        <- otu_genus[keep_samples, , drop = FALSE]
otu_genus_counts <- otu_genus_counts[keep_samples, , drop = FALSE]

stopifnot(all(rownames(meta) == rownames(otu)))
stopifnot(all(rownames(meta) == rownames(otu_pa)))
stopifnot(all(rownames(meta) == rownames(otu_genus)))
stopifnot(all(rownames(meta) == rownames(otu_genus_counts)))

# models with observed richness - fig. 3b ###
# ordinary least squares with HC3 (heteroscedasticity-consistent) standard errors
asv_mod    <- lm(asv_richness ~ treatment, data = meta)
asv_vcov   <- sandwich::vcovHC(asv_mod, type = "HC3")
asv_anova  <- car::Anova(asv_mod, type = "II", vcov. = asv_vcov)
asv_tukey  <- emmeans(asv_mod, pairwise ~ treatment, adjust = "tukey", vcov. = asv_vcov)

genus_mod    <- lm(genus_richness ~ treatment, data = meta)
genus_vcov   <- sandwich::vcovHC(genus_mod, type = "HC3")
genus_anova  <- car::Anova(genus_mod, type = "II", vcov. = genus_vcov)
genus_tukey  <- emmeans(genus_mod, pairwise ~ treatment, adjust = "tukey", vcov. = genus_vcov)

asv_mod_plant   <- lm(asv_richness ~ treatment + Plant_Species_Richness, data = meta)
asv_anova_plant <- car::Anova(asv_mod_plant, type = "II", vcov. = sandwich::vcovHC(asv_mod_plant, type = "HC3"))

genus_mod_plant   <- lm(genus_richness ~ treatment + Plant_Species_Richness, data = meta)
genus_anova_plant <- car::Anova(genus_mod_plant, type = "II", vcov. = sandwich::vcovHC(genus_mod_plant, type = "HC3"))


# sensitivity analysis for rarefaction - Appendix S3 ###
# setting rarefaction depth and removing all samples below this number
rare_depth = 30
below_depth <- rowSums(otu) < rare_depth

# removed samples
print(data.frame(sample_ID    = rownames(otu)[below_depth],
                 treatment = meta$treatment[below_depth],
                 reads     = rowSums(otu)[below_depth]))

otu_above        <- otu[!below_depth, , drop = FALSE]
otu_genus_above  <- otu_genus_counts[rownames(otu_above), , drop = FALSE]
meta_rare        <- meta[rownames(otu_above), ]

# repeated subsampling to rarefaction depth
meta_rare$asv_richness_rare <- rowMeans(replicate(1000, {
  rowSums(rrarefy(otu_above, sample = rare_depth) > 0)
}))

asv_mod_rare   <- lm(asv_richness_rare ~ treatment, data = meta_rare)
asv_vcov_rare  <- sandwich::vcovHC(asv_mod_rare, type = "HC3")
asv_anova_rare <- car::Anova(asv_mod_rare, type = "II", vcov. = asv_vcov_rare)
asv_tukey_rare <- emmeans(asv_mod_rare, pairwise ~ treatment, adjust = "tukey", vcov. = asv_vcov_rare)

asv_mod_rare_plant   <- lm(asv_richness_rare ~ treatment + Plant_Species_Richness, data = meta_rare)
asv_vcov_rare_plant  <- sandwich::vcovHC(asv_mod_rare_plant, type = "HC3")
asv_anova_rare_plant <- car::Anova(asv_mod_rare_plant, type = "II", vcov. = asv_vcov_rare_plant)

# richness plots ###
ggsave("./output/SD_asv_richness.tiff", plot = plot_richness(meta, "asv_richness", "ASV Richness", asv_tukey),
       width = 8.5, height = 10, units = "cm",
       dpi = 600)
ggsave("./output/SD_asv_richness.png", plot = plot_richness(meta, "asv_richness", "ASV Richness", asv_tukey),
       width = 8.5, height = 10, units = "cm",
       dpi = 600)
ggsave("./output/SD_genus_richness.tiff", plot = plot_richness(meta, "genus_richness", "Genus Richness", genus_tukey),
       width = 8.5, height = 10, units = "cm",
       dpi = 600)
ggsave("./output/SD_genus_richness.png", plot = plot_richness(meta, "genus_richness", "Genus Richness", genus_tukey),
       width = 8.5, height = 10, units = "cm",
       dpi = 600)

save_png("sd_asv_richness_rarefied.png",
         plot_richness(meta_rare, "asv_richness_rare",
                       paste0("ASV Richness (rarefied ", rare_depth, ")"),
                       asv_tukey_rare))

# community composition analysis - Fig. 2a and Appendix S3 ###
# we use the function run_beta across all community composition analyses
# (no blocks here, unlike nachusa)
beta_asv       <- run_beta(otu, meta, blocks = NULL)
beta_genus     <- run_beta(otu_genus_counts, meta, blocks = NULL)
beta_asv_avg   <- run_beta(otu, meta, rarefy_depth = rare_depth, blocks = NULL)

paper_figure <- beta_asv$plot + theme(aspect.ratio = 1,
                                      legend.position = c(0.95, 0.72), legend.justification = c("right", "bottom"),
                                      legend.background = element_rect(fill = scales::alpha("white", 0.7), color = NA),
                                      legend.title = element_text(size = 9), legend.text = element_text(size = 8),
                                      legend.key.size = unit(0.4, "cm"))

ggsave(filename = "./output/SD_nmds_asv.tiff", plot = paper_figure, width    = 8.5, height   = 8.5, units    = "cm", 
       dpi      = 600)
ggsave(filename = "./output/SD_nmds_asv.png", plot = paper_figure, width    = 8.5, height   = 8.5, units    = "cm", 
       dpi      = 600)
ggsave(filename = "./output/SD_nmds_genus.tiff", plot = beta_genus$plot, width    = 8.5, height   = 8.5, units    = "cm", 
       dpi      = 600)
ggsave(filename = "./output/SD_nmds_genus.png", plot = beta_genus$plot, width    = 8.5, height   = 8.5, units    = "cm", 
       dpi      = 600)
save_png("sd_nmds_asv_avg.png",   beta_asv_avg$plot,       width = 5, height = 5)

# site-level description for methods ###
ps_sd_full <- subset_samples(
  ps_glom,
  site == "Cheyenne River" & treatment %in% c("Grazed", "Wallow", "Exclosure")
)

otu_pa_full <- get_pa(ps_sd_full)

# distinct ASVs detected in at least one sample at the site
asv_present <- colnames(otu_pa_full)[colSums(otu_pa_full) > 0]
n_asv_site  <- length(asv_present)

# distinct genera among those ASVs, deduplicated by genus name
# (unclassified / missing genus assignments excluded)
tax_full      <- as.data.frame(tax_table(ps_sd_full))
genus_present <- tax_full[asv_present, "Genus"]
genus_present <- genus_present[!is.na(genus_present) &
                                 !genus_present %in% c("", "NA", "g__unclassified")]
n_genus_site  <- n_distinct(genus_present)

cat("\nDistinct ASVs at Mobridge:  ", n_asv_site,   "\n")
cat("Distinct genera at Mobridge:", n_genus_site, "\n\n")


# qualitative core species analysis ###
# this gets proportion of samples in each treatment containing the genus
occupancy <- sapply(levels(meta$treatment), function(trt) {
  colMeans(otu_genus[meta$treatment == trt, , drop = FALSE])
}) |> 
  as.data.frame() |>
  rownames_to_column("taxon_id")

core_table <- occupancy |>
  mutate(core_Exclosure = Exclosure >= 0.5,
         core_Grazed    = Grazed    >= 0.5,
         core_Wallow    = Wallow    >= 0.5) |>
  filter(core_Exclosure | core_Grazed | core_Wallow) |>
  arrange(desc(Wallow), desc(Exclosure), desc(Grazed))

print(as.data.frame(core_table))
