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

# shared objects ###

cols <- c(Exclosure = "#00441B", Grazed = "#74C476", Wallow = "#D2B48C")
dir.create("./output", showWarnings = FALSE)
FIG_W <- 6; FIG_H <- 5; FIG_DPI <- 300

set.seed(178)

source("./R/functions.R")

# data prep ###
# load in ps objects
ps_glom  <- readRDS("./data/physeq_objects/ps_glom.RDS")
ps       <- readRDS("./data/physeq_objects/ps_nachusa_clean.RDS")
ps_genus <- readRDS("./data/physeq_objects/ps_genus_nachusa_clean.RDS")

# making presence-absence otu tables as well as unconverted count otu tables
otu_pa    <- get_pa(ps)
otu_genus <- get_pa(ps_genus)
otu       <- get_counts(ps)
otu_genus_counts <- get_counts(ps_genus)

# Assign genus names as column names
genus_labels <- as.data.frame(tax_table(ps_genus))$Genus
tax_df    <- as.data.frame(tax_table(ps_genus))
genus_labels <- ifelse(
  duplicated(tax_df$Genus) | duplicated(tax_df$Genus, fromLast = TRUE),
  paste0(tax_df$Family, "_", tax_df$Genus),
  tax_df$Genus
)
colnames(otu_genus)        <- genus_labels
colnames(otu_genus_counts) <- genus_labels

stopifnot(all(rownames(otu_pa)    == rownames(otu)))
stopifnot(all(rownames(otu_genus) == rownames(otu_genus_counts)))


# generating richness column ###
meta <- data.frame(sample_data(ps)) |>
  mutate(
    asv_richness   = rowSums(otu_pa),
    genus_richness = rowSums(otu_genus),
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

# models with observed richness - fig. 3a ###
asv_mod <- lmer(asv_richness ~ (1 | subsite) + treatment, data = meta, REML = TRUE)
asv_anova <- anova(asv_mod, type = 2, ddf = "Kenward-Roger")
asv_tukey <- emmeans(asv_mod, pairwise ~ treatment, adjust = "tukey")

genus_mod <- lmer(genus_richness ~ (1 | subsite) + treatment, data = meta, REML = TRUE)
genus_anova <- anova(genus_mod, type = 2, ddf = "Kenward-Roger")
genus_tukey <- emmeans(genus_mod, pairwise ~ treatment, adjust = "tukey")

asv_mod_plant <- lmer(asv_richness ~ (1 | subsite) + treatment + Plant_Species_Richness, data = meta, REML = TRUE)
asv_anova_plant <- anova(asv_mod_plant, type = 2, ddf = "Kenward-Roger")

genus_mod_plant <- lmer(genus_richness ~ (1 | subsite) + treatment + Plant_Species_Richness, data = meta, REML = TRUE)
genus_anova_plant <- anova(genus_mod_plant, type = 2, ddf = "Kenward-Roger")


# sensitivity analysis for rarefaction - Appendix S3 ###
# setting rarefaction depth and removing all samples below this number
rare_depth <- 500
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

asv_mod_rare <- lmer(asv_richness_rare ~ (1 | subsite) + treatment, data = meta_rare, REML = TRUE)
asv_anova_rare <- anova(asv_mod_rare, type = 3, ddf = "Kenward-Roger")
asv_tukey_rare <- emmeans(asv_mod_rare, pairwise ~ treatment, adjust = "tukey")

asv_mod_rare_plant <- lmer(asv_richness_rare ~ (1 | subsite) + treatment + Plant_Species_Richness, data = meta_rare, REML = TRUE)
asv_anova_rare_plant <- anova(asv_mod_rare_plant, type = 3, ddf = "Kenward-Roger")

# richness plots ###
ggsave("./output/nachusa_asv_richness.tiff", plot = plot_richness(meta, "asv_richness", "ASV Richness", asv_tukey),
       width = 8.5, height = 10, units = "cm",
       dpi = 600)
ggsave("./output/nachusa_asv_richness.png", plot = plot_richness(meta, "asv_richness", "ASV Richness", asv_tukey),
       width = 8.5, height = 10, units = "cm",
       dpi = 600)
ggsave("./output/nachusa_genus_richness.tiff", plot = plot_richness(meta, "genus_richness", "Genus Richness", genus_tukey),
       width = 8.5, height = 10, units = "cm",
       dpi = 600)
ggsave("./output/nachusa_genus_richness.png", plot = plot_richness(meta, "genus_richness", "Genus Richness", genus_tukey),
       width = 8.5, height = 10, units = "cm",
       dpi = 600)

save_png("nachusa_asv_richness_rarefied.png",
         plot_richness(meta_rare, "asv_richness_rare",
                       paste0("ASV Richness (rarefied ", rare_depth, ")"),
                       asv_tukey_rare))

# community composition analysis - Fig. 2a and Appendix S3 ###
# we use the function run_beta across all community composition analyses
beta_asv       <- run_beta(otu_pa, meta)
beta_genus     <- run_beta(otu_genus, meta)
beta_asv_avg   <- run_beta(otu, meta, rarefy_depth = rare_depth)

paper_figure <- beta_asv$plot + theme(aspect.ratio = 1,
legend.position = c(0.34, 0.3), legend.justification = c("right", "bottom"),
legend.background = element_rect(fill = scales::alpha("white", 0.7), color = NA),
legend.title = element_text(size = 9), legend.text = element_text(size = 8),
legend.key.size = unit(0.4, "cm"))

ggsave(filename = "./output/nachusa_nmds_asv.tiff", plot = paper_figure, width    = 8.5, height   = 8.5, units    = "cm", 
       dpi      = 600)
ggsave(filename = "./output/nachusa_nmds_asv.png", plot = paper_figure, width    = 8.5, height   = 8.5, units    = "cm", 
       dpi      = 600)
ggsave(filename = "./output/nachusa_nmds_genus.tiff", plot = beta_genus$plot, width    = 8.5, height   = 8.5, units    = "cm", 
       dpi      = 600)
ggsave(filename = "./output/nachusa_nmds_genus.png", plot = beta_genus$plot, width    = 8.5, height   = 8.5, units    = "cm", 
       dpi      = 600)
save_png("nachusa_nmds_asv_avg.png",   beta_asv_avg$plot,       width = 6, height = 6)

# site-level description for methods ###
ps_nachusa_full <- subset_samples(
  ps_glom,
  site == "Nachusa" & treatment %in% c("Grazed", "Wallow", "Exclosure")
)

otu_pa_full <- get_pa(ps_nachusa_full)

# distinct ASVs detected in at least one sample at the site
asv_present <- colnames(otu_pa_full)[colSums(otu_pa_full) > 0]
n_asv_site  <- length(asv_present)

# distinct genera among those ASVs, deduplicated by genus name
# (unclassified / missing genus assignments excluded)
tax_full      <- as.data.frame(tax_table(ps_nachusa_full))
genus_present <- tax_full[asv_present, "Genus"]
genus_present <- genus_present[!is.na(genus_present) &
                                 !genus_present %in% c("", "NA", "g__unclassified")]
n_genus_site  <- n_distinct(genus_present)

cat("\nDistinct ASVs at Nachusa:  ", n_asv_site,   "\n")
cat("Distinct genera at Nachusa:", n_genus_site, "\n\n")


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


# fur samples ###
pa_all <- get_pa(ps_glom)
sample_data    <- data.frame(sample_data(ps_glom))[rownames(pa_all), ]

# ASVs detected in at least one Nachusa sample of each treatment
trts <- c("Exclosure", "Grazed", "Wallow", "Fur", "Dung")
asvs <- lapply(setNames(trts, trts), function(t) {
  x <- pa_all[sample_data$site == "Nachusa" & sample_data$treatment %in% t, , drop = FALSE]
  colnames(x)[colSums(x) > 0]
})
soil_all <- unique(unlist(asvs[c("Exclosure", "Grazed", "Wallow")]))

# fur / dung ASVs and how many also occur in soil
shared_with_soil <- bind_rows(lapply(c("Fur", "Dung"), function(t) {
  data.frame(source           = t,
             n_asv            = length(asvs[[t]]),
             shared_any_soil  = sum(asvs[[t]] %in% soil_all),
             pct_shared       = round(100 * mean(asvs[[t]] %in% soil_all), 1),
             shared_Exclosure = sum(asvs[[t]] %in% asvs$Exclosure),
             shared_Grazed    = sum(asvs[[t]] %in% asvs$Grazed),
             shared_Wallow    = sum(asvs[[t]] %in% asvs$Wallow))
}))

print(shared_with_soil)
