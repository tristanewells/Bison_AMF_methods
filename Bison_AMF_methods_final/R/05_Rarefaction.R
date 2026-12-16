library(phyloseq)
library(vegan)
library(tidyverse)


# shared objects ###
set.seed(522)

source("./R/functions.R")

trt_cols <- c(Exclosure = "#00441B", Grazed = "#74C476", Wallow = "#D2B48C")

dir.create("./output", showWarnings = FALSE)


# load in data ###
ps <- readRDS("./data/physeq_objects/ps_glom.RDS")

# subsetting the samples by site
ps_nachusa <- subset_samples(
  ps,
  site == "Nachusa" &
    treatment %in% c("Grazed", "Wallow", "Exclosure")
)

ps_sd <- subset_samples(ps, site == "Cheyenne River")

# this function uses taxglom to agglomerate the ASVs to genus level, then prunes
# all the observations where the genus ID is NA or unclassified
build_genus <- function(physeq) {
  ps_genus <- tax_glom(physeq, taxrank = "Genus", NArm = FALSE)
  keep <- {
    df <- as.data.frame(tax_table(ps_genus))
    !is.na(df$Genus) & df$Genus != "" & df$Genus != "g__unclassified"
  }
  prune_taxa(keep, ps_genus)
}

ps_genus_nachusa <- build_genus(ps_nachusa)
ps_genus_sd      <- build_genus(ps_sd)

# calls helper function that gets otu table and makes sure it is in correct orientation
otu_nachusa  <- get_counts(ps_nachusa)
meta_nachusa <- data.frame(sample_data(ps_nachusa))

otu_sd       <- get_counts(ps_sd)
meta_sd      <- data.frame(sample_data(ps_sd))

# rarefaction curves ###
# removing any all-zero rows because those are uninterpretable for our purposes
# and cannot be rarefied
otu_nachusa_nz <- otu_nachusa[rowSums(otu_nachusa) > 0, ]

# generating rarefaction curves
rare_list_nachusa <- rarecurve(otu_nachusa_nz, step = 5,
                                      label = FALSE, plot = FALSE)

# this is just to convert the list into a tidy dataframe so we can make a pretty 
# plot with treatment coloring
rare_df_nachusa <- imap_dfr(rare_list_nachusa, function(curve, i) {
  if (length(curve) <= 1) return(NULL)
  depths <- as.integer(gsub("N", "", names(curve)))
  if (any(is.na(depths))) return(NULL)
  sample_name <- rownames(otu_nachusa_nz)[i]
  data.frame(
    sample    = sample_name,
    depth     = depths,
    richness  = as.numeric(curve),
    treatment = meta_nachusa[sample_name, "treatment"]
  )
})

# making and saving said prettier version of plot 
p_nachusa_rare <- ggplot(rare_df_nachusa,
                         aes(depth, richness, group = sample,
                             color = treatment)) +
  geom_line(alpha = 0.7, linewidth = 0.5) +
  geom_vline(xintercept = 500, linetype = "dashed", color = "black", linewidth = 0.7) +
  scale_color_manual(values = trt_cols, name = "Treatment") +
  labs(x = "Read Depth", y = "ASV Richness",
       title = "Nachusa Grasslands, IL — Per sample rarefaction curves") +
  theme_classic()

save_png <- function(filename, plot, width = 6, height = 5, dpi = 300) {
  ggsave(file.path("./output", filename), plot,
         width = width, height = height, dpi = dpi,
         units = "in", bg = "white")
}

save_png("nachusa_fig_rarecurve.png", p_nachusa_rare, width = 6, height = 4)

# repeat above process for Mobridge data
otu_sd_nz <- otu_sd[rowSums(otu_sd) > 0, ]

rare_list_sd <- rarecurve(otu_sd_nz, step = 5,
                                 label = FALSE, plot = FALSE)

rare_df_sd <- imap_dfr(rare_list_sd, function(curve, i) {
  if (length(curve) <= 1) return(NULL)
  depths <- as.integer(gsub("N", "", names(curve)))
  if (any(is.na(depths))) return(NULL)
  samp <- rownames(otu_sd_nz)[i]
  data.frame(
    sample    = samp,
    depth     = depths,
    richness  = as.numeric(curve),
    treatment = meta_sd[samp, "treatment"]
  )
})

p_sd_rare <- ggplot(rare_df_sd,
                    aes(depth, richness, group = sample,
                        color = treatment)) +
  geom_line(alpha = 0.7, linewidth = 0.5) +
  geom_vline(xintercept = 30, linetype = "dashed", color = "black", linewidth = 0.7) +
  scale_color_manual(values = trt_cols, name = "Treatment") +
  labs(x = "Read Depth", y = "ASV Richness",
       title = "Mobridge, SD - Per sample rarefaction curves") +
  theme_classic()

save_png("SD_fig_rarecurve.png", p_sd_rare, width = 6, height = 4)


# to avoid continually subsetting the ps objects by site and agglomerating to genus
# level, we just save all the ps objects 
saveRDS(ps_nachusa,       "./data/physeq_objects/ps_nachusa_clean.RDS")
saveRDS(ps_genus_nachusa, "./data/physeq_objects/ps_genus_nachusa_clean.RDS")
saveRDS(ps_sd,            "./data/physeq_objects/ps_sd_clean.RDS")
saveRDS(ps_genus_sd,      "./data/physeq_objects/ps_genus_sd_clean.RDS")
