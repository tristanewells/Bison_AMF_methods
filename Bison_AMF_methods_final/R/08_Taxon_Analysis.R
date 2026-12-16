library(phyloseq)
library(tidyverse)
library(gt)
library(dplyr)

source("./R/functions.R")

ps <- readRDS("./data/physeq_objects/ps_glom.RDS")

ps_nachusa <- subset_samples(
  ps,
  site == "Nachusa" &
    treatment %in% c("Exclosure", "Grazed", "Wallow"))

ps_sd <- subset_samples(
  ps,
  site == "Cheyenne River")

ps_dispersal <- subset_samples(
  ps,
  treatment %in% c("Dung", "Fur"))

nachusa_tbl <- make_genus_table(
  ps_nachusa,
  title = "Nachusa Grasslands, IL",
  treatment_order = c("Exclosure", "Grazed", "Wallow"))

sd_tbl <- make_genus_table(
  ps_sd,
  title = "Mobridge, SD",
  treatment_order = c("Exclosure", "Grazed", "Wallow"))

dispersal_tbl <- make_genus_table(
  ps_dispersal,
  title = "Dung and Fur",
  treatment_order = c("Dung", "Fur"))

nachusa_tbl
sd_tbl
dispersal_tbl