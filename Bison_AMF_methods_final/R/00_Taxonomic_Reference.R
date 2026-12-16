library(Biostrings)
library(stringr)
library(tidyverse)
library(mycobank)
library(ShortRead)

set.seed(522)

# paths
maarjam_ssu <- "./taxonomy/maarjam_database_SSU_2021.fasta.gz"
maarjam_ssu_type <- "./taxonomy/maarjam_database_SSU_TYPE_2021.fasta.gz"

# load fasta files
ssu <- readFasta(maarjam_ssu)
ssu_type <- readFasta(maarjam_ssu_type)

# get fasta headers
ssu_headers <- ssu@id %>% as.character()
ssu_type_headers <- ssu_type@id %>% as.character()

# load mycobank database
db <- mycobank::get_mycobank_db()

# ADD TAXONOMY ####
## Pull genera names ####
ssu_genera <- ssu_headers %>% str_split(" ") %>% map_chr(3)
ssu_type_genera <- ssu_type_headers %>% str_split(" ") %>% map_chr(3)

## Pull VTX names ####
ssu_vtx <- ssu_headers %>% str_extract("VTX.*")
ssu_type_vtx <- ssu_type_headers %>% str_extract("VTX.*")

## Extract taxonomic ranks ####
# unique list of genera present in maarjAM
unique_genera <- c(ssu_genera,ssu_type_genera) %>% unique

# mycobank taxonomy retrieval (for all higher ranks)
genera_taxonomy_list <- mycobank::get_mycobank_taxonomy(taxa = unique_genera,db)

## Build lookup table ####
genera_taxonomy_list <- data.frame(genus=names(genera_taxonomy_list),taxonomy=genera_taxonomy_list)

# split string into separate columns
lookup_df <- 
  genera_taxonomy_list %>% 
  separate(taxonomy, into = c("Kingdom","Extra1","Phylum","Extra2","Class","Order","Family")) %>% 
  dplyr::select(-starts_with("Extra"))


# create Eukaryome-style format column
# >k__cf.Fungi;p__unclassified;c__unclassified;o__unclassified;f__unclassified;g__unclassified;s__unclassified
lookup_df <- 
  lookup_df %>% 
  mutate(taxonomy = paste0("k__",Kingdom,";",
                           "p__",Phylum,";",
                           "c__",Class,";",
                           "o__",Order,";",
                           "f__",Family,";"))

## Build new headers ####
ssu_new_headers <- 
  data.frame(genus=ssu_genera) %>% 
  left_join(lookup_df) %>% 
  mutate(new_taxonomy=paste0(taxonomy,"g__",genus,";",
                             "s__",ssu_vtx)) %>% 
  pluck('new_taxonomy')

ssu_type_new_headers <- 
  data.frame(genus=ssu_type_genera) %>% 
  left_join(lookup_df) %>% 
  mutate(new_taxonomy=paste0(taxonomy,"g__",genus,";",
                             "s__",ssu_type_vtx)) %>% 
  pluck('new_taxonomy')


# ADD NEW HEADERS ####
ssu@id <- BStringSet(ssu_new_headers)
ssu_type@id <- BStringSet(ssu_type_new_headers)

# Convert ShortRead objects to DNAStringSet for downstream combining
ssu_dss <- ssu@sread
names(ssu_dss) <- as.character(ssu@id)

ssu_type_dss <- ssu_type@sread
names(ssu_type_dss) <- as.character(ssu_type@id)

mar_seqs <- c(ssu_dss, ssu_type_dss)

# Ensure these match your actual prepped file names
eukaryome_file <- "./taxonomy/Eukaryome_General_SSU_v2.1_reformatted.fasta.gz"

euk_seqs <- readDNAStringSet(eukaryome_file)
euk_headers <- names(euk_seqs)

# Pare down Eukaryome so it is only AMF sequences and select outgroups ###
# Primary Core Targets (Keep 100% from Eukaryome to supplement MaarjAM)
euk_amf_seqs       <- euk_seqs[str_detect(euk_headers, "(?i)glomeromycota")]

# sister taxa
mucoro_seqs    <- euk_seqs[str_detect(euk_headers, "(?i)mucoromycota")]
mortierella_seqs <- euk_seqs[str_detect(euk_headers, "(?i)mortierellomycota")]

# other fungal groups
basidio_seqs   <- euk_seqs[str_detect(euk_headers, "(?i)basidiomycota")]
asco_seqs      <- euk_seqs[str_detect(euk_headers, "(?i)ascomycota")]
chytrid_seqs   <- euk_seqs[str_detect(euk_headers, "(?i)chytridiomycota|blastocladiomycota")]

# non-fungal outgroups
plant_seqs     <- euk_seqs[str_detect(euk_headers, "(?i)viridiplantae|plantae")]
animal_other   <- euk_seqs[str_detect(euk_headers, "(?i)metazoa|animalia")]

# off-target
archaea_seqs  <- euk_seqs[str_detect(euk_headers, "(?i)archaea")]
bacteria_seqs  <- euk_seqs[str_detect(euk_headers, "(?i)bacteria")]
mitochondrion_seqs  <- euk_seqs[str_detect(euk_headers, "(?i)mitochondrion")]
nucleomorph_seqs  <- euk_seqs[str_detect(euk_headers, "(?i)nucleomorph")]
pseudogene_seqs  <- euk_seqs[str_detect(euk_headers, "(?i)pseudogene")]


# from these lists, sample either 500 of the sequences or the whole set if it is smaller
sample_seqs <- function(seqs, size) {
  if (length(seqs) <= size) {
    return(seqs) 
  } else {
    return(seqs[sample(1:length(seqs), size)])
  }
}

basidio_sampled  <- sample_seqs(basidio_seqs, 500)
asco_sampled     <- sample_seqs(asco_seqs, 500)
chytrid_sampled  <- sample_seqs(chytrid_seqs, 500)
plant_sampled    <- sample_seqs(plant_seqs, 500)
animal_sampled   <- sample_seqs(animal_other, 500)
archaea_sampled     <- sample_seqs(archaea_seqs, 500)
bacteria_sampled  <- sample_seqs(bacteria_seqs, 500)
mitochondrion_sampled    <- sample_seqs(mitochondrion_seqs, 500)
nucleomorph_sampled <- sample_seqs(nucleomorph_seqs, 500)
pseudogene_sampled   <- sample_seqs(pseudogene_seqs, 500)


# put all these sequence lists into one hybrid database
hybrid_ref <- c(
  mar_seqs,
  euk_amf_seqs,
  mucoro_seqs,
  mortierella_seqs,
  basidio_sampled,
  asco_sampled, 
  chytrid_sampled,
  plant_sampled, 
  animal_sampled, 
  archaea_sampled,
  bacteria_sampled,
  mitochondrion_sampled,
  nucleomorph_sampled,
  pseudogene_sampled
)

# Deduplicate and write the reference to file
hybrid_ref <- unique(hybrid_ref)

writeXStringSet(hybrid_ref, filepath = "./taxonomy/hybrid_maarjam_eukaryome.fasta")


cat("MaarjAM seqs:", length(mar_seqs), "\n")
cat("Eukaryome supplementary AMF seqs:", length(euk_amf_seqs), "\n")
cat("Basidiomycota  seqs:", length(basidio_sampled), "\n")
cat("Ascomycota seqs:", length(asco_sampled), "\n")
cat("Mucoromycota seqs:", length(mucoro_seqs), "\n")
cat("Mortierellomycota seqs:", length(mortierella_seqs), "\n")
cat("Chytrid seqs:", length(chytrid_sampled), "\n")
cat("Plant seqs:", length(plant_sampled), "\n")
cat("Animal seqs:", length(animal_sampled), "\n")
cat("Archaea seqs:", length(archaea_sampled), "\n")
cat("Bacteria seqs:", length(bacteria_sampled), "\n")
cat("Mitochondrion seqs:", length(mitochondrion_sampled), "\n")
cat("Nucleomorph seqs:", length(nucleomorph_sampled), "\n")
cat("Pseudogene seqs:", length(pseudogene_sampled), "\n")
cat("Total reference rows:", length(hybrid_ref), "\n")

