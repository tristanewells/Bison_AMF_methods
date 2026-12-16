# palettes ####
pal <- list(
  pal.earthtones = c("#4E6172","#D57500","#8F3B1B","#404F24","#613318","#668D3C"),
  pal.okabe = c("#000000","#E69F00","#56B4E9","#009E73","#F0E442","#0072B2","#D55E00","#CC79A7")
)

# %ni% ####
# "not in" logical expression
'%ni%' <- Negate('%in%')


# ra() ####
# relative abundance transformation
ra <- function(x){x/sum(x)}

# EE() ####
# calculate expected errors in a sequence from a vector of quality scores
EE <- function(qual.scores){
  sum(10^(-qual.scores/10))
}


# remove_primers() ####
# Function to remove primers from raw amplicon files

remove_primers <- function(metadata, # metadata object for multi-seq-run samples; must contain "run" column and fwd/rev filepath columns
                           amplicon.colname = "amplicon", # column name that contains the amplicon info for each sample
                           amplicon = "SSU", # which amplicon from the run are you processing (ITS, SSU, LSU, etc)?
                           sampleid.colname = "library_id", # column name in metadata containing unique sample identifier
                           fwd.fp.colname = "fwd_filepath", # name of column in metadata indicating fwd filepath to raw data
                           rev.fp.colname = "rev_filepath",
                           fwd_pattern="_R1_",
                           rev_pattern="_R2_",
                           fwd_primer="CAGCCGCGGTAATTCCAGCT",
                           rev_primer="GAACCCAAACACTTTGGTTTCC",
                           multithread=parallel::detectCores()-1){
  
  library(tidyverse); packageVersion("tidyverse")
  library(dada2); packageVersion("dada2")
  library(purrr); packageVersion("purrr")
  library(Biostrings); packageVersion("Biostrings")
  library(ShortRead); packageVersion("ShortRead")
  library(parallel); packageVersion("parallel")
  
  # tests
  if(all(is.na(metadata[[fwd.fp.colname]]))){
    stop("Fwd filepath column has no filenames in it.")
  }
  
  # File parsing
  
  # subset metadata to just that amplicon and get fwd and rev file paths
  x <- metadata[metadata[[amplicon.colname]] == amplicon & !is.na(metadata[[fwd.fp.colname]]),]
  # x <- metadata2[metadata2[[amplicon.colname]] == amplicon & !is.na(metadata2[[fwd.fp.colname]]),]
  fnFs <- x[[fwd.fp.colname]]
  fnRs <- x[[rev.fp.colname]]
  
  FWD <- fwd_primer # Sequence of FWD primer
  REV <- rev_primer  # Sequence of REV primer
  
  allOrients <- function(primer) {
    # Create all orientations of the input sequence
    require(Biostrings)
    dna <- DNAString(primer)  # The Biostrings works w/ DNAString objects rather than character vectors
    orients <- c(Forward = dna, Complement = complement(dna), Reverse = reverse(dna), 
                 RevComp = reverseComplement(dna))
    return(sapply(orients, toString))  # Convert back to character vector
  }
  FWD.orients <- allOrients(FWD)
  REV.orients <- allOrients(REV)
  
  # Prefilter to remove reads with ambiguous (N) bases ####
  
  # build new directory names
  filtN_paths <- dirname(fnFs)
  filtN_paths <- filtN_paths[!is.na(filtN_paths)]
  filtN_paths <- file.path(filtN_paths,"filtN")
  
  # get sample_names
  sample_names <- x[[sampleid.colname]]
  # make output file paths
  fnFs.filtN <- file.path(filtN_paths, paste0(sample_names,"_filtN_fwd.fastq.gz")) # Put N-filterd files in filtN/ subdirectory
  fnRs.filtN <- file.path(filtN_paths, paste0(sample_names,"_filtN_rev.fastq.gz"))
  
  # create directories, if needed
  # create new directories as needed
  for(i in unique(filtN_paths)){
    if(!file_test("-d", i)){dir.create(i)}
  }
  
  dir.name <- dirname(fnFs) %>% unique
  
  # Check for missing files and remove them from fnFs, fnFs.filtN, fnRs, and fnRs.filtN
  extant_files <- file.exists(fnFs) & file.exists(fnRs)
  fnFs <- fnFs[extant_files]
  fnRs <- fnRs[extant_files]
  fnFs.filtN <- fnFs.filtN[extant_files]
  fnRs.filtN <- fnRs.filtN[extant_files]
  # c(fnFs,fnRs,fnFs.filtN,fnRs.filtN)[which(duplicated(c(fnFs,fnRs,fnFs.filtN,fnRs.filtN)))]
  # Remove reads with any Ns
  
  # only run this if the output files don't exist already from a previous pass through
  fnFs <- fnFs[!file.exists(fnFs.filtN)]; fnFs.filtN <- fnFs.filtN[!file.exists(fnFs.filtN)]
  fnRs <- fnRs[!file.exists(fnRs.filtN)]; fnRs.filtN <- fnRs.filtN[!file.exists(fnRs.filtN)]
  
  if(all(length(fnFs) > 0 & length(fnRs) > 0 & length(fnFs.filtN) > 0 & length(fnRs.filtN) > 0)){
    filterAndTrim(fnFs, fnFs.filtN, fnRs, fnRs.filtN, 
                  maxN = 0, truncQ = 0,
                  multithread = ifelse(multithread>1,TRUE,FALSE)) # on Windows, set multithread = FALSE
  }
  
  print('primer hits')
  
  primerHits <- function(primer, fn) {
    # Counts number of reads in which the primer is found
    nhits <- vcountPattern(primer, sread(readFastq(fn)), fixed = FALSE)
    return(sum(nhits > 0))
  }
  
  print('now running rbind')
  
  # Check orientations on the first available sample profile
  if(length(fnFs.filtN) > 0 && file.exists(fnFs.filtN[[3]])) {
    orientation_matrix <- rbind(
      FWD.ForwardReads = sapply(FWD.orients, primerHits, fn = fnFs.filtN[[3]]), 
      FWD.ReverseReads = sapply(FWD.orients, primerHits, fn = fnRs.filtN[[3]]), 
      REV.ForwardReads = sapply(REV.orients, primerHits, fn = fnFs.filtN[[3]]), 
      REV.ReverseReads = sapply(REV.orients, primerHits, fn = fnRs.filtN[[3]])
    )
    print(orientation_matrix)
  } else {
    warning("Could not execute primer search check: raw file path targets missing or unreadable.")
  }
  
  
  # build cutadapt file structure
  path.cut <- file.path(dir.name,"cutadapt")
  # create directories as needed
  for(i in unique(path.cut)){
    if(!dir.exists(i)) dir.create(i)
  }
  
  # build file names for cutadapt output
  fnFs.cut <- file.path(path.cut, paste0(sample_names,"_cutadapt_fwd.fastq.gz"))
  fnRs.cut <- file.path(path.cut, paste0(sample_names,"_cutadapt_rev.fastq.gz"))
  file.exists(fnFs.cut)
  file.info(fnFs.cut)
  FWD.RC <- dada2:::rc(FWD)
  REV.RC <- dada2:::rc(REV)
  # Trim FWD and the reverse-complement of REV off of R1 (forward reads)
  R1.flags <- paste("-g", FWD, "-a", REV.RC) 
  # Trim REV and the reverse-complement of FWD off of R2 (reverse reads)
  R2.flags <- paste("-G", REV, "-A", FWD.RC) 
  
  # Run Cutadapt
  file.exists(fnFs.cut)
  for(i in seq_along(fnFs.cut)) {
    if(!file.exists(fnFs.cut[i])){
      
      args = c(R1.flags,
               R2.flags,
               "-n", 2,
               "--minimum-length 100",
               "--cores 0",
               "-o", fnFs.cut[i],
               "-p", fnRs.cut[i],
               fnFs.filtN[i],
               fnRs.filtN[i])
      
      y <- paste("cutadapt",paste(args,collapse = " "),collapse = " ")
      sink(paste("./R/cutadapt_commands_",amplicon,".sh",sep=""),append = TRUE)
      cat(y,"\n")
      sink(NULL)
      
      system2("cutadapt", args = args)
      
      
    } else {next}
    
  }
  
}


# build_asv_table() ####
# function to run dada2 pipeline on trimmed amplicon reads
# error profiling and correction should be done by sequencing run
# this function will run dada2 on files from a single sequencing run, given a metadata sheet that has samples from multiple runs

build_asv_table <- function(metadata, # metadata object for multi-seq-run samples; must contain "run" column and fwd/rev filepath columns
                            run.id.colname = "run_id", # name of column in metadata indicating which sequencing run a sample comes from
                            run.id, # the run ID to perform function on, from the run.id.colname column. Enter as a character, e.g., "1"
                            amplicon.colname = "amplicon", # column name that contains the amplicon info for each sample
                            amplicon = "SSU", # which amplicon from the run are you processing (ITS, SSU, LSU, etc)?
                            sampleid.colname = "library_id", # column name in metadata containing unique sample identifier
                            fwd.fp.colname = "fwd_filepath", # name of column in metadata indicating fwd filepath to trimmed data (e.g., cutadapt)
                            rev.fp.colname = "rev_filepath", # name of column in metadata indicating rev filepath to trimmed data (e.g., cutadapt)
                            fwd.pattern = "_R1_", # pattern in filepath column indicating fwd reads (to be safe)
                            rev.pattern = "_R2_", # pattern in filepath column indicating rev reads (to be safe),
                            maxEE = c(2,5), # max expected errors for filtration step of dada2 (for single-end cases like ITS, will default to maxEE=2),
                            truncLen = c(269,256), # truncation length, all reads shorter than this will be removed and those longer are truncated from 3' side
                            trim.right = NA, # amount to trim off of 3' end after quality truncation
                            truncQ = 2, # special value denoting "end of good quality sequence"
                            rm.phix = TRUE, # remove phiX sequences?
                            compress = TRUE, # gzip compression of output?
                            multithread = (parallel::detectCores() -1), # how many cores to use? Set to FALSE on windows
                            single.end = FALSE, # use only forward reads and skip rev reads and merging (e.g., for ITS data)?
                            filtered.dir = "filtered", # name of output directory for all QC filtered reads. will be created if not extant. subdirectory of trimmed filepath
                            asv.table.dir = "./ASV_Tables", # path to directory where final ASV table will be saved
                            random.seed = 123){
  
  # tests
  stopifnot("data.frame" %in% class(metadata))
  if(is.null(metadata[[run.id.colname]])){stop("run.id.colname is empty or not found in metadata.")}
  if(class(run.id) != 'character'){stop("run.id must be a character vector of length 1.")}
  if(class(fwd.fp.colname) != 'character'){stop("fwd.fp.colname must be a character vector of length 1, matching the column name in metadata.")}
  if (!single.end && !is.character(rev.fp.colname)) stop("rev.fp.colname must be a column name")
  
  if(single.end){
    paired <- FALSE
    maxEE <- maxEE[1]
  } else {
    paired <- TRUE
    maxEE <- maxEE
  }
  set.seed(random.seed)
  
  # subset to sequencing run and only rows with file names
  metadata <- 
    metadata[as.character(metadata[[run.id.colname]]) == as.character(run.id) & 
               !is.na(metadata[[fwd.fp.colname]]) & metadata[[amplicon.colname]] == amplicon,]
  
  # parse filepaths and sample names
  fns <- metadata[[fwd.fp.colname]]
  if(paired){rns <- metadata[[rev.fp.colname]]}
  
  sample_names <- metadata[[sampleid.colname]]
  names(fns) <- sample_names
  if(paired){names(rns) <- sample_names}
  
  filtered_paths <- file.path(dirname(fns),filtered.dir)
  
  filts_f <- file.path(filtered_paths,paste0(sample_names,"_filtered_fwd.fastq.gz"))
  names(filts_f) <- sample_names
  if(paired){
    filts_r <- file.path(filtered_paths,paste0(sample_names,"_filtered_rev.fastq.gz"))
    names(filts_r) <- sample_names
  }
  
  
  # create new directories as needed
  for(i in unique(filtered_paths)){
    if(!file_test("-d", i)){dir.create(i)}
  }
  
  fns %>% length; filts_f %>% length
  if(paired){rns %>% length; filts_r %>% length}
  #fns %>% length; filts_f %>% length;rns %>% length; filts_r %>% length
  
  # filter and trim
  if(paired){
    out <- filterAndTrim(fns, filts_f, rns, filts_r, 
                         maxN=0, 
                         maxEE=maxEE, 
                         truncQ=truncQ,
                         truncLen = truncLen,
                         trimRight = ifelse(any(is.na(trim.right)),0,trim.right),
                         rm.phix=rm.phix, 
                         compress=compress,
                         multithread=multithread)
  } else {
    out <- filterAndTrim(fns, filts_f,
                         maxN=0,
                         maxEE=maxEE[1],
                         truncLen = truncLen[1],
                         truncQ=truncQ,
                         trimRight = ifelse(any(is.na(trim.right)),0,trim.right[1]),
                         rm.phix=rm.phix,
                         compress=compress,
                         multithread=multithread)
  }
  
  # In case some samples may have had zero reads pass QC, reassign filts
  # for each unique filtered path, go in, find all files, stick them together in one big vector,
  # then sort them to match the metadata sheet by finding any missing and removing those from the filts_f filts_r and samplenames
  
  if(paired){
    new_filts_f <- c()
    new_filts_r <- c()
    for(i in unique(filtered_paths)){
      x <- list.files(i,full.names = TRUE,pattern = "_filtered_fwd.fastq.gz")  
      y <- list.files(i,full.names = TRUE,pattern = "_filtered_rev.fastq.gz")  
      new_filts_f <- c(new_filts_f,x)
      new_filts_r <- c(new_filts_r,y)
    }
  } else {
    new_filts_f <- c()
    # new_filts_r <- c()
    for(i in unique(filtered_paths)){
      x <- list.files(i,full.names = TRUE,pattern = "_filtered_fwd.fastq.gz")  
      # y <- list.files(i,full.names = TRUE,pattern = "_filtered_rev.fastq.gz")  
      new_filts_f <- c(new_filts_f,x)
      # new_filts_r <- c(new_filts_r,x)
    }
  }
  
  
  # find any missing and pull them out
  keep <- filts_f %in% new_filts_f          
  filts_f <- filts_f[keep]; if (paired) filts_r <- filts_r[keep]
  metadata <- metadata[keep, ]
  
  # make metadata match files that made it through all previous steps!
  metadata <- metadata[which((filts_f %in% new_filts_f)),]
  
  binnedErr <- makeBinnedQualErrfun(c(9,20,34))
  # learn errors
  errF <- learnErrors(filts_f, errorEstimationFunction = binnedErr, multithread=ifelse(multithread>1,TRUE,FALSE), 
                      MAX_CONSIST = 10,verbose = 1,
                      randomize = TRUE) # set multithread = FALSE on Windows
  errF_out <- paste0("Run_",as.character(run.id),"_",amplicon,"_err_Fwd.RDS")
  saveRDS(errF,file.path(asv.table.dir,errF_out))
  
  
  if(paired){
    errR <- learnErrors(filts_r, errorEstimationFunction = binnedErr, multithread=ifelse(multithread>1,TRUE,FALSE), 
                        MAX_CONSIST = 10,verbose = 1,
                        randomize = TRUE) # set multithread = FALSE on Windows
    errR_out <- paste0("Run_",as.character(run.id),"_",amplicon,"_err_Rev.RDS")
    saveRDS(errR,file.path(asv.table.dir,errR_out))
  }
  
  
  # dereplication
  derepF <- derepFastq(filts_f, verbose=TRUE)
  saveRDS(derepF,file.path(asv.table.dir,paste0("Run_",as.character(run.id),"_",amplicon,"_derep_Fwd.RDS")))
  if(paired){
    derepR <- derepFastq(filts_r, verbose=TRUE)
    saveRDS(derepR,file.path(asv.table.dir,paste0("Run_",as.character(run.id),"_",amplicon,"_derep_Rev.RDS")))
  }
  
  
  # SAMPLE INFERRENCE ####
  dadaFs <- dada(derepF, err=errF, multithread=ifelse(multithread>1,TRUE,FALSE), 
                 selfConsist = FALSE, verbose=TRUE, pool = "pseudo") # set multithread = FALSE on Windows
  saveRDS(dadaFs,file.path(asv.table.dir,paste0("Run_",as.character(run.id),"_",amplicon,"_dada_Fwd.RDS")))
  
  if(paired){
    dadaRs <- dada(derepR, err=errR, multithread=ifelse(multithread>1,TRUE,FALSE), 
                   selfConsist = FALSE, verbose=TRUE, pool = "pseudo") # set multithread = FALSE on Windows
    saveRDS(dadaRs,file.path(asv.table.dir,paste0("Run_",as.character(run.id),"_",amplicon,"_dada_Rev.RDS")))
  }
  
  
  # MERGE FWD and REV READS ####
  if(paired){
    mergers <- mergePairs(dadaFs, derepF, dadaRs, derepR)
  } 
  
  # MAKE SEQUENCE TABLE ####
  if(paired){
    seqtab <- makeSequenceTable(mergers)
  } else {
    seqtab <- makeSequenceTable(dadaFs)
  }
  
  
  # REMOVE CHIMERAS ####
  seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=ifelse(multithread>1,TRUE,FALSE), verbose=TRUE)
  
  # TRACK READS ####
  getN <- function(x) sum(getUniques(x))
  
  if(paired){
    track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))
    colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
    rownames(track) <- sample_names
  } else {
    track <- cbind(out, sapply(dadaFs, getN), rowSums(seqtab.nochim))
    colnames(track) <- c("input", "filtered", "denoisedF", "nonchim")
    rownames(track) <- sample_names
  }
  
  # make name for read tracking output
  track.out <- paste0(asv.table.dir,"Run_",as.character(run.id),"_",amplicon,"trackreads.RDS")
  # export tracking results
  saveRDS(track,track.out)
  
  
  # REMOVE CONTAMINANTS ####
  
  # find negative control samples, if any
  metadata[["control"]] <- metadata[["sample_type"]] == "neg_control"
  
  
  # only run if there are negative control(s) that have at least some reads
  if(any(metadata[["control"]]) & sum(seqtab.nochim[metadata[["control"]],]) > 0){
    # Find and remove contaminants
    contams = decontam::isContaminant(seqtab.nochim, neg = metadata$control, normalize = TRUE)
    
    # remove contaminant sequences and control samples from both tables, respectively ####
    seqtab.nochim = seqtab.nochim[,(which(contams$contaminant != TRUE))]
    seqtab.nochim = seqtab.nochim[!metadata$control,]
    print(paste0(sum(contams$contaminant)," likely contaminants were removed from the ASV table of Run ",as.character(run.id),"."))
  }
  
  # make output name for ASV table
  asv_out <- paste0(asv.table.dir,"/Run_",as.character(run.id),"_",amplicon,"_ASV_Table.RDS")
  
  saveRDS(seqtab.nochim,asv_out)
  
}



# assign_taxonomy_to_asv_table()
# function to assign taxonomy to an asv table from the dada2 pipeline
# inputs: asv table | path-to-database | 

assign_taxonomy_to_asv_table <- function(asv.table, # asv table object name
                                         tax.database, # path to taxonomic database (fasta)
                                         multithread=(parallel::detectCores()-1), # set to FALSE on Windows
                                         random.seed=123,
                                         try.rc = TRUE, # attempt revComplement assignments as well
                                         min.boot=50 # bootstrap of 50% recommended for seqs shorter than 250nt
){
  
  set.seed(random.seed)
  
  x <- assignTaxonomy(seqs = asv.table,
                      refFasta = tax.database,
                      minBoot = min.boot,
                      tryRC = try.rc,
                      outputBootstraps = FALSE,
                      multithread = multithread,
                      verbose = FALSE)
  
  return(x)
  
}



# clean_ps_taxonomy() ####
# get rid of the annoying "k__" stuff at the beginning of taxonomy assignments for each tax level
# these are usually only an issue with fungal assignments (e.g., UNITE format)

clean_ps_taxonomy <- function(physeq,
                              n.ranks=7 # number of taxonomic ranks in physeq object
){
  
  # get rank names
  ranks <- rank_names(physeq)
  prefix <- str_sub(ranks,end=1) %>% str_to_lower() %>% paste0("__")
  
  x <- tax_table(physeq)@.Data
  
  for(i in seq_along(ranks)){
    x[,i] <- x[,i] %>% str_remove(prefix[i]) %>% str_remove("\\(([^)]*)\\)")
  }
  
  out <- phyloseq(otu_table(physeq,taxa_are_rows = FALSE),
                  tax_table(x),
                  sample_data(physeq))
  
  return(out)
}


# makes sure the otu table object is correctly oriented and in presence-absence
get_pa <- function(physeq) {
  m <- as(otu_table(physeq), "matrix")
  if (taxa_are_rows(physeq)) m <- t(m)
  decostand(m, "pa")
}

# makes sure the otu table object is correctly oriented 
get_counts <- function(physeq) {
  m <- as(otu_table(physeq), "matrix")
  if (taxa_are_rows(physeq)) m <- t(m)
  m
}

plot_richness <- function(data, response, ylab, tukey) {
  letters_df <- multcomp::cld(tukey$emmeans, adjust = "tukey",
                              Letters = letters, reversed = TRUE) |>
    as.data.frame() |>
    mutate(.group = trimws(.group)) |>
    dplyr::select(treatment, .group)
  
  label_df <- data |>
    group_by(treatment) |>
    summarise(label_y = max(.data[[response]], na.rm = TRUE),
              .groups = "drop") |>
    left_join(letters_df, by = "treatment")
  
  ggplot(data, aes(treatment, .data[[response]], fill = treatment)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.8, width = 0.6) +
    geom_jitter(width = 0.15, size = 2, alpha = 0.5) +
    geom_text(data = label_df,
              aes(x = treatment, y = label_y, label = .group),
              vjust = -0.7, size = 4, inherit.aes = FALSE) +
    scale_fill_manual(values = cols) +
    labs(x = NULL, y = ylab) +
    theme_classic() +
    theme(legend.position = "none")
}

run_beta <- function(count_mat, meta, rarefy_depth = NULL, n_rarefy = 1000,
                     blocks = "subsite", n_perm = 1000, p_adjust = "bonferroni",
                     seed = 178) {
  
  set.seed(seed)   # one seed covers the subsampling, NMDS and permutations
  
  # 1. Keep samples with data (or with enough reads to rarefy if it's the rarefaction analysis)
  count_mat <- as.matrix(count_mat)
  min_reads <- if (is.null(rarefy_depth)) 1 else rarefy_depth
  keep <- rowSums(count_mat) >= min_reads
  if (any(!keep)) message(sum(!keep), " sample(s) removed (< ", min_reads, " reads): ",
                          paste(rownames(count_mat)[!keep], collapse = ", "))
  count_mat <- count_mat[keep, , drop = FALSE]
  meta <- meta[rownames(count_mat), , drop = FALSE]
  if (!is.null(blocks) && !blocks %in% colnames(meta)) stop("blocks column not found in meta")
  
  # 2. Sørensen distances: total, turnover (beta.sim) and nestedness (beta.sne) 
  if (is.null(rarefy_depth)) {
    bp <- betapart::beta.pair((count_mat > 0) * 1, index.family = "sorensen")
  } else {
    # rarefy, convert to presence/absence, compute distances; average over n_rarefy draws
    sim <- sne <- sor <- 0
    for (i in seq_len(n_rarefy)) {
      d <- betapart::beta.pair((vegan::rrarefy(count_mat, rarefy_depth) > 0) * 1,
                               index.family = "sorensen")
      sim <- sim + as.matrix(d$beta.sim)
      sne <- sne + as.matrix(d$beta.sne)
      sor <- sor + as.matrix(d$beta.sor)
    }
    bp <- list(beta.sim = as.dist(sim / n_rarefy),
               beta.sne = as.dist(sne / n_rarefy),
               beta.sor = as.dist(sor / n_rarefy))
  }
  dist_mat <- bp$beta.sor   # total Sørensen = binary Bray-Curtis
  
  # 3. Ordination and dispersion -------------------------------------------------------
  nmds <- metaMDS(dist_mat, k = 2, trymax = 100, trace = FALSE)
  disp <- betadisper(dist_mat, meta$treatment)
  
  # 4. Tests -------------------------------------------------------------------------
  blk  <- if (is.null(blocks)) NULL else meta[[blocks]]
  perm <- permute::how(nperm = n_perm, blocks = blk)   # blk = NULL -> unrestricted
  
  perm_trt <- adonis2(dist_mat ~ treatment, data = meta, by = "margin", permutations = perm)
  
  # Turnover and nestedness components tests
  perm_turnover   <- adonis2(bp$beta.sim ~ treatment, data = meta, by = "margin",
                             permutations = perm, sqrt.dist = TRUE)
  perm_nestedness <- adonis2(bp$beta.sne ~ treatment, data = meta, by = "margin",
                             permutations = perm, sqrt.dist = TRUE)
  
  beta_decomp <- data.frame(
    component = c("Turnover (Simpson)", "Nestedness"),
    R2 = c(perm_turnover$R2[1], perm_nestedness$R2[1]),
    p_value = c(perm_turnover$`Pr(>F)`[1], perm_nestedness$`Pr(>F)`[1])
  )
  
  # Pairwise PERMANOVA between treatments, using the same permutation scheme as above
  # (restricted within `blocks`, or unrestricted if blocks = NULL); we adjust p-values 
  # p.adjust(). 
  dist_full <- as.matrix(dist_mat)
  trt_pairs <- combn(levels(droplevels(meta$treatment)), 2, simplify = FALSE)
  pairwise  <- do.call(rbind, lapply(trt_pairs, function(pr) {
    idx <- meta$treatment %in% pr
    m   <- droplevels(meta[idx, , drop = FALSE])
    d   <- as.dist(dist_full[idx, idx])
    blk_pr <- if (is.null(blocks)) NULL else m[[blocks]]
    fit <- adonis2(d ~ treatment, data = m, by = "margin",
                   permutations = permute::how(nperm = n_perm, blocks = blk_pr))
    data.frame(contrast = paste(pr, collapse = " vs "),
               Df = fit$Df[1], F = fit$F[1], R2 = fit$R2[1], p = fit$`Pr(>F)`[1])
  }))
  pairwise$p_adj <- p.adjust(pairwise$p, method = p_adjust)
  
  # 5. NMDS figure, legend will be ugly from this, but that is so I can easily adjust 
  # for text
  site_scores <- as.data.frame(scores(nmds, display = "sites")) |>
    setNames(c("NMDS1", "NMDS2")) |>
    mutate(treatment = meta$treatment)
  centroids <- site_scores |>
    group_by(treatment) |>
    summarise(c1 = mean(NMDS1), c2 = mean(NMDS2), .groups = "drop")
  
  p <- ggplot(left_join(site_scores, centroids, by = "treatment"),
              aes(NMDS1, NMDS2, color = treatment)) +
    geom_segment(aes(xend = c1, yend = c2), alpha = 0.4, linewidth = 0.5) +
    geom_point(size = 1) +
    geom_point(data = centroids, aes(x = c1, y = c2),
               size = 2, shape = 21, fill = "white", stroke = 1.5) +
    scale_color_manual(values = cols, name = "Treatment") +
    annotate("text", x = -Inf, y = Inf, label = sprintf("Stress = %.3f", nmds$stress),
             hjust = -0.1, vjust = 1.5, size = 3) +
    theme_classic()
  
  list(plot = p,
       nmds = nmds, nmds_stress = nmds$stress,
       permanova = perm_trt, pairwise = pairwise,
       dispersion = anova(disp), beta_decomp = beta_decomp)
}

make_genus_table <- function(ps_obj, title, treatment_order = NULL) {
  
  ps_obj <- subset_taxa(
    ps_obj,
    !is.na(Genus) &
      Genus != "NA" &
      Genus != "g__unclassified"
  )
  
  ps_genus <- tax_glom(ps_obj, taxrank = "Genus")
  
  genus_counts <- psmelt(ps_genus) %>%
    as.data.frame() %>%
    dplyr::select(Genus, treatment, library_id, Abundance) %>%
    dplyr::filter(Abundance > 0) %>%
    dplyr::distinct(Genus, treatment, library_id) %>%
    dplyr::count(Genus, treatment, name = "Sample_Count") %>%
    tidyr::pivot_wider(
      names_from = treatment,
      values_from = Sample_Count,
      values_fill = 0
    ) %>%
    dplyr::mutate(Genus = stringr::str_remove(Genus, "^g__"))
  
  if (!is.null(treatment_order)) {
    genus_counts <- genus_counts %>%
      dplyr::select(dplyr::any_of(c("Genus", treatment_order)))
  }
  
  genus_counts %>%
    gt() %>%
    tab_header(
      title = title,
      subtitle = "Number of samples each genus appears in per treatment"
    ) %>%
    fmt_number(
      columns = where(is.numeric),
      decimals = 0
    ) %>%
    tab_style(
      style = cell_text(style = "italic"),
      locations = cells_body(columns = Genus)
    ) %>%
    tab_options(
      table.font.size = 12,
      heading.title.font.size = 14,
      heading.subtitle.font.size = 12
    )
}

save_png <- function(filename, plot, width = FIG_W, height = FIG_H,
                     dpi = FIG_DPI) {
  ggsave(file.path("./output", filename), plot,
         width = width, height = height, dpi = dpi,
         units = "in", bg = "white")
}

