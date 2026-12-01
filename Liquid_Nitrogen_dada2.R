# SCRIPT 1: DADA2 PIPELINE & PHYLOSEQ OBJECT CREATION
# ==============================================================================

cat("Working directory:", getwd(), "\n\n")
setwd("H:/My Drive/Classes/Cure Lab Fall 2026/dataset/by_groups/Liquid_Nitrogen")


# ==============================================================================
# STEP 1: LOAD LIBRARIES & INITIALIZE CACHING
# ==============================================================================
library(tidyverse) 
library(dada2)     
library(phyloseq)  
library(picante)   
library(DECIPHER)  
library(phangorn)  

# Create cache directory so computationally heavy steps only run ONCE:
LN_cache_dir <- "LN_cache"
if (!dir.exists(LN_cache_dir)) dir.create(LN_cache_dir)

LN_run_or_load <- function(file_name, expr) {
  cache_path <- file.path(LN_cache_dir, file_name)
  if (file.exists(cache_path)) {
    cat("[CACHE HIT] Loading:", cache_path, "\n")
    return(readRDS(cache_path))
  } else {
    cat("[COMPUTING] Running:", file_name, "...\n")
    res <- eval.parent(substitute(expr))
    saveRDS(res, cache_path)
    return(res)
  }
}


# ==============================================================================
# STEP 2: LOAD METADATA & LOCATE FASTQ FILES
# ==============================================================================
LN_metadata <- read.csv("sample.metadata.csv", sep = "\t", stringsAsFactors = FALSE)
if (ncol(LN_metadata) == 1) {
  LN_metadata <- read.csv("sample.metadata.csv", sep = ",", stringsAsFactors = FALSE)
}

names(LN_metadata) <- trimws(names(LN_metadata))
treat_col <- names(LN_metadata)[tolower(names(LN_metadata)) == "treatment"][1]
id_col    <- names(LN_metadata)[tolower(names(LN_metadata)) %in% c("sample_id", "sampleid")][1]

if (is.na(treat_col) || is.na(id_col)) {
  stop("Metadata must contain 'Treatment' and 'sample_id' (or 'sampleid') columns.")
}

LN_metadata$Treatment <- trimws(as.character(LN_metadata[[treat_col]]))
LN_metadata$raw_id    <- trimws(as.character(LN_metadata[[id_col]]))

LN_data_path <- "data"
LN_fnFs <- sort(list.files(LN_data_path, pattern = "_R1.fastq.gz", full.names = TRUE))
LN_fnRs <- sort(list.files(LN_data_path, pattern = "_R2.fastq.gz", full.names = TRUE))

if (length(LN_fnFs) == 0 || length(LN_fnRs) == 0) {
  stop("No FASTQ files found in '", LN_data_path, "'.")
}

LN_sample.names <- sapply(strsplit(basename(LN_fnFs), "_R1"), `[`, 1)

if (all(grepl("^[0-9]+$", LN_metadata$raw_id))) {
  prefix <- sub("_[0-9]+V4V4$", "", LN_sample.names[1])
  LN_metadata$sample_id <- paste0(prefix, "_", LN_metadata$raw_id, "V4V4")
} else {
  LN_metadata$sample_id <- LN_metadata$raw_id
}

LN_metadata <- LN_metadata %>% column_to_rownames(var = "sample_id")
LN_sample_data_obj <- sample_data(LN_metadata)


# ==============================================================================
# STEP 3: DADA2 PIPELINE
# ==============================================================================
LN_filtFs <- file.path(LN_data_path, "LN_filtered", paste0(LN_sample.names, "_F_filt.fastq.gz"))
LN_filtRs <- file.path(LN_data_path, "LN_filtered", paste0(LN_sample.names, "_R_filt.fastq.gz"))
names(LN_filtFs) <- LN_sample.names
names(LN_filtRs) <- LN_sample.names

LN_out <- LN_run_or_load("LN_out.rds", {
  filterAndTrim(
    LN_fnFs, LN_filtFs, LN_fnRs, LN_filtRs,
    truncLen = c(240, 160), maxN = 0, maxEE = c(2, 2), truncQ = 2, rm.phix = TRUE,
    compress = TRUE, multithread = TRUE
  )
})

LN_exists <- file.exists(LN_filtFs) & file.exists(LN_filtRs)
LN_filtFs <- LN_filtFs[LN_exists]
LN_filtRs <- LN_filtRs[LN_exists]

LN_errF <- LN_run_or_load("LN_errF.rds", {
  learnErrors(LN_filtFs, nbases = 1e7, multithread = FALSE, verbose = TRUE)
})

LN_errR <- LN_run_or_load("LN_errR.rds", {
  learnErrors(LN_filtRs, nbases = 1e7, multithread = FALSE, verbose = TRUE)
})

LN_seqtab.nochim <- LN_run_or_load("LN_seqtab_nochim.rds", {
  LN_dadaFs  <- dada(LN_filtFs, err = LN_errF, pool = FALSE, multithread = FALSE)
  LN_dadaRs  <- dada(LN_filtRs, err = LN_errR, pool = FALSE, multithread = FALSE)
  LN_mergers <- mergePairs(LN_dadaFs, LN_filtFs, LN_dadaRs, LN_filtRs, verbose = TRUE)
  LN_seqtab  <- makeSequenceTable(LN_mergers)
  removeBimeraDenovo(LN_seqtab, method = "consensus", multithread = FALSE, verbose = TRUE)
})

LN_silva_ref <- "../../silva_nr99_v138.1_train_set.fa.gz"
if (!file.exists(LN_silva_ref)) {
  cat("Downloading SILVA v138.1 training database...\n")
  options(timeout = 600)
  download.file(
    url = "https://zenodo.org/record/4587955/files/silva_nr99_v138.1_train_set.fa.gz?download=1",
    destfile = LN_silva_ref, mode = "wb"
  )
}

LN_taxa <- LN_run_or_load("LN_taxa.rds", {
  assignTaxonomy(LN_seqtab.nochim, LN_silva_ref, tryRC = FALSE, multithread = FALSE, verbose = TRUE)
})

LN_tree <- LN_run_or_load("LN_tree.rds", {
  seqs <- getSequences(LN_seqtab.nochim)
  names(seqs) <- seqs
  alignment <- AlignSeqs(DNAStringSet(seqs), anchor = NA, verbose = FALSE)
  phang_align <- phyDat(as(alignment, "matrix"), type = "DNA")
  dm <- dist.ml(phang_align)
  treeNJ <- NJ(dm)
  midpoint(treeNJ)
})


# ==============================================================================
# STEP 4: CONSTRUCT & SAVE MASTER PHYLOSEQ OBJECT
# ==============================================================================
missing_ids <- setdiff(rownames(LN_seqtab.nochim), rownames(LN_metadata))
if (length(missing_ids) > 0) {
  stop("Sample ID mismatch! FASTQ samples missing from metadata: ", paste(missing_ids, collapse = ", "))
}

LN_ps <- phyloseq(
  otu_table(LN_seqtab.nochim, taxa_are_rows = FALSE),
  LN_sample_data_obj,
  tax_table(LN_taxa),
  phy_tree(LN_tree)
)

LN_ps <- prune_taxa(taxa_sums(LN_ps) > 0, LN_ps)
LN_ps <- prune_samples(sample_sums(LN_ps) > 0, LN_ps)

# Create final output directory and save the phyloseq object
out_dir <- "dada2_results_Liquid_Nitrogen"
if (!dir.exists(out_dir)) dir.create(out_dir)

saveRDS(LN_ps, file.path(out_dir, "Liquid_Nitrogen_phyloseq_obj.rds"))
cat("\nPipeline complete! Phyloseq object saved to:", file.path(out_dir, "Liquid_Nitrogen_phyloseq_obj.rds\n"))