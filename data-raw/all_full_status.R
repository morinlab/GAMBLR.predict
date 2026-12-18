library(dplyr)
library(readr)
library(stringr)
library(tidyr)
library(tibble)
library(GAMBLR)

setwd("/projects/rmorin/projects/gambl-repos/gambl-kdreval/")

# sample set
# coming from legacy table present in GAMBLR.predict before this update
these_samples <- system.file(
        "extdata",
        "all_samples.tsv",
        package = "GAMBLR.predict"
    ) %>%
    read_tsv()

# feature set
# coming from legacy table present in GAMBLR.predict before this update
these_features <- system.file(
        "extdata",
        "all_features.tsv",
        package = "GAMBLR.predict"
    ) %>%
    read_tsv()

# some genes we left out before
gamblu_genes <- c("HIST1H3D", "BMF", "DAZAP1", "GADD45B", "HIST4H4")
these_features <- bind_rows(
    these_features,
    tibble(feature = setdiff(gamblu_genes, these_features$feature))
)

# metadata
metadata <- get_gambl_metadata(min_corrected_cov = 0) %>%
    filter(seq_type %in% c("genome", "capture")) %>%
    filter(sample_id %in% these_samples$sample_id)

# full maf
maf_g <- get_ssm_by_samples(
    metadata %>%
        filter(seq_type == "genome")
) %>% as.data.frame

maf_c <- get_ssm_by_samples(
    metadata %>%
        filter(seq_type == "capture")
) %>% as.data.frame

maf <- bind_rows(
    maf_g,
    maf_c
)

maf <- maf %>%
    filter(Hugo_Symbol %in% these_features$feature)

# SVs
dlbcl_sv <- get_combined_sv(
    these_samples_metadata = metadata
)

# aSHM
ashm_genes <- unique(GAMBLR.data::grch37_ashm_regions$gene)
ashm_genes <- ashm_genes[ashm_genes %in% these_features$feature]

# GAMBL-U Synon features (non-coding mutations in the first 4 kb of the gene) whose genes aren't aSHM genes,
# so they'd get no non-coding status otherwise
gamblu_synon_genes <- c(
    "HIST1H3D", "MPEG1", "BMF", "JUNB", "HIST1H2BC", "BCL2L1", "HIST1H1B",
    "HIST1H1C", "HIST1H2AM", "HIST4H4", "NFKBIE"
)

# assemble feature matrix
all_full_status <- GAMBLR.utils::assemble_genetic_features(
    unannotated_maf = maf,
    genes_coding = these_features$feature,
    genes_noncoding = c(gamblu_synon_genes, ashm_genes),
    noncoding_window = c(0, 4000),
    # SGK1 as a driver: truncations (curated SGK1_trunc region) = 2, as LymphGen's ST2 SGK1:TRUNC feature
    genes_driver = c("CD79B", "EZH2", "NOTCH1", "NOTCH2", "SGK1"),
    these_samples_metadata = metadata,
    sv_data = dlbcl_sv,
    verbose = TRUE
)

noncoding_cols <- grep("_noncoding$", colnames(all_full_status), value = TRUE)
for(col in noncoding_cols){
    gene <- sub("_noncoding$", "", col)
    if(gene %in% colnames(all_full_status)){
        all_full_status[[gene]] <- pmax(all_full_status[[gene]], all_full_status[[col]])
        all_full_status[[col]] <- NULL
    }
}

# harmonize the column naming to match legacy
colnames(all_full_status) <- gsub(
    "_other",
    "",
    colnames(all_full_status)
)

colnames(all_full_status) <- gsub(
    "_hotspot",
    "HOTSPOT",
    colnames(all_full_status)
)

# annotate NFKBIZ 3'UTRs
nfkbiz_maf <- GAMBLR.results:::get_ssm_by_region(
    region = "3:101546000-101580000",
    these_samples_metadata = metadata,
    streamlined = FALSE
) %>% as.data.frame

nfkbiz_id <- nfkbiz_maf %>%
    filter(
        Hugo_Symbol == "NFKBIZ",
        Variant_Classification == "3'UTR"
    ) %>%
    pull(Tumor_Sample_Barcode) %>%
    unique()


all_full_status$NFKBIZ <- 0

all_full_status[nfkbiz_id,"NFKBIZ"] <- 2

# preserve sample ids
all_full_status <- all_full_status %>%
    as.data.frame %>%
    rownames_to_column("sample_id")

# save this new object
setwd("/home/kdreval/my_dir/repos/GAMBLR.predict")
write_tsv(
    all_full_status,
    "inst/extdata/all_full_status.tsv"
)
