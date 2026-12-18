library(readr)
library(dplyr)
library(GAMBLR.utils)

# setwd("/home/kdreval/my_dir/repos/GAMBLR.predict/")

dlbcl_meta_with_dlbclass <- read_tsv(
    system.file(
        "extdata/dlbcl_meta_with_dlbclass.tsv",
        package = "GAMBLR.predict"
    )
)

# always use latest lymphgen labels
dlbcl_meta_with_dlbclass <- dlbcl_meta_with_dlbclass %>%
    select(-lymphgen) %>%
    left_join(
        .,
        read_tsv("/projects/rmorin/projects/gambl-repos/gambl-kdreval/versioned_results/LymphGen/GAMBL_all_the_things.lymphgen_calls.no_cnvs.with_sv.no_A53.tsv") %>%
        select(sample_id = Sample.Name, Subtype.Prediction)
    ) %>%
    tidy_lymphgen(., lymphgen_column_out = "lymphgen") %>%
    select(all_of(colnames(dlbcl_meta_with_dlbclass)))

dlbcl_meta_with_dlbclass <- dlbcl_meta_with_dlbclass %>%
    select(-lymphgen_with_cnv) %>%
    left_join(
        .,
        read_tsv("/projects/rmorin/projects/gambl-repos/gambl-kdreval/versioned_results/LymphGen/GAMBL_all_the_things.lymphgen_calls.with_cnvs.with_sv.with_A53.tsv") %>%
        select(sample_id = Sample.Name, Subtype.Prediction)
    ) %>%
    tidy_lymphgen(., lymphgen_column_out = "lymphgen_with_cnv") %>%
    select(all_of(colnames(dlbcl_meta_with_dlbclass)))

# always use latest dlbclass labels
dlbcl_meta_with_dlbclass <- dlbcl_meta_with_dlbclass %>%
    select(-Confidence, -PredictedCluster) %>%
    left_join(
        .,
        read_tsv("/projects/rmorin/projects/gambl-repos/gambl-salmon/versioned_results/DLBclass-GAMBLR/GAMBL_all_the_things.dlbclass_calls.with_cnv.with_sv.tsv") %>%
        select(sample_id = sample, Confidence, PredictedCluster)
    ) %>%
    select(all_of(colnames(dlbcl_meta_with_dlbclass)))


dlbcl_meta_with_dlbclass %>%
    write_tsv(
        "inst/extdata/dlbcl_meta_with_dlbclass.tsv"
    )

# no cnv
dlbcl_meta_with_dlbclass.no_cnv.with_sv <- read_tsv(
    system.file(
        "extdata/dlbcl_meta_with_dlbclass.no_cnv.with_sv.tsv",
        package = "GAMBLR.predict"
    )
)

dlbcl_meta_with_dlbclass.no_cnv.with_sv <- dlbcl_meta_with_dlbclass.no_cnv.with_sv %>%
    select(-contains("lymphgen")) %>%
    left_join(
        .,
        dlbcl_meta_with_dlbclass %>%
            select(sample_id, lymphgen, lymphgen_with_cnv)
    ) %>%
    select(
        all_of(
            colnames(dlbcl_meta_with_dlbclass.no_cnv.with_sv)
        )
    )

dlbcl_meta_with_dlbclass.no_cnv.with_sv <- dlbcl_meta_with_dlbclass.no_cnv.with_sv %>%
    select(-Confidence, -PredictedCluster) %>%
    left_join(
        .,
        read_tsv("/projects/rmorin/projects/gambl-repos/gambl-salmon/versioned_results/DLBclass-GAMBLR/GAMBL_all_the_things.dlbclass_calls.no_cnv.with_sv.tsv") %>%
        select(sample_id = sample, Confidence, PredictedCluster)
    ) %>%
    select(all_of(colnames(dlbcl_meta_with_dlbclass.no_cnv.with_sv)))

dlbcl_meta_with_dlbclass %>%
    write_tsv(
        "inst/extdata/dlbcl_meta_with_dlbclass.no_cnv.with_sv.tsv"
    )
