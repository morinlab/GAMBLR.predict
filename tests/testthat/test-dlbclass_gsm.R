# dlbclass_gsm() on a small synthetic cohort (no GAMBL data needed), and run_dlbclass() when a DLBclass-tool
# checkout is available (DLBCLASS_TOOL / options(GAMBLR.predict.dlbclass_tool); skipped otherwise).

feature_order = function(){
  readLines(system.file("extdata", "dlbclass_feature_order.txt", package = "GAMBLR.predict"))
}

gsm_meta = function(){
  data.frame(sample_id = paste0("s", 1:4), seq_type = "genome",
             bcl2_ba = c("POS", "NEG", NA, "NEG"), bcl6_ba = "NEG", myc_ba = "NEG",
             stringsAsFactors = FALSE)
}

# s1: MYD88 L265P; s2: a silent MYD88 mutation; s3: a CD79B splice region variant with a protein change and an
# HLA-B nonsense mutation; s4: only a TP53 3' UTR mutation, which DLBClass doesn't use (no protein change)
gsm_maf = function(){
  data.frame(
    Tumor_Sample_Barcode = c("s1", "s2", "s3", "s3", "s4"),
    Hugo_Symbol = c("MYD88", "MYD88", "CD79B", "HLA-B", "TP53"),
    Variant_Classification = c("Missense_Mutation", "Silent", "Splice_Region", "Nonsense_Mutation", "3'UTR"),
    HGVSp_Short = c("p.L265P", "p.L100=", "p.Y196H", "p.Q50*", ""),
    # grch37 positions within each gene (assemble_genetic_features overlaps mutations with gene coordinates)
    Chromosome = c("3", "3", "17", "6", "17"),
    Start_Position = c(38182641, 38181000, 62006000, 31324000, 7572000),
    End_Position = c(38182641, 38181000, 62006000, 31324000, 7572000),
    Reference_Allele = "A", Tumor_Seq_Allele2 = "G",
    stringsAsFactors = FALSE)
}

# segments covering chromosomes 1-22 at log ratio 0, except 17p (0-22.3 Mb) at the given log ratio per sample
gsm_seg = function(lr_17p = c(s1 = -0.5, s2 = -0.15, s3 = -1.2, s4 = 0)){
  chr_len = c(249250621, 243199373, 198022430, 191154276, 180915260, 171115067, 159138663, 146364022, 141213431,
              135534747, 135006516, 133851895, 115169878, 107349540, 102531392, 90354753, 81195210, 78077248,
              59128983, 63025520, 48129895, 51304566)
  do.call(rbind, lapply(names(lr_17p), function(id){
    rbind(data.frame(ID = id, chrom = as.character(setdiff(1:22, 17)), start = 1, end = chr_len[-17],
                     log.ratio = 0),
          data.frame(ID = id, chrom = "17", start = c(1, 22300001), end = c(22300000, chr_len[17]),
                     log.ratio = c(lr_17p[[id]], 0)))
  }))
}

test_that("mutations are encoded as DLBClass does (2 non-silent, 1 silent, MYD88 split)", {
  g = suppressWarnings(dlbclass_gsm(gsm_maf(), gsm_meta()))
  expect_equal(dim(g), c(4, 163))
  expect_equal(colnames(g), feature_order())
  expect_equal(rownames(g), paste0("s", 1:4))
  expect_equal(g$MYD88, c(2, 1, 0, 0))
  expect_equal(g$MYD88.L265P, c(2, 0, 0, 0))
  expect_equal(g$MYD88.OTHER, c(0, 1, 0, 0))
  expect_equal(g$CD79B, c(0, 0, 2, 0))   # splice region variant with a protein change counts as non-silent
  expect_equal(g$HLA.B, c(0, 0, 2, 0))   # HLA-B is named HLA.B, as in DLBClass
  expect_equal(g$TP53, c(0, 0, 0, 0))    # no protein change: not used
  expect_equal(sum(g[4, ]), 0)
})

test_that("SVs come from metadata and from sv_data with an allowed partner", {
  g = suppressWarnings(dlbclass_gsm(gsm_maf(), gsm_meta()))
  expect_equal(g$SV.BCL2, c(3, 0, 0, 0))   # bcl2_ba POS; NA counts as no SV
  sv = data.frame(tumour_sample_id = c("s1", "s2", "s3", "s4"),
                  gene = c("BCL6", "BCL6", "MYC", "BCL2"),
                  partner = c("IGH", "FOO", "PVT1", NA))
  s = suppressWarnings(dlbclass_gsm(gsm_maf(), gsm_meta(), sv_data = sv, sv_from_metadata = NULL))
  expect_equal(s$SV.BCL6, c(3, 0, 0, 0))   # FOO isn't an allowed BCL6 partner
  expect_equal(s$SV.MYC, c(0, 0, 3, 0))    # MYC has no partner restriction
  expect_equal(s$SV.BCL2, c(0, 0, 0, 0))   # no annotated partner
  pooled = suppressWarnings(dlbclass_gsm(gsm_maf(), gsm_meta(), sv_data = sv))
  expect_equal(pooled$SV.BCL2, c(3, 0, 0, 0))
  expect_equal(pooled$SV.BCL6, c(3, 0, 0, 0))
})

test_that("a missing SV metadata column warns and gives 0", {
  meta = gsm_meta()[, c("sample_id", "seq_type")]
  warnings = character(0)
  g = withCallingHandlers(dlbclass_gsm(gsm_maf(), meta, seg_data = gsm_seg()),
                          warning = function(w){
                            warnings <<- c(warnings, conditionMessage(w))
                            invokeRestart("muffleWarning")
                          })
  for(column in c("bcl2_ba", "bcl6_ba", "myc_ba")){
    expect_true(any(grepl(paste(column, "not found"), warnings)), info = column)
  }
  expect_equal(sum(g[, c("SV.BCL2", "SV.BCL6", "SV.MYC")]), 0)
})

test_that("copy number features use single_thresh 0.2 and high_thresh 0.9 by default", {
  g = suppressWarnings(dlbclass_gsm(gsm_maf(), gsm_meta(), seg_data = gsm_seg()))
  expect_equal(g$X17P.DEL, c(1, 0, 2, 0))
  # no other copy number event in these segments
  expect_equal(unname(rowSums(g[, grepl("^X", colnames(g))])), c(1, 0, 2, 0))
  # DLBClass's own level 1 threshold (0.1) calls the -0.15 loss too
  low = suppressWarnings(dlbclass_gsm(gsm_maf(), gsm_meta(), seg_data = gsm_seg(),
                                      cnv_args = list(single_thresh = 0.1)))
  expect_equal(low$X17P.DEL, c(1, 1, 2, 0))
})

test_that("without seg_data the copy number features are 0, with a warning", {
  expect_warning(g <- dlbclass_gsm(gsm_maf(), gsm_meta()), "no seg_data")
  expect_equal(sum(g[, grepl("^X", colnames(g))]), 0)
})

test_that("output_format = \"gsm\" gives DLBClass's layout", {
  m = suppressWarnings(dlbclass_gsm(gsm_maf(), gsm_meta(), seg_data = gsm_seg()))
  g = suppressWarnings(dlbclass_gsm(gsm_maf(), gsm_meta(), seg_data = gsm_seg(), output_format = "gsm"))
  expect_equal(colnames(g), c("classifier_name", paste0("s", 1:4)))
  expect_equal(g$classifier_name, feature_order())
  expect_equal(unname(as.matrix(g[, -1])), unname(t(as.matrix(m))))
})

test_that("mRNA-seq samples are dropped, and bad inputs stop", {
  meta = rbind(gsm_meta(), data.frame(sample_id = "s5", seq_type = "mrna", bcl2_ba = "POS", bcl6_ba = "NEG",
                                      myc_ba = "NEG"))
  g = suppressWarnings(dlbclass_gsm(gsm_maf(), meta))
  expect_equal(rownames(g), paste0("s", 1:4))
  expect_error(dlbclass_gsm(gsm_maf(), gsm_meta(), output_format = "wide"), "output_format")
  expect_error(dlbclass_gsm(gsm_maf(), gsm_meta()[, -1]), "sample_id")
  expect_error(dlbclass_gsm(gsm_maf()[, colnames(gsm_maf()) != "HGVSp_Short"], gsm_meta()), "protein change")
})

test_that("run_dlbclass stops clearly without DLBclass-tool", {
  g = suppressWarnings(dlbclass_gsm(gsm_maf(), gsm_meta(), seg_data = gsm_seg()))
  expect_error(run_dlbclass(g, tool = tempfile("no_dlbclass_tool_")), "DLBclass-tool not found")
})

test_that("run_dlbclass classifies a GSM (needs DLBclass-tool and a Python with pandas and torch)", {
  # the same settings run_dlbclass reads
  tool = getOption("GAMBLR.predict.dlbclass_tool", Sys.getenv("DLBCLASS_TOOL"))
  skip_if(identical(tool, "") || !dir.exists(path.expand(tool)),
          "DLBclass-tool not available (set DLBCLASS_TOOL)")
  python = getOption("GAMBLR.predict.dlbclass_python", Sys.getenv("DLBCLASS_PYTHON"))
  if(identical(python, "")) python = "python3"
  python_ok = suppressWarnings(system2(path.expand(python), c("-c", shQuote("import pandas, torch")),
                                       stdout = FALSE, stderr = FALSE)) == 0
  skip_if_not(python_ok, paste(python, "can't import pandas and torch (create envs/dlbclass.yaml and set DLBCLASS_PYTHON)"))
  g = suppressWarnings(dlbclass_gsm(gsm_maf(), gsm_meta(), seg_data = gsm_seg()))
  calls = run_dlbclass(g)
  expect_equal(calls$sample_id, paste0("s", 1:4))
  expect_true(all(c("Confidence", "PredictedCluster", "DLBClass") %in% colnames(calls)))
  expect_true(all(calls$Confidence >= 0 & calls$Confidence <= 1))
  expect_true(all(calls$DLBClass %in% c(paste0("C", 1:5), "Other")))
  expect_false(is.null(attr(calls, "dlbclass_run")))
})
