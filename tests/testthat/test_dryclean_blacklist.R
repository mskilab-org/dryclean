context("clean use.blacklist")

library(dryclean)
library(GenomicRanges)

test_that("clean with use.blacklist keeps markers aligned", {
  sample.1.path <- system.file("extdata", "samp1.rds", package = "dryclean")
  detergent.path <- system.file("extdata", "detergent.rds", package = "dryclean")

  sample.1 <- readRDS(sample.1.path)
  det <- readRDS(detergent.path)
  ## the bundled detergent matrices are for 50 markers; align template to samp1
  det$template <- sort(gUtils::gr.nochr(sample.1[, c()])))
  pon_path <- tempfile(fileext = ".rds")
  saveRDS(det, pon_path)

  ## same layout as extdata/blacklist_A.rds: one logical per template bin
  bl <- det$template
  mcols(bl) <- S4Vectors::DataFrame(blacklisted = seq_along(bl) %in% 20:24)
  bl_path <- tempfile(fileext = ".rds")
  saveRDS(bl, bl_path)

  dc <- dryclean$new(pon = pon$new(pon_path = pon_path, verbose = FALSE))
  out <- dc$clean(
    cov = sample.1.path, testing = TRUE, use.blacklist = TRUE,
    blacklist_path = bl_path, verbose = FALSE
  )

  expect_s4_class(out, "GRanges")
  expect_equal(length(out), length(det$template))
  expect_true(any(is.na(out$foreground)))
})
