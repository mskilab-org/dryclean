
context("unit testing dryclean operations")

library(dryclean)
library(GenomicRanges)
library(dplyr)

sample.1.path = system.file("extdata", "samp1.rds", package = 'dryclean')
sample.2.path = system.file("extdata", "samp2.rds", package = 'dryclean')
sample.3.path = system.file("extdata", "samp3.rds", package = 'dryclean')

decomp.1.path = system.file("extdata", "decomp1.rds", package = 'dryclean')
decomp.2.path = system.file("extdata", "decomp2.rds", package = 'dryclean')
decomp.3.path = system.file("extdata", "decomp3.rds", package = 'dryclean')

normal_vector = c(sample.1.path,sample.2.path,sample.3.path)

normal_table = data.table(sample = c("samp1", "samp2", "samp3"), normal_cov = c(sample.1.path, sample.2.path, sample.3.path), decomposed_cov = c(decomp.1.path, decomp.2.path, decomp.3.path))

detergent.path = system.file("extdata", "detergent.rds", package = 'dryclean')

detergent_test.path = system.file("extdata", "detergent_test.rds", package = 'dryclean')

batch_outputs.path = system.file("extdata", "batch_outputs.rds", package = 'dryclean')
U.path = system.file("extdata", "U.rds", package = 'dryclean')
m.vec.path = system.file("extdata", "m.vec.rds", package = 'dryclean')

## Tests

test_that("prep_cov", {
  field = "reads.corrected"
  sample.1 = readRDS(sample.1.path)
  sample.1 = sample.1[, field] %>% gr2dt() %>% setnames(., field, "signal") %>% dt2gr()
  pcov = prep_cov(m.vec = sample.1)
  expect_identical(class(pcov)[1], "GRanges")
  expect_equal(length(pcov)[1], 50)
})


## synthetic single field coverage: one GRanges per chromosome, all bins of a chromosome
## carrying the same count unless a vector of counts is given
mk_counts_cov = function(counts, width = 1000) {
  grs = lapply(names(counts), function(sn) {
    v = counts[[sn]]
    GRanges(sn, IRanges(start = seq(1, by = width, length.out = length(v)), width = width), signal = v)
  })
  do.call(c, unname(grs))
}


test_that("prep_cov does not zero chrX when X mean coverage is below the Y threshold", {
  ## regression for #42: the empirical 5x threshold that separates male from female Y was
  ## applied to X as well, so every X bin of a sample whose X mean coverage was below it
  ## was set to 0 and then floored to the smallest positive signal in the genome, ie X
  ## came back as a single (usually very negative) value instead of its own signal
  cov = mk_counts_cov(list("1" = rep(30, 20), "X" = rep(c(2, 3, 4), length.out = 20), "Y" = rep(0, 20)))
  pcov = as.data.frame(prep_cov(m.vec = cov, center = TRUE))
  center.all = pcov$center.all[1]
  expect_equal(center.all, mean(as.data.frame(cov)$signal))

  ## X is normalized by the centering value like an autosome, bin by bin
  x.signal = pcov$signal[pcov$seqnames == "X"]
  expect_equal(sort(unique(x.signal)), sort(log(c(2, 3, 4) / center.all)))

  ## Y, whose mean coverage is 0, is still floored to the smallest positive signal
  y.signal = pcov$signal[pcov$seqnames == "Y"]
  expect_equal(length(unique(y.signal)), 1)
  expect_equal(unique(y.signal), log(min(c(30, 2, 3, 4) / center.all)))
  expect_false(isTRUE(all.equal(unique(x.signal), unique(y.signal))))
})


test_that("prep_cov center = FALSE leaves the signal uncentered", {
  ## regression: center = FALSE (the function's default, and reachable through
  ## dryclean$clean(center = FALSE)) never defined center.all and crashed in the
  ## normalization step with "object 'center.all' not found"
  cov = mk_counts_cov(list("1" = rep(30, 5), "X" = rep(30, 5)))
  pcov = as.data.frame(prep_cov(m.vec = cov, center = FALSE))
  expect_equal(unique(pcov$center.all), 1)
  expect_equal(sort(unique(pcov$signal)), sort(log(c(30))))
})


test_that("apg_project", {
  m.vec = readRDS(m.vec.path)
  U = readRDS(U.path)
  proj = apg_project(m.vec = m.vec, U = U, lambda1 = 0.0001, lambda2 = 0.0001)
  expect_equal(dim(proj[[1]])[1], dim(U)[2])
  expect_equal(dim(proj[[2]])[1], dim(U)[1])
})


test_that("wash_cycle", {
  batch_outputs = readRDS(batch_outputs.path)
  m.vec = readRDS(m.vec.path)
  samp.test = wash_cycle(m.vec = m.vec, L.burnin = batch_outputs$L, S.burnin = batch_outputs$S, r = batch_outputs$k, U.hat = batch_outputs$U.hat, V.hat = batch_outputs$V.hat, sigma.hat = batch_outputs$sigma.hat, verbose = FALSE)
  expect_equal(dim(samp.test[[1]])[1], dim(m.vec)[1])
  expect_equal(length(samp.test[[2]]), dim(m.vec)[1])
})


test_that("initialize", {
  
  expect_error(
    pon_object = pon$new()
  )
  
  expect_error(
    pon_object = pon$new(pon_path = "WRONG_PATH")
  )
  
  expect_error(
    pon_object = pon$new(create_new_pon = TRUE, save_pon = TRUE)
  )
  
  expect_error(
    normal_samples = c("WRONG_FILE"),
    pon_object = pon$new(create_new_pon = TRUE, normal_vector = normal_samples)
  )
  
  expect_error(
    normal_samples = c(),
    pon_object = pon$new(create_new_pon = TRUE, normal_vector = normal_samples)
  )
  
  pon_object = pon$new(
    create_new_pon = TRUE, 
    normal_vector = normal_vector,
    field = "reads.corrected",
    tolerance = 0.4, target_resolution = 3
    )
  
  expect_equal(dim(pon_object$get_L())[1], 50)
  expect_equal(dim(pon_object$get_S())[1], 50)
  expect_equal(length(pon_object$get_err()),2)
  expect_equal((pon_object$get_k())[1],2)
  expect_equal(dim(pon_object$get_U_hat())[1], 50)
  expect_equal(dim(pon_object$get_V_hat())[1], 2)
  expect_equal(length(pon_object$get_sigma_hat()), 2)
  expect_equal(names(pon_object$get_seqlengths()), "22")
  expect_equal(length(pon_object$get_template()), 50)
  
  dryclean_object = dryclean$new(pon = pon_object)
  expect_true(any(grepl("Created dryclean object", capture.output(dryclean_object$get_history()))))
  
  pon_object = pon$new(
    create_new_pon = TRUE, 
    normal_vector = normal_vector,
    save_pon = TRUE,
    pon_path = detergent_test.path,
    field = "reads.corrected",
    tolerance = 0.4, target_resolution = 3
  )

  expect_equal(readRDS(detergent_test.path)$L[1], 0.06105891, tolerance = 0.00001)
  
})


test_that("clean", {

 pon_object = pon$new(
    create_new_pon = TRUE, 
    normal_vector = normal_vector,
    save_pon = TRUE,
    pon_path = detergent_test.path,
    field = "reads.corrected",
    tolerance = 0.4, target_resolution = 3
  )

  dryclean_object <- dryclean$new(pon = pon_object)
  
  a <- dryclean_object$clean(cov = sample.1.path, testing = TRUE)
  expect_true(identical(colnames(values(a)), c("background.log", "foreground.log", "signal", "input.read.counts", "center.all", "median.chr", "foreground", "background", "log.reads")))
  
  expect_equal(a$background.log[1] %>% round(4), 0.0425, tolerance = 0.001)
})


test_that("get_history", {
  
  pon_object = pon$new(
    create_new_pon = TRUE, 
    normal_vector = normal_vector,
    field = "reads.corrected",
    tolerance = 0.4, target_resolution = 3
  )
  
  dryclean_object <- dryclean$new(pon = pon_object)
  
  a <- dryclean_object$clean(cov = sample.1.path, testing = TRUE)
  
  expect_true(any(grepl("Created dryclean object", capture.output(dryclean_object$get_history()))))
  expect_true(any(grepl("Loaded PON", capture.output(dryclean_object$get_history()))))
  expect_true(any(grepl("Loaded coverage from", capture.output(dryclean_object$get_history()))))
  expect_true(any(grepl("Started drycleaning the coverage file", capture.output(dryclean_object$get_history()))))
  expect_true(any(grepl("Finished drycleaning the coverage file", capture.output(dryclean_object$get_history()))))
  
  expect_true(any(grepl("Created pon object", capture.output(pon_object$get_history()))))
  expect_true(any(grepl("Loaded normal vector", capture.output(pon_object$get_history()))))
  expect_true(any(grepl("Started PON preparation", capture.output(pon_object$get_history()))))
  expect_true(any(grepl("Created new PON from the normal samples", capture.output(pon_object$get_history()))))
})


test_that("cbs", {
  
  #pon_object = pon$new(pon_path = detergent.path)

  pon_object = pon$new(
    create_new_pon = TRUE, 
    normal_vector = normal_vector,
    field = "reads.corrected",
    tolerance = 0.4, target_resolution = 3
    )
  
  dryclean_object <- dryclean$new(pon = pon_object)
  
  a <- dryclean_object$clean(cov = sample.1.path, testing = TRUE, cbs = TRUE)
  
  cbs <- a@seqinfo@seqlengths

  expect_true(identical(as.numeric(cbs[1]),101))
  
  expect_true(any(grepl("Applied CBS correction to the drycleaned coverage file", capture.output(dryclean_object$get_history()))))
  
})


test_that("clustering", {
  expect_error(
    pon_object = pon$new(
      create_new_pon = TRUE, 
      normal_vector = normal_vector,
      field = "reads.corrected",
      tolerance = 0.4, target_resolution = 3,
      choose.by.clustering = TRUE,
      number.of.samples = 2
    )
  )
  
  pon_object = pon$new(
    create_new_pon = TRUE, 
    normal_vector = normal_vector,
    field = "reads.corrected",
    tolerance = 0.4, target_resolution = 3,
    use.all = FALSE,
    choose.by.clustering = TRUE,
    number.of.samples = 2
  )

  expect_equal(pon_object$get_L()[5], 0.01749593, tolerance = 0.00001) 
  
})

test_that("infer.germline", {

  pon_object = pon$new(
    create_new_pon = TRUE, 
    normal_vector = normal_vector,
    field = "reads.corrected",
    tolerance = 0.4, target_resolution = 3,
    infer.germline = TRUE
  )
  
  expect_equal(length(pon_object$get_inf_germ()), 50) 
})
