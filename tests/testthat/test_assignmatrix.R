context("Test assign.matrix")

test_that("run assign.matrix",{
  expect_output(str(assign.matrix(dir = "ResMCtest/")),"xtabs")
})

test_that("assign.matrix supports vector subsets for MC results", {
  mc_dir <- tempfile("assignmatrix_mc_")
  dir.create(mc_dir)
  on.exit(unlink(mc_dir, recursive = TRUE), add = TRUE)

  template <- file.path("ResMCtest", "Out_0.5_1_1.txt")
  for (ind in c(0.5, 0.7, 0.9)) {
    for (loc in c(0.1, 0.5, 1)) {
      file.copy(template, file.path(mc_dir, paste0("Out_", ind, "_", loc, "_1.txt")))
    }
  }

  mc_path <- paste0(mc_dir, "/")
  expect_output(
    res_both <- assign.matrix(dir = mc_path, train.inds = c(0.7, 0.9), train.loci = c(0.5, 1)),
    "Assignment across 4 tests from Monte-Carlo cross-validation."
  )
  expect_s3_class(res_both, "xtabs")

  expect_output(
    res_inds <- assign.matrix(dir = mc_path, train.inds = c(0.7, 0.9)),
    "Assignment across 6 tests from Monte-Carlo cross-validation."
  )
  expect_s3_class(res_inds, "xtabs")

  expect_output(
    res_loci <- assign.matrix(dir = mc_path, train.loci = c(0.5, 1)),
    "Assignment across 6 tests from Monte-Carlo cross-validation."
  )
  expect_s3_class(res_loci, "xtabs")
})

test_that("assign.matrix supports vector subsets for K-fold results", {
  kf_dir <- tempfile("assignmatrix_kf_")
  dir.create(kf_dir)
  on.exit(unlink(kf_dir, recursive = TRUE), add = TRUE)

  template <- file.path("ResKFtest", "Out_1_K3_1.txt")
  for (loc in c(0.1, 0.5, 1)) {
    for (kf in c(2, 3, 5)) {
      file.copy(template, file.path(kf_dir, paste0("Out_", loc, "_K", kf, "_1.txt")))
    }
  }

  kf_path <- paste0(kf_dir, "/")
  expect_output(
    res_both <- assign.matrix(dir = kf_path, train.loci = c(0.5, 1), k.fold = c(3, 5)),
    "Assignment across 4 tests from K fold cross-validation."
  )
  expect_s3_class(res_both, "xtabs")

  expect_output(
    res_kf <- assign.matrix(dir = kf_path, k.fold = c(3, 5)),
    "Assignment across 6 tests from K fold cross-validation."
  )
  expect_s3_class(res_kf, "xtabs")

  expect_output(
    res_loci <- assign.matrix(dir = kf_path, train.loci = c(0.5, 1)),
    "Assignment across 6 tests from K fold cross-validation."
  )
  expect_s3_class(res_loci, "xtabs")
})