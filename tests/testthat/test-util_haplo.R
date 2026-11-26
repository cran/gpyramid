test_that("util_haplo handles coupling-phase assumptions", {

  test_df <- data.frame(
    line = "P1",
    gene1 = "H",
    gene2 = "H"
  )

  # NULL: warning
  expect_warning(
    util_haplo(test_df, "A", "B", "H", "line"),
    "Multiple heterozygous loci"
  )

  # TRUE: no warning
  expect_no_warning(
    util_haplo(
      test_df, "A", "B", "H", "line",
      assume_coupling = TRUE
    )
  )

  # FALSE: error
  expect_error(
    util_haplo(
      test_df, "A", "B", "H", "line",
      assume_coupling = FALSE
    ),
    "Multiple heterozygous loci"
  )

})

test_that("util_haplo handles a single heterozygous locus", {

  test_df <- data.frame(
    line = "P1",
    gene1 = "H",
    gene2 = "A"
  )

  expect_no_warning(
    util_haplo(test_df, "A", "B", "H", "line")
  )

})

