test_that("DESCRIPTION includes BugReports URL", {
  local_desc <- testthat::test_path("..", "..", "DESCRIPTION")
  desc_path <- if (file.exists(local_desc)) {
    local_desc
  } else {
    system.file("DESCRIPTION", package = "eatRep")
  }
  expect_true(nzchar(desc_path) && file.exists(desc_path))

  dcf <- read.dcf(desc_path)
  expect_true("BugReports" %in% colnames(dcf))
  expect_equal(
    unname(dcf[1L, "BugReports"]),
    "https://github.com/weirichs/eatRep/issues"
  )
})
