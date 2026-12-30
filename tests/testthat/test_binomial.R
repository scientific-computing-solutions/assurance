context("binomial endpoints")

test_that("new.binomial throws errors", {
  expect_error(new.binomial(x1 = -1, m1 = 10, x2 = 0, m2 = 10))
  expect_error(new.binomial(x1 = 11, m1 = 10, x2 = 0, m2 = 10))
  expect_error(new.binomial(x2 = -1, m2 = 10, x1 = 0, m1 = 10))
  expect_error(new.binomial(x2 = 11, m2 = 10, x1 = 0, m1 = 10))
})

test_that("sample size is right", {
  fred <- new.binomial(x1 = 5, m1 = 100, x2 = 10, m2 = 100)
  nsim <- 666
  sample <- samplePosterior(fred, nsim)
  expect_equal(length(sample), nsim)
})


chisq_result <- function(endpoint, size1, size2, count1, count2) {
  study <- new.binomialStudy(
    study.size(grp1.size = size1, grp2.size = size2),
    endpoint, "chisq",
    significance = 0.05
  )
  testLater(new("binomialLater",
    grp1.count = count1, grp2.count = count2, study.defn = study
  ))
}

test_that("chi-square direction uses proportions with unequal arms", {
  ## cure: grp1 should have the higher proportion
  expect_false(chisq_result("cure", 300, 100, 90, 50))
  expect_true(chisq_result("cure", 100, 300, 50, 90))
  ## mortality: grp1 should have the lower proportion
  expect_true(chisq_result("mortality", 300, 100, 90, 50))
  expect_false(chisq_result("mortality", 100, 300, 50, 90))
})
