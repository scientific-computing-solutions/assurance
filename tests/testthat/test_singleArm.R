context("single arm survival")

test_that("known value works", {
  ## this is a case that Andy Stone did in a spreadsheet
  ## so it's an independent implementation
  initial <- new.singleArm(18, 48, 1, 1)
  rate <- new.oneArmResponseRate(77, 0.29)
  result <- assurance(initial, rate)
  ## and here's the result.
  expect_equal(result, 0.84057583)
})


test_that("threshold is not inflated by floating point error", {
  ## 0.07 * 100 is 7.000000000000001, but 7 successes are enough
  initial <- new.singleArm(7, 100)
  later <- new.oneArmResponseRate(100, 0.07)

  ## beta-binomial P(X >= 7)
  k <- 7:100
  expected <- sum(exp(lchoose(100, k) + lbeta(7.5 + k, 93.5 + 100 - k) -
    lbeta(7.5, 93.5)))
  expect_equal(assurance(initial, later), expected)

  expect_true(testLater(new("singleArmLater",
    success.count = 7, study.defn = later
  )))

  probs <- new("singleArmProbabilities", cure.probability = 0.07)
  expect_equal(
    sampleAndTestLater(probs, later),
    pbinom(6, 100, 0.07, lower.tail = FALSE)
  )
})
