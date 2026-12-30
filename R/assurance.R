#' @include internal.R studies.R
NULL

setGeneric("samplePosterior",
  def = function(earlyStudy, nsim) {
    standardGeneric("samplePosterior")
  }
)

setGeneric("sampleInitialTrial",
  def = function(earlyStudy, nsim) {
    standardGeneric("sampleInitialTrial")
  }
)


setGeneric("sampleLater",
  def = function(posteriorSample, laterStudy) {
    standardGeneric("sampleLater")
  }
)


setGeneric("testLater",
  def = function(laterSample) standardGeneric("testLater")
)

setGeneric("sampleAndTestLater",
  def = function(posteriorSample, laterStudy) {
    testLater(sampleLater(posteriorSample, laterStudy))
  }
)


setGeneric("treatmentEffect",
  def = function(posteriorSample) {
    standardGeneric("treatmentEffect")
  }
)

setGeneric("assurance",
  useAsDefault = function(earlyStudy, laterStudy, nsim) {
    posterior <- samplePosterior(earlyStudy, nsim)
    assert(length(posterior) == nsim, "not enough samples")
    mean(sampleAndTestLater(posterior, laterStudy))
  }
)



setGeneric("assurance.multiple.endpoints",
  useAsDefault = function(earlyStudy, laterStudy, nsim) {
    posterior <- samplePosterior(earlyStudy, nsim)
    # assert( length( posterior ) == nsim, "not enough samples" )
    sampleAndTestLater(posterior, laterStudy)
  }
)


# here are methods that handle lists of later studies
# this is cunning code
# so be warned


setClass(
  "generalLaterStudy",
  representation(
    required.success = "numeric",
    studies = "list",
    at.least = "logical"
  )
)


##' Require some of several later studies to succeed
##'
##' Combines later studies so that success means that a given number of them
##' succeed. The studies are simulated independently for each sample from the
##' posterior distribution. If instead all studies must succeed, a plain list of
##' studies can be passed to \code{\link{assurance}}.
##'
##' @param required.success Number of studies that must succeed, between 0 and the
##'   number of studies.
##' @param studies List of later studies, each suitable for the initial data.
##' @param at.least If \code{TRUE}, at least \code{required.success} studies must
##'   succeed; if \code{FALSE}, exactly that number.
##' @return An object of class \code{generalLaterStudy}.
##' @examples
##' initial.data <- new.gaussian(delta.mu = 6, sd = 10, m1 = 50, m2 = 50)
##' study <- new.twoArm(study.size(total.size = 200), significance = 0.05)
##' both <- new.generalLaterStudy(1, list(study, study), at.least = TRUE)
##' assurance(initial.data, both, 10000)
##' @export new.generalLaterStudy
new.generalLaterStudy <- function(required.success, studies, at.least = F) {
  stopifnot(required.success >= 0)
  stopifnot(length(studies) > 0)
  new("generalLaterStudy", required.success = required.success, studies = studies, at.least = at.least)
}

setClass(
  "generalLaterSample",
  representation(
    required.success = "numeric",
    results = "list",
    at.least = "logical"
  )
)

setMethod(
  "sampleLater",
  signature(
    posteriorSample = "ANY",
    laterStudy = "generalLaterStudy"
  ),
  function(posteriorSample, laterStudy) {
    new("generalLaterSample",
      required.success = laterStudy@required.success,
      results = lapply(
        laterStudy@studies,
        function(x) {
          sampleLater(posteriorSample, x)
        }
      ),
      at.least = laterStudy@at.least
    )
  }
)



setMethod(
  "sampleLater",
  signature(
    posteriorSample = "ANY",
    laterStudy = "list"
  ),
  function(posteriorSample, laterStudy) {
    lapply(
      laterStudy,
      function(x) {
        sampleLater(posteriorSample, x)
      }
    )
  }
)

## ! Function for calculating probability of having k out of n technical successes
## ! @param k integer
## ! @param n integer
## ! @return probability of having k out of n technical successes
pts.rec <- function(k, n, p) {
  stopifnot(k <= n)
  stopifnot(n > 0)
  stopifnot(length(p) >= n)

  q <- 1 - p

  # Special case
  if (k == 0) {
    return(prod(q[1:n]))
  }

  # Base case
  if (k == 1 & n == 1) {
    return(p[1])
  }

  # Case 1: k = n
  if (k == n) {
    return(prod(p[1:n]))
  }

  # Case 2: k=1, n>1
  if (k == 1) {
    return((1 - p[n]) * pts.rec(1, n - 1, p) + p[n] * prod(q[1:n - 1]))
  }

  # Case 3: k<n and k>1
  if (k < n) {
    return((1 - p[n]) * pts.rec(k, n - 1, p) + p[n] * pts.rec(k - 1, n - 1, p))
  }

  warning("Something is not right")
  return(NA)
}


setMethod(
  "testLater",
  signature(laterSample = "generalLaterSample"),
  function(laterSample) {
    results <- sapply(laterSample@results, testLater)
    required.success <- laterSample@required.success

    res <- 0
    if (laterSample@at.least == F) {
      # Calculate k out of n
      res <- apply(results, 1, pts.rec, k = required.success, n = ncol(results))
    } else {
      # Calculate at least k out of n
      for (i in required.success:ncol(results)) {
        res <- res + apply(results, 1, pts.rec, k = i, n = ncol(results))
      }
    }
    return(res)
  }
)



setMethod(
  "testLater",
  signature(laterSample = "list"),
  function(laterSample) {
    # so, get all the test results
    test.results <- sapply(laterSample, testLater)
    # and for a given posterior, we want all to succeed
    apply(test.results, 1, prod)
  }
)


setClass("twoArm",
  representation(
    size = "twoWayStudySize",
    significance = "numeric",
    hurdle = "numeric",
    test.me = "character",
    m1 = "numeric",
    m2 = "numeric"
  ),
  validity = function(object) {
    signif <- object@significance
    hurdle <- object@hurdle
    if (length(signif) != 1) {
      "significance must be a scalar"
    } else if (!(is.na(signif) || is.probability(signif))) {
      "significance must be a probability"
    } else if (is.na(signif) && is.na(hurdle)) {
      "must give significance or hurdle or both"
    } else {
      TRUE
    }
  }
)


##' Define a later two-group study
##'
##' Defines a later study with a Gaussian or time-to-event endpoint. For binomial
##' and count endpoints use \code{\link{new.binomialStudy}},
##' \code{\link{new.overdispersedPoissonStudy}} or
##' \code{\link{new.negativeBinomialStudy}}.
##'
##' At least one of \code{significance} and \code{hurdle} must be given. If both are
##' given, a simulated study succeeds only if it meets both.
##'
##' For a Gaussian endpoint, success means a positive difference: the observed
##' difference must be significantly greater than zero, and greater than
##' \code{hurdle}.
##'
##' For a time-to-event endpoint, success means a reduced hazard: the observed log
##' hazard ratio must be significantly less than zero, and less than
##' \code{hurdle}. The hurdle is on the log scale, for example \code{log(0.8)}.
##'
##' For multiple Gaussian endpoints (see \code{\link{new.mult.gaussian}}),
##' \code{significance} must be given, as must \code{m1} and \code{m2}. There a
##' \code{hurdle} is compared with the treatment difference sampled from the
##' posterior distribution, not with the difference observed in the simulated study
##' as for the other endpoints.
##'
##' @param size Study size, from \code{\link{study.size}}: patients for Gaussian
##'   endpoints, events for time-to-event endpoints.
##' @param significance Two-sided significance level. Only results in the
##'   favourable direction count as success, so the one-sided level is
##'   \code{significance / 2}.
##' @param hurdle Value that the observed effect must beat, as described above. For
##'   multiple endpoints, a vector with one value per endpoint.
##' @param test.me Test applied to multiple endpoints. The only supported value is
##'   \code{"Uncorrected.Significant"}, which makes no multiplicity adjustment.
##'   Ignored for single endpoints.
##' @param m1,m2 Used only for multiple endpoints, to weight the covariance matrices
##'   of the two groups. The test variance corresponds to unequal group covariances
##'   when these are the control (\code{m1}) and treatment (\code{m2}) group sizes
##'   of the \emph{later} study. Only their ratio matters. They are not checked
##'   against \code{size}.
##' @return An object of class \code{twoArm}.
##' @seealso \code{\link{assurance}}
##' @examples
##' size <- study.size(total.size = 400)
##' new.twoArm(size, significance = 0.05)
##' new.twoArm(size, significance = 0.05, hurdle = 2)
##' @export new.twoArm
new.twoArm <- function(size, significance = NULL, hurdle = NULL,
                       test.me = "Uncorrected.Significant", m1 = NULL, m2 = NULL) {
  if (is.null(significance)) {
    significance <- as.numeric(NA)
  }
  if (is.null(hurdle)) {
    hurdle <- as.numeric(NA)
  }
  if (is.null(test.me)) {
    test.me <- as.numeric(NA)
  }
  if (is.null(m1)) {
    m1 <- as.numeric(NA)
  }
  if (is.null(m2)) {
    m2 <- as.numeric(NA)
  }
  new("twoArm", size = size, significance = significance, hurdle = hurdle, test.me = test.me, m1 = m1, m2 = m2)
}



setClass("oneArmResponseRate",
  representation(
    size = "oneWayStudySize",
    rate = "numeric"
  ),
  validity = function(object) {
    rate <- object@rate
    if (length(rate) != 1) {
      "significance must be a scalar"
    } else if (!is.probability(rate)) {
      "significance must be a probability"
    } else {
      TRUE
    }
  }
)


##' Define a later single-arm response rate study
##'
##' The study succeeds if the observed response rate is at least \code{rate}.
##'
##' @param size Number of patients.
##' @param rate Response rate to be achieved, between 0 and 1.
##' @return An object of class \code{oneArmResponseRate}.
##' @seealso \code{\link{new.singleArm}} for the initial data.
##' @examples
##' new.oneArmResponseRate(size = 100, rate = 0.43)
##' @export new.oneArmResponseRate
new.oneArmResponseRate <- function(size, rate) {
  new("oneArmResponseRate",
    size = new("oneWayStudySize", size = size),
    rate = rate
  )
}
