#' Calculates/extracts relevant information criteria for \pkg{asreml} fitted models
#'
#' @description
#' This function provides the log-likelihood values for ML and REML and
#' calculates the Akaike and Bayesian (Schwarz) information
#' criteria (AIC and BIC) using the original definition. These calculations consider
#' \eqn{q}, the number of non-zero (unbounded) and unique
#' (not constrained) variance components from the object.
#'
#' @param object An \pkg{asreml} object with the fitted model (default = \code{NULL}).
#' @param scale A numeric value used to re-scale the variance matrix of the
#' estimated fixed effects (to ensure numerical stability of a log-determinant)
#' (default = \code{1}).
#'
#' @return A list with the following components:
#' \itemize{
#'   \item{\code{loglik}}: The ML log-likelihood value from \code{object}.
#'   \item{\code{loglikREML}}: The REML log-likelihood value from \code{object}.
#'   \item{\code{p}}: The number of fixed effects coefficients.
#'   \item{\code{q}}: The number of unique non-zero variance parameters.
#'   \item{\code{b}}: The number of variance parameters that are fixed (at boundary) or constrained (these are not counted in the AIC or BIC calculations).
#'   \item{\code{aic}}: Akaike Information Criteria.
#'   \item{\code{bic}}: Bayesian Information Criteria.
#' }
#'
#' @keywords internal
#'
#' @examples
#' \dontrun{
#' asreml::asreml.options(Cfixed = TRUE)   # set asreml options
#' wheat <- asreml::wheat                  # read data
#' fm0 <- asreml::asreml(yield ~ 1,
#'               random = ~ Variety + Row + Column,
#'               data = wheat)
#' testV <- ASRtriala:::ic.asreml(fm0)
#' c(testV$aic, testV$bic)
#' }
#'
ic.asreml <- function(object = NULL, scale = 1) {
  if (!is(object, "asreml")) {
    stop('Object needs to be of class asreml')
  }
  Cfixed2 <- object$Cfixed
  if (is.null(Cfixed2)) {
    stop('Need to use Cfixed = TRUE in asreml.options()')
  }
  if (!is(Cfixed2, "dspMatrix")) {
    Cfixed2 <- as.matrix(Cfixed2)
  }
  logl2 <- object$loglik
  blue <- summary(object, coef=TRUE)$coef.fixed
  vc <- summary(object)$varcomp
  resdf <- object$nedf
  which.blue <- !is.na(blue[, "z.ratio"])
  p.02 <- sum(which.blue)
  q.02 <- sum(!(vc$bound == "F" | vc$bound == "B"))
  b.02 <- sum(  vc$bound == "F" | vc$bound == "B")
  logdet2 <- log(prod(svd(as.matrix(scale*Cfixed2[which.blue, which.blue]))$d))
  loglik <- logl2 - logdet2/2
  aic <- -2*logl2 + 2*q.02
  bic <- -2*logl2 + log(resdf)*q.02
  return(list(loglikML = loglik, loglikREML = logl2,
              p = p.02, q = q.02, b = b.02,
              aic = aic, bic = bic
              ))
}
## Future documentation for Verbilas decomposition:
