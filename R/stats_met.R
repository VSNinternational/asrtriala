#' Internal routine to calculate goodness-of-fit statistics for multi-environment
#' trial (MET) analyses.
#'
#' @param object An object of class \code{asreml} with model fit (default = \code{NULL}).
#'
#' @return A data frame with goodness-of-fit statistics for evaluated model.
#' \itemize{
#'  \item{\code{n.vc}}: number of variance components in the model.
#'  \item{\code{logL}}: log-likelihood.
#'  \item{\code{AIC}}: Akaike information criteria.
#'  \item{\code{BIC}}: Bayesian information criteria.
#' }
#'
#' @keywords internal
stats.met <- function(object = NULL){
  if (!is.null(object)) {
    if(!is(object, "asreml")) {
      stop("\'object' should be of class \'asreml'.")
    }
  } else {
    stop('No MET fitted model provided.')
  }
  ss <- summary(object)
  n.vc <- as.integer(attributes(ss$bic)$parameters)
  logL <- ss$loglik
  AIC <- ss$aic
  BIC <- ss$bic
  return(list(n.vc = n.vc, logL = logL, AIC = AIC, BIC = BIC))
}
