#' Internal routine to calculate goodness-of-fit statistics for single trial analyses
#'
#' Internal routine that calculates goodness-of-fit statistics for an specific
#' fitted model provided as input. See "value" for the list of returned statistics.
#'
#' @param object An object of class \code{asreml} with model fit (default = \code{NULL}).
#' @param solution A data frame with the random effect solutions from ASReml-R fit
#' (BLUPs) (required to calculate h2.pev) (default = \code{NULL}).
#' @param preds A data frame with the predictions for genotypes (required to calculate
#' Aopt, and logDopt) (default = \code{NULL}).
#' @param gen A character with name of the column in \code{data} with the genotypes
#' (or treatments) (default = \code{NULL}).
#'
#' @return A data frame with goodness-of-fit statistics for evaluated model.
#' \itemize{
#'  \item{\code{n.vc}}: The number of variance components in the model.
#'  \item{\code{logL}}: The log-likelihood value.
#'  \item{\code{AIC}}: Akaike information criteria.
#'  \item{\code{BIC}}: Bayesian information criteria.
#'  \item{\code{Aopt}}: A-optimality value on predictions.
#'  \item{\code{logDopt}}: The logarithm of D-optimality value on predictions.
#'  \item{\code{h2.vc}}: The heritability based on variance components.
#'  \item{\code{h2.pev}}: The heritability based on predictor error variance
#'  (only for genotypes 'random').
#' }
#'
#' @details
#' Heritabilities are calculated as follows:
#'
#' \deqn{h2.vc = \sigma^2_g / \sigma^2_p}
#'
#' where: \eqn{\sigma^2_g} is the genotypic variance and \eqn{\sigma^2_p} is the
#' total phenotypic variance.
#'
#' \deqn{h2.pev = 1 - mean(std.error^2) / \sigma^2_g}
#'
#' where: \eqn{std.error} is the average of the standard errors (SE) for random effects
#' and \eqn{\sigma^2_g} is the genotypic variance.
#'
#' @keywords internal
stats.single <- function(object = NULL, solution = NULL, preds = NULL, gen = NULL){
  if (!is.null(object)){
    if(!is(object, "asreml")){
      stop("\'object' should be of class \'asreml'.")
    }
  } else {
    stop('No single-site fitted model provided.')
  }
  if (!is.null(solution)) {
    if (!is.data.frame(solution)) {
      stop("Object \'solution' should be of class \'data.frame'.")
    }
  }
  if (!is.null(preds)) {
    if (!is.list(preds)) {
      stop("Object \'preds' should be of class \'data.frame'.")
    }
  }
  ss <- summary(object)
  vc <- summary(object)$varcomp
  if (is.null(solution)) {
    h2.pev <- NA
    h2.vc <- NA
  }
  if (!is.null(solution)) {
    sol.gen <- as.data.frame(solution[grep(gen, rownames(solution)),])
    if (nrow(sol.gen) == 0) {
      stop(paste0("No genotype column with name'", gen, "' found."))
    }
    var.gen <- vc[grep(gen, rownames(vc)), 1]
    h2.pev <- 1 - mean(sol.gen$std.error^2)/(1*var.gen)
    vctemp <- vc[vc$bound!='F' & vc$bound!='U', 1]
    h2.vc <- var.gen/sum(vctemp)
  }
  if (!is.null(preds)) {
      pvals <- preds$pvals
      vcov <- as.matrix(preds$vcov)
      sel <- matrix(1, ncol=1, nrow = length(pvals$predicted.value))
      sel[is.na(pvals$predicted.value),] <- 0
      vcov <- vcov[sel == 1, sel == 1]
      Aopt <- mean(diag(vcov))
      logDopt <- determinant(vcov, logarithm = T)$modulus[1]
  }
  if (is.null(preds)) {
    Aopt <- NA; logDopt <- NA
  }
  i.criteria <- ic.asreml(object = object, scale = 1)
  n.vc <- as.integer(attributes(ss$bic)$parameters)
  return(list(n.vc = n.vc, logL = i.criteria$loglikREML,
              AIC = i.criteria$aic,
              BIC = i.criteria$bic,
              Aopt = Aopt, logDopt = logDopt,
              h2.vc = h2.vc, h2.pev = h2.pev))
}
