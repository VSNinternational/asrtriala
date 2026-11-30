#' Audits MET data and returns several statistics
#'
#' @description Jointly evaluates and verifies data originated from several
#' field trials. The aim is to assess the quality of the information via simple
#' exploratory data analysis.
#'
#' @param data A data frame with all relevant variables that are to be used in
#'   further MET modeling (default = \code{NULL}).
#' @param trial A character with name of the column in \code{data} with the
#'   trial (or environments) (default = \code{NULL}).
#' @param gen A character with name of the column in \code{data} with the
#'   genotypes (or treatments) (default = \code{NULL}).
#' @param resp A character with name of the numeric variable in \code{data} with
#'   the response variable (default = \code{NULL}).
#' @param message If \code{TRUE} diagnostic messages are printed on screen
#'   (default = \code{TRUE}).
#'
#' @return
#' \itemize{
#'   \item{\code{gen.inc}}: A symmetric matrix with the incidence (or connectivity) of genotypes (treatments) by trial.
#'   \item{\code{gen.inc.perc}}: A symmetric matrix with the representation of \code{gen.inc} in percentage. It is calculated relative to the total number of genotypes.
#'   \item{\code{met.stats}}: A data frame with summary statistics by trial.
#' }
#'
#' @export audit.met
#'
#' @examples
#' aud <- audit.met(data = pheno.wheat.preds, trial = "location",
#'           gen = "gen", resp = "predicted.value")
#' aud$gen.inc
#' aud$gen.inc.perc
#' aud$met.stats
#'
audit.met <- function(data = NULL, trial = NULL, gen = NULL, resp = NULL, message = TRUE) {
  .argument_class(.data = message, .class = "logical")
  .argument_class(.data = data, .class = "data.frame")
  data <- droplevels(data)
  .variable_class(.data = data, .mandatory = TRUE, .variable = gen,
              .class = "factor", .class.action = "message", .message = message)
  .variable_class(.data = data, .mandatory = TRUE, .variable = trial,
              .class = "factor", .class.action = "message", .message = message)
  .variable_class(.data = data, .mandatory = TRUE, .variable = resp,
              .class = "numeric", .class.action = "stop")
  out <- list()
  out$met.stats <- by.stats_(data_ = data, index_ = trial, var_ = resp)
  if( any(out$met.stats$n == 0) ) {
    message("One or more trials have zero valid numeric values on \'resp'.")
  }
  ratio <- max(out$met.stats$sd, na.rm = T)^2/min(out$met.stats$sd, na.rm = T)^2
  if (ratio > 5 & message) {
    message("The ratio of max to min variance of \'resp' is greater than 5. Consider checking your data.")
  }
  data <- data[!is.na(data[[resp]]),]
  s <- length(unique(data[[trial]]))
  inc <- as.matrix(table(data[[gen]], data[[trial]]))
  for (i in 1:s) {
    inc[inc[,i]>0,i] <- 1
  }
  inc <- crossprod(inc)
  class(inc) <- "integer"
  if (min(inc, na.rm = TRUE) < 5 & message) {
    message('Some pairs of trials have have less than 5 genotypes in common. Hence, your analysis might be unstable. Check $gen.inc for more information.')
  }
  out$gen.inc <- inc
  out$gen.inc.perc <- round(out$gen.inc/length(unique(data[[gen]])) * 100, 2)
  return(out)
}
