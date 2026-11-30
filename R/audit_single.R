#' Audits single trials and returns statistics and field layout plots
#'
#' @description Evaluates and verifies data from a single field trial. The aim
#'   is to assess the quality of the information via simple exploratory data
#'   analyses.
#'
#' @param data A data frame with all relevant columns and phenotypic responses
#'   to be used (default = \code{NULL}).
#' @param gen A character with name of the column in \code{data} with the
#'   genotypes (or treatments) (default = \code{NULL}).
#' @param resp A character with name of the numeric variable in \code{data} with
#'   the response variable (default = \code{NULL}).
#' @param check A character (optional) with name of the column in \code{data}
#'   with the checks/controls (0: for test lines, 1: for check/controls)
#'   (default = \code{NULL}).
#' @param rep A character (optional) with name of the column in \code{data} with
#'   the replications (default = \code{NULL}).
#' @param ibk A character (optional) with name of the column in \code{data} with
#'   the incomplete blocks (default = \code{NULL}).
#' @param row A character (optional) with name of the column in \code{data} with
#'   the row positions of each experimental unit (default = \code{NULL}).
#' @param col A character (optional) with name of the column in \code{data} with
#'   the column positions of each experimental unit (default = \code{NULL}).
#' @param cov1 A character (optional) with name of the numeric variable in
#'   \code{data} to be considered as a covariate (default = \code{NULL}).
#' @param cov2 A character (optional) with name of the numeric variable in
#'   \code{data} to be considered as a second covariate (default = \code{NULL}).
#' @param trial.plot If \code{TRUE} a plot with the field layout is displayed
#'  (default = \code{TRUE}).
#' @param type.label A character with the type of label to be displayed on the
#'   field plot. Options are \code{"character"}, \code{"level.number"} and
#'   \code{"none"} (default = \code{"none"}).
#' @param message If \code{TRUE} diagnostic messages are printed on screen
#'   (default = \code{TRUE}).
#'
#' @return
#' \itemize{
#'   \item{\code{gen.inc}} A matrix with the incidence of genotypes by replication.
#'   \item{\code{check.inc}} A matrix with the incidence of checks and test lines by replication.
#'   \item{\code{trial.stats}} A data frame with summary statistics for the trial.
#'   \item{\code{gen.stats}} A data frame with summary statistics by genotype.
#'   \item{\code{rep.stats}} A data frame with summary statistics by replication.
#'   \item{\code{trial.plot}} A plot with the field layout.
#' }
#'
#' @details Reported incidence matrices are cross-classifying tables with the
#' count of each genotype (or check) by replication (if provided).
#'
#' Statistics reported include basic summary statistics together with the count
#' of missing values (\code{NA}) and coefficient of variation (\code{CVp}, in
#' percentage).
#'
#' Only observations with non-missing \code{gen} identifiers are used to
#' calculate statistics. Recall \code{NA} records might be generated if
#' \link{fill.grid} is used.
#'
#' Field layout plot (\code{$trial.plot}) is only presented for those trials
#' with row and column coordinates provided. Here, the grey squares represent
#' missing information (\code{NA}).
#'
#' @export audit.single
#'
#' @examples
#' st.data <- pheno.wheat[pheno.wheat$location == "Alliance",]
#' head(st.data)
#' ck.test <- audit.single(
#'   data = st.data, gen = "gen", check = "check",
#'   row = "row", col = "col", ibk = "ibk",
#'   rep = "rep", resp = "yield", type.label = "level.number")
#' ls(ck.test)
#' head(ck.test$gen.inc)
#' ck.test$check.inc
#' head(ck.test$gen.stats, 10)
#' ck.test$trial.plot
#'
audit.single <- function(data=NULL, gen=NULL, resp=NULL, check=NULL, rep=NULL, ibk=NULL,
                         row=NULL, col=NULL,  cov1=NULL, cov2=NULL, trial.plot = TRUE,
                         type.label = c("none", "character", "level.number"),
                         message = TRUE) {
  .argument_class(.data = message, .class = "logical")
  .argument_class(.data = data, .class = "data.frame")
  data <- droplevels(data)
  type.label = match.arg(type.label)
  .variable_class(.data = data, .mandatory = TRUE, .variable = gen,
              .class = "factor", .class.action = "message", .message = message)
  .variable_class(.data = data, .mandatory = TRUE, .variable = resp,
              .class = "numeric", .class.action = "stop", .message = message)
  .variable_class(.data = data, .variable = check, .class = "factor",
              .class.action = "message", .message = message)
  if( !is.null(check) & message ) {
    check.check_(data_ = data, check_ = check, action_ = "message")
  }
  .variable_class(.data = data, .variable = rep, .class = "factor",
              .class.action = "message", .message = message)
  .variable_class(.data = data, .variable = ibk, .class = "factor",
              .class.action = "message", .message = message)
  .variable_class(.data = data, .variable = row, .class = "factor",
              .class.action = "message", .message = message)
  .variable_class(.data = data, .variable = col, .class = "factor",
              .class.action = "message", .message = message)
  .variable_class(.data = data, .variable = cov1, .class = "numeric",
              .class.action = "message", .message = message)
  .variable_class(.data = data, .variable = cov2, .class = "numeric",
              .class.action = "message", .message = message)
  if( length(unique(data[[gen]])) < 2 & message ) {
    message("There is only one level of factor \'gen'.")
  }
  if (!is.null(rep)){
    if (length(unique(data[[rep]])) < 2 & message) {
      message("There is only one level of factor \'rep'. Dropped from audit.")
      rep <- NULL
    }
  }
  if (!is.null(ibk)){
    if(length(unique(data[[ibk]])) < 2 & message) {
      message("There is only one level of factor \'ibk'. Dropped from audit.")
      ibk <- NULL
    }
  }
  if (!is.null(row)){
    if(length(unique(data[[row]])) < 2 & message) {
      message("There is only one level of factor \'row'. Dropped from audit.")
      row <- NULL
    }
  }
  if (!is.null(col)){
    if(length(unique(data[[col]])) < 2 & message) {
      message("There is only one level of factor \'col'. Dropped from audit.")
      col <- NULL
    }
  }
  out = list()
  if( !is.null(row) & !is.null(col) ) {
    if(message) {
      check.grid_(data_ = data, row_ = row, col_ = col)
    }
    if (trial.plot) {
      trial.plot <-
        ggplot(data, aes(!!as.name(col), !!as.name(row), fill = !!as.name(resp))) +
        geom_tile(colour = "white") + theme_test() +
        scale_fill_gradientn(colours = (topo.colors(1000, rev = TRUE)[100:1000]))
      if( type.label == "character" ) {
        trial.plot <- trial.plot +
          geom_text(aes(label = as.character(!!as.name(gen))), color = "black",
                    size = 3)
      }
      if( type.label == "level.number" ) {
        trial.plot <- trial.plot +
          geom_text(aes(label = as.numeric(as.factor(!!as.name(gen)))), color = "black",
                    size = 3)
      }
      out$trial.plot <- trial.plot ; rm(trial.plot)
    }
  } else {
    if(message) {
      message("No spatial coordinates (\'row' or \'col') provided.")
    }
  }
  rm.factor = complete.cases(data[[gen]])
  data = data[rm.factor, ]
  out$gen.stats <- by.stats_(data_ = data, index_ = gen, var_ = resp)
  if( !is.null(rep) ) {
    out$rep.stats <- by.stats_(data_ = data, index_ = rep, var_ = resp)
  }
  out$trial.stats <- by.stats_(data_ = data, index_ = NULL, var_ = resp)
  out$trial.stats <- out$trial.stats[,-1]
  if(!is.null(cov1)) {
    out$cov1.stats <- by.stats_(data_ = data, index_ = NULL, var_ = cov1)
  }
  if(!is.null(cov2)) {
    out$cov2.stats <- by.stats_(data_ = data, index_ = NULL, var_ = cov2)
  }
  data <- data[!is.na(data[[resp]]),]
  if(!is.null(rep)) {
    gen.inc <- table(data[[gen]], data[[rep]], useNA = "no", dnn = c("genotype", "rep"))
    if(!is.null(check)) {
      data.checks <- data[data[[check]] == 1, ]
      check.names <- unique(data.checks[[gen]])
      tmp.inc <- gen.inc[!rownames(gen.inc) %in% check.names,]
    } else {
      tmp.inc <- gen.inc
    }
    if( any(tmp.inc > 1) & message) {
      wrong.inc <- apply(tmp.inc, 1, function(x) any(x > 1))
      message(paste0("The following test genotypes are in more than one unit per replication: ",
                     paste0(names(wrong.inc)[wrong.inc], collapse = ", ")))
    }
    if( any(rowSums(gen.inc) == 0) & message) {
      message("Some genotypes have no response values (only NAs).")
    }
    out$gen.inc <- gen.inc ; rm(gen.inc, tmp.inc)
  }
  if( !is.null(check) & !is.null(rep) ) {
    out$check.inc <- table(data[[check]], data[[rep]], useNA = "no", dnn = c("check", "rep"))
  }
  return(out)
}
