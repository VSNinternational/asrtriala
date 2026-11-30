#' Enhances factor analytic (FA) outputs from a model fitted under the \link{fit.met} function
#'
#' Takes the object of multi-environment trial (MET) analysis fitted
#' with a factor analytic (FA) structure of order \eqn{k}
#' from the function \link{fit.met} and generates additional enhanced output
#' for detailed interpretation of genotype-by-environment interaction.
#'
#' @param mod.met An object from \link{fit.met} fitted with an FA structure of any order
#' (default = \code{NULL}).
#' @param gen.id A character with the level of the genotype to be reported/displayed
#' (default will be the first genotype level in alphanumeric order).
#' @param factor.loading A numeric value with dimension or factor to report/display (maximum is
#' order \eqn{k}) (default = \code{1}).
#' @param type.resp A character with the type of response to consider for reporting/displaying. Options are:
#' \code{"prediction"} or \code{"blup"} (default = \code{"prediction"}).
#' @param type.plot A character with the type of plot to generate. Options are: \code{"regression.plot"}
#' or \code{"added.plot"} (default = \code{"regression.plot"}).
#' @param rotation A character indicating the type of FA rotation to be implemented. Options are
#' \code{"none"}, \code{"svd"}, or \code{"varimax"} (default = \code{"none"}).
#' @param trend A character indicating whether the trend line should be based on the
#' fitting of a linear regression to the data shown (\code{"regression"}, solid line),
#' or based on the estimated BLUP coefficient from the linear mixed model supplied
#' (\code{"coefficient"}, dashed line) (default = \code{"regression"}).
#' @param center.y.axis If \code{TRUE} the reference line y = 0 will centred on displayed plot (default = \code{FALSE}).
#' @param legend.position A character indicating the position for the legend in the displayed plot.
#' Options are: \code{"bottom"}, \code{"top"}, \code{"left"}, \code{"right"}, \code{"none"}, or the
#' vector of coordinates (such as: \code{c(0.95,0.05)} for \eqn{x} and \eqn{y}, respectively)
#' (default = \code{"none"}).
#' @param trial.label It \code{TRUE} the labels of trials will be presented in the plot (default = \code{TRUE}).
#' @param plot If \code{TRUE} the plot is generated, otherwise,
#' only data is returned (default = \code{TRUE}).
#' @param message If \code{TRUE} diagnostic messages are printed on screen (default = \code{TRUE}).
#'
#' @details
#' There are multiple regressions implicit in the FA model, and the two types of plots
#' generated in this function are: a) regression plot, corresponding to the total blup/prediction
#' against a given factor loadings, or b) added variable plot, corresponding to the
#' partial (or differential) contribution of that given factor loadings
#' to the blup/prediction against its factor loadings.
#'
#' Further descriptions of the FA models can be found in the \pkg{asreml} manual,
#' and statistical details on the factor analytic (FA) model can be found in
#' Smith \emph{et al.} (2001).
#'
#' This function provides individual plots, but these can be later bundled.
#'
#' @return
#' \itemize{
#'   \item{\code{fa.plot}}: A plot of loading against the requested response and plot type.
#'   \item{\code{fa.gen}}: A data frame with relevant information from corresponding genotype, used to create the report/display. Columns identified as \code{df} correspond to the differential contribution.
#'   \item{\code{comp.gen}}: A data frame with the component (slope or coefficient) associated with the selected genotype.
#'   \item{\code{comp.gen.rot}}: A data frame with the rotated component (slope or coefficient) associated with the selected genotype.
#'   \item{\code{fa.loadings}}: The loadings of each factor.
#'   \item{\code{fa.loadings.rot}}: The rotated loadings of each factor.
#'   \item{\code{cum.var}}: The cumulative variance (in percentage) explained by each factor.
#'   \item{\code{cum.var.trial}}: The cumulative variance (in percentage) explained by each factor in each site.
#'   \item{\code{cum.var.rot}}: The cumulative variance (in percentage) explained by each factor using rotated loadings (if applicable).
#'   \item{\code{cum.var.trial.rot}}: The cumulative variance (in percentage) explained by each factor in each site using rotated loadings (if applicable).
#' }
#'
#' @export fa.summary
#'
#' @references Smith, A., B.R. Cullis, and R. Thompson. 2001. Analysing variety by
#' environment data using multiplicative mixed models and adjustments for spatial
#' field trend. \emph{Biometrics} 57(4):1138-1147.
#'
#' @examples
#' \dontrun{
#' # Obtain predictions with factor analytic of order 3.
#' met.model.fa <- fit.met(
#'   data = pheno.wheat.preds, gen = "gen", trial = "location",
#'   resp = "predicted.value", weight = "weight",
#'   type.gen = "random", type.trial = "fixed", vc.model = "fa2")
#'
#' # Basic call.
#' fa.summary(met.model.fa, factor.loading = 1, rotation = "svd")
#' fa.summary(met.model.fa, factor.loading = 2)
#'
#' # Basic call with gen.id.
#' fa.summary(met.model.fa, gen.id = "Freeman")
#'
#' # Change response type to plot and factor.
#' fa.summary(met.model.fa, gen.id = "Freeman", factor.loading = 2, type.resp = "blup")
#'
#' # Check other objects.
#' fa.sum <- fa.summary(met.model.fa, rotation = "none", gen.id = "Freeman",
#'   factor.loading = 2, type.resp = "blup")
#'
#' fa.sum$fa.plot
#' fa.sum$comp.gen            # slope coefficients
#' fa.sum$comp.gen.rot        # rotated slope coefficients
#' fa.sum$fa.loadings         # factor loadings
#' fa.sum$fa.loadings.rot     # rotated factor loadings
#' fa.sum$cum.var             # cumulative variance explained by factor loading
#' fa.sum$cum.var.rot         # cumulative variance explained based on rotated loadings
#' fa.sum$cum.var.trial       # cumulative variance explained by trial
#' fa.sum$cum.var.trial.rot   # cumulative variance explained by trial based on rotated loadings
#' }
fa.summary <- function(
    mod.met = NULL, gen.id = NULL, factor.loading = 1,
    type.resp = c('prediction', 'blup') ,
    type.plot = c('regression.plot', "added.plot"),
    rotation = c('none', 'svd', 'varimax'),
    trend = c("regression", "coefficient"),
    center.y.axis = FALSE,
    legend.position = 'none',
    trial.label = TRUE,
    plot = TRUE,
    message = TRUE){
  type.resp = match.arg(type.resp)
  type.plot = match.arg(type.plot)
  rotation <- match.arg(rotation)
  trend <- match.arg(trend)
  .argument_class(.data = center.y.axis, .class = "logical")
  .argument_class(.data = trial.label, .class = "logical")
  .argument_class(.data = message, .class = "logical")
  .argument_class(.data = mod.met, .class = "list")
  trial <- names(mod.met$predictions)[1]
  gen <- names(mod.met$predictions)[2]
  if( !is.null(gen.id) ) {
    if( !is.character(gen.id) ) {
      stop("The argument \'gen.id' should be of class character.")
    }
    if( !gen.id %in% unique(mod.met$predictions[[gen]]) ) {
      stop("The provided level for \'gen.id' is not present in the \'fit.met' object provided.")
    }
  } else {
    gen.id <- as.character(unique(mod.met$predictions[[gen]])[1])
    if (message){
      message(paste0("No genotype id has been supplied for the plot, the level \'", gen.id, "' will be used."))
    }
  }
  if( !is.numeric(factor.loading) ) {
    stop("\'factor.loading' should be of class \'numeric'.")
  }
  if( factor.loading > ncol(mod.met$fa.loadings) ) {
    stop("The provided value of \'factor.loading' exceeds the number of factors present in the \'fit.met' object provided.")
  }
  fa.loadings <- mod.met$fa.loadings
  n.trials <- nrow(fa.loadings)
  fa.order <- ncol(fa.loadings)
  pvals <- as.data.frame(mod.met$predictions)
  BLUP <- mod.met$blups
  BLUP <- BLUP[grep(pattern = "fa(", x = rownames(BLUP), fixed = TRUE), ]
  if (trend == "coefficient"){
    if (type.resp == "prediction"){
      intercept <- mean(pvals$predicted.value, na.rm = TRUE)
    }
    if (type.resp == "blup"){
      intercept <- mean(BLUP[,"solution"], na.rm = TRUE)
    }
  }
  pred.gen <- pvals[pvals[[gen]] %in% gen.id, ]
  prefix <- strsplit(x = rownames(BLUP)[1], split = "_")[[1]][1]
  composite.names <-
    paste0(prefix, "_", pred.gen[[trial]], ":", gen, "_", gen.id)
  component.names <-
    paste0(prefix, "_Comp", 1:ncol(mod.met$fa.loadings), ":", gen, "_", gen.id)
  comp.gen <- BLUP[rownames(BLUP) %in% component.names, ]
  sel.gen.blup <- BLUP[rownames(BLUP) %in% composite.names, ]
  fa.frame <- data.frame(
    pred.gen[,1:3], blup.value = sel.gen.blup[,1]
  )
  comp.gen.rot <- comp.gen
  fa.loadings.rot <- fa.loadings
  if (fa.order > 1) {
    if (rotation == 'varimax') {
      ss <- varimax(fa.loadings)
      fa.loadings.rot <- ss$loadings[]
      comp.gen.rot$solution <- c(comp.gen.rot$solution %*% ss$rotmat)
    }
    if (rotation == 'svd') {
      ss <- svd(fa.loadings)
      fa.loadings.rot <- -fa.loadings %*% ss$v
      comp.gen.rot$solution <- c(-comp.gen.rot$solution %*% ss$v)
    }
    if (rotation != 'none') {
      comp.gen.rot <- comp.gen.rot[, "solution", drop = FALSE]
      comp.gen.rot$std.error <- NA
      comp.gen.rot$z.ratio <- NA
    }
  }
  colnames(fa.loadings.rot) <- colnames(fa.loadings)
  cum.var <- matrix(NA, ncol = 2, nrow = fa.order)
  den <- sum(diag(mod.met$vcov.g))
  for (j in 1:fa.order) {
    cum.var[j, 1] <- 100 * sum(diag(fa.loadings[, j] %*% t(fa.loadings[, j])))/den
    cum.var[j, 2] <- 100 * sum(diag(fa.loadings[, 1:j] %*% t(fa.loadings[, 1:j])))/den
  }
  rownames(cum.var) <- colnames(fa.loadings)
  colnames(cum.var) <- c('var.exp%', 'cum.var.exp%')
  cum.var.rot <- matrix(NA, ncol = 2, nrow = fa.order)
  for (j in 1:fa.order) {
    cum.var.rot[j, 1] <- 100 * sum(diag(fa.loadings.rot[, j] %*% t(fa.loadings.rot[, j])))/den
    cum.var.rot[j, 2] <- 100 * sum(diag(fa.loadings.rot[, 1:j] %*% t(fa.loadings.rot[, 1:j])))/den
  }
  rownames(cum.var.rot) <- colnames(fa.loadings.rot)
  colnames(cum.var.rot) <- c('var.exp%', 'cum.var.exp%')
  cum.var.trial <- matrix(0, nrow = n.trials, ncol = fa.order + 1)
  for (i in 1:fa.order) {
    cum.var.trial[,i] <- 100 * diag(fa.loadings[, i] %*% t(fa.loadings[, i]))/
      diag(mod.met$vcov.g)
  }
  if (fa.order == 1) {
    cum.var.trial[, fa.order + 1] <- cum.var.trial[, fa.order]
  } else {
    cum.var.trial[, fa.order + 1] <- rowSums(cum.var.trial[, 1:fa.order])
  }
  colnames(cum.var.trial) <- c(colnames(fa.loadings),'cum.var.exp%')
  rownames(cum.var.trial) <- rownames(fa.loadings)
  cum.var.trial.rot <- matrix(0, nrow = n.trials, ncol = fa.order + 1)
  for (i in 1:fa.order) {
    cum.var.trial.rot[,i] <- 100 * diag(fa.loadings.rot[, i] %*% t(fa.loadings.rot[, i]))/
      diag(mod.met$vcov.g)
  }
  if (fa.order == 1) {
    cum.var.trial.rot[, fa.order + 1] <- cum.var.trial.rot[, fa.order]
  } else {
    cum.var.trial.rot[, fa.order + 1] <- rowSums(cum.var.trial.rot[, 1:fa.order])
  }
  colnames(cum.var.trial.rot) <- c(colnames(fa.loadings.rot),'cum.var.exp%')
  rownames(cum.var.trial.rot) <- rownames(fa.loadings.rot)
  if(rotation != 'none') {
    plot.loadings <- fa.loadings.rot
    plot.comp <- comp.gen.rot
    plot.var <- cum.var.rot
  } else {
    plot.loadings <- fa.loadings
    plot.comp <- comp.gen
    plot.var <- cum.var
  }
  fa.contribution <- sapply(1:fa.order, function(i) plot.loadings[, i] * plot.comp$solution[i] )
  colnames(fa.contribution) <- paste0('dfa', 1:fa.order, sep = '')
  xlab <- paste0('Factor ', factor.loading, ' (', round(plot.var[factor.loading, 1], 2), '%)' )
  fa.frame$x.value <- plot.loadings[, factor.loading]
  if (type.resp == 'prediction') {
    ylab <- 'Predicted Values'
    fa.frame$y.value <- fa.frame$predicted.value
  }
  if (type.resp == 'blup') {
    ylab <- 'BLUP Values'
    fa.frame$y.value <- fa.frame$blup.value
  }
  if(type.plot == 'added.plot') {
    ylab <- paste0(ylab, ' - Added Variable', sep = '')
    fa.contribution[, factor.loading] <- 0
    fa.frame$y.value <- fa.frame$y.value - rowSums(fa.contribution)
  }
  if (plot) {
    fa.plot <-
      ggplot(fa.frame) +
      theme(
        legend.position = legend.position,
        panel.grid.major = element_blank(),
        panel.background = element_rect(fill = "#EBEBEB")) +
      guides(colour = guide_legend(nrow = 4), shape = "none")+
      labs(colour = trial)+
      labs(y = ylab, x = xlab) +
      geom_hline(yintercept = 0, color = "white", linetype = "dashed")
    if(center.y.axis){
      max.abs.y <- max(abs(fa.frame$y.value))
      fa.plot <-
        fa.plot +
        coord_cartesian(ylim = c(-max.abs.y, +max.abs.y))
    }
    if (trend == "regression"){
      fa.plot <-
        fa.plot +
        geom_smooth(aes(y = y.value, x = x.value), formula = 'y ~ x',
                    col = "#0072B2", method = "lm", linewidth = 0.8, se = FALSE)
    }
    if (trend == "coefficient"){
      fa.plot <-
        fa.plot +
        geom_abline(slope = plot.comp$solution[factor.loading],
                    intercept = intercept, col = "#0072B2", linetype = "longdash", linewidth = 0.8)
    }
    if (legend.position != "none"){
      fa.plot <-
        fa.plot +
        geom_point(aes(y = y.value, x = x.value, fill = !!as.name(trial)), shape = 21)
    } else {
      fa.plot <-
        fa.plot +
        geom_point(aes(y = y.value, x = x.value), fill = "white", color = "black", shape = 21)
    }
    if (trial.label){
      fa.plot <-
        fa.plot +
        geom_text(aes(y = y.value, x = x.value, label = !!as.name(trial)), color = "#6495ED",
                  hjust = 0.5, vjust = 1.7, size = 3.5)
    }
  }
  fa.frame[["predicted.value"]] <- NULL
  fa.frame[["blup.value"]] <- NULL
  fa.frame[["intercept"]] <- ifelse(trend == "coefficient", intercept, NA_real_)
  fa.frame[["slope"]] <- ifelse(trend == "coefficient", plot.comp$solution[factor.loading], NA_real_)
  output <- list(
    fa.gen = fa.frame,
    comp.gen = comp.gen,
    comp.gen.rot = comp.gen.rot,
    fa.loadings = fa.loadings,
    fa.loadings.rot = fa.loadings.rot,
    cum.var = cum.var,
    cum.var.trial = cum.var.trial,
    cum.var.rot = cum.var.rot,
    cum.var.trial.rot = cum.var.trial.rot
  )
  if (plot)
    output$fa.plot <- fa.plot
  return(output)
}
