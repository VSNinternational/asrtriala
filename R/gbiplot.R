#' Produces a general biplot
#'
#' @description Generates a biplot for multivariate, multi-trait or multi-environment data with vectors
#' and units based on Principal Component Analyses (PCA). It reads data with a column that
#' identifies the biplot vectors (e.g., traits or environments), another for units
#' (e.g., genotypes), and a column with the response variable (e.g., predicted values from an MET
#' analysis).
#'
#' If the matrix of variance-covariance between vectors is provided (this is recommended for
#' two-stage MET analyses) this will be used to define principal components.
#' Missing data is accepted
#' but an imputation will be implemented (see \code{impute.method} for more details).
#'
#' @param data A data frame with all relevant variables to be used for generating
#' a biplot including vectors, units and response (default = \code{NULL}).
#' @param pcs A vector with two values indicating the index of principal components to be plotted.
#' If the vector does not have exactly two values, the data is returned, but no plot is generated
#' (default = \code{c(1,2)}).
#' @param vector A character with name of the column in \code{data} with the
#' vectors (default = \code{NULL}).
#' @param unit A character with name of the column in \code{data} with the units
#' (default = \code{NULL}).
#' @param resp A character with name of the numeric variable in \code{data} with the
#' response variable (default = \code{NULL}).
#' @param vcov.g A symmetric matrix with variance-covariance estimates among vectors
#' (default = \code{NULL}).
#' @param scale If \code{TRUE} the PCA analysis will use a scaled response variable
#' (i.e., correlation matrix), otherwise a variance-covariance matrix is used
#' (as provided or calculated) (default = \code{TRUE}).
#' @param vector.arrow If \code{TRUE} vector arrow will be displayed in the plot
#' (default = \code{TRUE}).
#' @param vector.label If \code{TRUE} vector labels will be displayed in the plot
#' (default = \code{TRUE}).
#' @param unit.label If \code{TRUE} unit labels will be displayed in the plot
#' (default = \code{FALSE}).
#' @param groups A vector of class factor that will be used to define different colours for units in the plot.
#' It must follow the same order as the units in data (default = \code{NULL}).
#' @param impute.method A character indicating which imputation method should be used
#' to complete \code{resp} if any value is missing. See library \code{mice} for further information and options for
#' imputation methods (default = \code{NULL}; linear regression predicted values).
#' @param audit If \code{TRUE} \link{audit.met} is executed for extra diagnostics (default = \code{TRUE}).
#' @param plot If \code{TRUE} a biplot should be returned (default = \code{TRUE}).
#' @param message If \code{TRUE} diagnostic messages are printed on screen
#' (default = \code{TRUE}).
#'
#' @return A graphical output with biplot generated.
#'
#' @export gbiplot
#'
#' @examples
#' \dontrun{
#' # Get predictions with factor analytic of order 3.
#' met.model.fa <- fit.met(
#'   data = pheno.wheat.preds, gen = "gen", trial = "location",
#'   resp = "predicted.value", weight = "weight",
#'   type.gen = "random", type.trial = "fixed", vc.model = "fa3")
#'
#' # Basic call.
#' gbiplot(data = met.model.fa$predictions, pcs = 1:2, vcov.g = met.model.fa$vcov.g,
#'         vector = "location", unit = "gen", resp = "predicted.value")$biplot
#'
#' gbiplot(data = met.model.fa$predictions, pcs = 1:8, vcov.g = met.model.fa$vcov.g,
#'         vector = "location", unit = "gen", resp = "predicted.value")$coordinates |> head(20)
#'
#' # Use of non-scaled matrix.
#' gbiplot(data = met.model.fa$predictions, vcov.g = met.model.fa$vcov.g,
#'         vector = "location", unit = "gen", resp = "predicted.value",
#'         scale = FALSE)
#'
#' # Set vector and unit labels.
#' gbiplot(data = met.model.fa$predictions, vcov.g = met.model.fa$vcov.g,
#'         vector = "location", unit = "gen", resp = "predicted.value",
#'         scale = TRUE, vector.label = TRUE, unit.label = TRUE)
#' }
#'
#' @references van Buuren, S.,  K. Groothuis-Oudshoorn (2011). mice: Multivariate imputation by chained
#' equations in R. \emph{Journal of Statistical Software}, 45(3):1-67
#'
gbiplot <- function(
    data = NULL,
    pcs = c(1, 2),
    vector = NULL,
    unit = NULL,
    resp = NULL,
    vcov.g = NULL,
    scale = TRUE,
    vector.arrow = TRUE,
    vector.label = TRUE,
    unit.label = FALSE,
    groups = NULL,
    impute.method = NULL,
    audit = TRUE,
    plot = TRUE,
    message = TRUE) {
  .argument_class(.data = message, .class = "logical")
  .argument_class(.data = data, .class = "data.frame")
  if (!is.numeric(pcs))
    stop("Argument \'pcs' should be of class \'numeric'.")
  if (length(pcs) != 2 && isTRUE(plot)) {
    message("Since `length(pcs) =! 2`, `plot` is set to `FALSE`.")
    plot <- FALSE
  }
  data <- droplevels(data)
  if (!is.null(vcov.g)) {
    if (!is.matrix(vcov.g)) {
      stop("The argument \'vcov.g' should be of class \'matrix'.")
    }
  }
  .variable_class(.data = data, .mandatory = TRUE, .variable = vector,
              .class = "factor", .class.action = "stop")
  .variable_class(.data = data, .mandatory = TRUE, .variable = unit,
              .class = "factor", .class.action = "stop")
  .variable_class(.data = data, .mandatory = TRUE, .variable = resp,
              .class = "numeric", .class.action = "stop")
  if (!is.null(groups) & !is.factor(groups)){
    stop("Argument \'groups' should be of class factor.")
  }
  .argument_class(.data = scale,.class = "logical")
  .argument_class(.data = vector.label,.class = "logical")
  .argument_class(.data = unit.label,.class = "logical")
  .argument_class(.data = plot,.class = "logical")
  if (audit){
    .silence(inc <- audit.met(data = data, gen = unit, trial = vector, resp = resp, message = FALSE)$gen.inc)
    if (min(inc, na.rm = TRUE) < 5) {
      stop('Some pairs of trials have have less than 5 genotypes in common. External action required.')
    }
  }
  pctMiss <- sum(is.na(data[[resp]]))/nrow(data)
  if (pctMiss > 0 & is.null(impute.method)) {
    stop("There are missing values on the provided \'resp' variable. ",
         "Please remove the respective entries or add an imputation method ",
         "to the \'impute.method' argument (check ?mice::mice for methods) ", "
         if working directly with the library.")
  }
  tmp.formula <- as.formula(paste0(resp,  "~",  unit,  "+",  vector))
  Xmatrix <- xtabs(tmp.formula, data = data, addNA = TRUE) ; tmp.formula
  if (pctMiss > 0){
    if (message){
      message(
        paste0("Imputing missing \'resp' values using \'", impute.method, "' method."))
    }
    if (!requireNamespace('mice')){
      message("Intalling \'mice' library required for imputation.")
      utils::install.packages("mice")
    }
    .silence(data <- mice::complete(mice::mice(data = Xmatrix, method = impute.method, seed = 12)))
    tmp.formula <- as.formula(paste0("Freq~",  unit,  "+",  vector))
    Xmatrix <- xtabs(tmp.formula, data = data, addNA = TRUE) ; tmp.formula
  }
  if (nrow(Xmatrix) < 3) {
    stop("Matrix needs at least 3 units.")
  }
  if (ncol(Xmatrix) < 2){
    stop("Matrix needs at least 2 vectors (traits or environments).")
  }
  if (!is.null(vcov.g)) {
    if(!identical(rownames(vcov.g), colnames(Xmatrix))) {
      stop("Row and/or column names of \'vcov.g' do not match the levels of \'vector' variable.")
    }
  }
  if (ncol(Xmatrix) < max(pcs)) {
    message("The maximum value in `pcs` is greater than the number of levels in `vector`. ",
    "Returning all available PCs.")
    pcs <- seq_len(ncol(Xmatrix))
  }
  if(scale){
    Xmatrix <- scale(Xmatrix, center = TRUE, scale = TRUE)
    if (is.null(vcov.g)) {
      corrM <- crossprod(Xmatrix) / (nrow(Xmatrix)-1)
      if (message) {
        message('No variance-covariance matrix, obtaining a correlation matrix from data provided.')
      }
    }
    if (!is.null(vcov.g)) {
      corrM <- cov2cor(vcov.g) ; rm(vcov.g)
    }
    Peig <- eigen(corrM)
  }
  if (!scale) {
    Xmatrix <- scale(Xmatrix, center = TRUE, scale = FALSE)
    if (is.null(vcov.g)) {
      vcov.g <- crossprod(Xmatrix) / (nrow(Xmatrix)-1)
      if (message) {
        message('No variance-covariance matrix, obtaining a variance-covariance matrix from data provided.')
      }
    }
    Peig <- eigen(vcov.g)
  }
  prop.eig <- Peig$values / sum(Peig$values)
  loadings <- Peig$vectors
  PCAcoord <- as.matrix(Xmatrix) %*% as.matrix(loadings)
  colnames(PCAcoord) <- paste("PC", c(1:ncol(Xmatrix)), sep = "")
  colnames(loadings) <- paste("PC", c(1:ncol(Xmatrix)), sep = "")
  rownames(loadings) <- colnames(Xmatrix)
  PCAcoord <- as.data.frame(PCAcoord)
  loadings <- as.data.frame(loadings)
  sdev <- sqrt(Peig$values)
  loadings <- sweep(x = loadings, MARGIN = 2, sdev, FUN = "*")
  pcs <- sort(pcs)
  loadings <- loadings[, pcs, drop = FALSE]
  PCAcoord <- PCAcoord[, pcs, drop = FALSE]
  scale_factors <- sapply(seq_len(ncol(PCAcoord)), function(i) {
    max(abs(PCAcoord[, i])) / max(abs(loadings[, i]))
  })
  scale_l <- min(scale_factors)
  loadings <- loadings * scale_l * 0.75
  if (!plot) {
    return(list(coordinates = PCAcoord, loadings = loadings))
}
  major.pc <- min(pcs)
  minor.pc <- max(pcs)
  major.pc.name <- paste0("PC", major.pc)
  minor.pc.name <- paste0("PC", minor.pc)
  xlab <- paste(major.pc.name, " (", round(100 * prop.eig[major.pc], 2), '%)', sep='')
  ylab <- paste(minor.pc.name, " (", round(100 * prop.eig[minor.pc], 2), '%)', sep='')
  biplot <- ggplot() +
    geom_hline(yintercept = 0, alpha = 1, col = 'white') +
    geom_vline(xintercept = 0, alpha = 1, col = 'white') +
    scale_x_continuous(xlab, limits = c(min(PCAcoord), max(PCAcoord))) +
    scale_y_continuous(ylab, limits = c(min(PCAcoord), max(PCAcoord))) +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.background = element_rect(fill = "#EBEBEB"))
  if(unit.label){
    pca.scale.nudge <- (max(PCAcoord[2]) - min(PCAcoord[2])) * -0.02
    biplot <- biplot +
      geom_text(data = PCAcoord,
                aes(x = !!as.name(major.pc.name), y = !!as.name(minor.pc.name), label = rownames(PCAcoord)),
                alpha = 1,
                size = 2.5,
                color = '#6495ED',
                nudge_y = pca.scale.nudge)
  }
  if (vector.label) {
    load.scale.nudge <- max(max(abs(loadings[, 1])), max(abs(loadings[, 2]))) * 0.04
    biplot <- biplot +
      geom_text(data = loadings,
                aes(x = !!as.name(major.pc.name), y = !!as.name(minor.pc.name), label = colnames(Xmatrix)),
                alpha = 1,
                size = 3,
                color = '#00263E',
                nudge_x = ifelse(loadings[, 1] > 0, load.scale.nudge, -load.scale.nudge),
                nudge_y = ifelse(loadings[, 2] > 0, load.scale.nudge, -load.scale.nudge)
                )
  }
  biplot <-
    biplot +
    geom_point(data = PCAcoord,
               aes(x = !!as.name(major.pc.name), y = !!as.name(minor.pc.name), color = groups),
               shape = 21, fill = "white",
               alpha = 1)
  if (!is.null(groups)){
    biplot <-
      biplot + scale_color_brewer(palette="Set1")
  }
  if (vector.arrow){
    biplot <- biplot +
      geom_segment(data = loadings,
                 aes(x = 0, y = 0, xend = !!as.name(major.pc.name), yend = !!as.name(minor.pc.name)),
                 arrow = arrow(length = unit(0.2, "cm")),
                 alpha = 1,
                 col = '#0072B2',
                 lineend = 'round',
                 linewidth = 1) + coord_equal()
  }
    return(list(coordinates = PCAcoord, loadings = loadings, biplot = biplot))
}
