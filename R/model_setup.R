#' Collection of spatial and non-spatial model specifications for evaluating with \link{select.single}
#'
#' @description Model specifications (configuration) data frame for fitting single-trial analyses.
#' Includes a total of 640 predefined models with spatial and non-spatial model terms to be fitted
#' using the function \code{select.single}.
#'
#' @docType data
#'
#' @usage model.setup
#'
#' @format dataframe
#'
#' @keywords datasets
#'
#' @details
#' The variable names in this data frame are:
#'
#' \itemize{
#'   \item{\code{add.rep}}: If \code{TRUE}, the factor for replications will be added to the model.
#'   \item{\code{add.ibk}}: If \code{TRUE}, the factor for random effects of incomplete blocks will be added to the model.
#'   \item{\code{add.row}}: If \code{TRUE}, the factor for random effects of rows (or rows within replications if \code{add.rep = TRUE}) will be added to the model.
#'   \item{\code{add.col}}: If \code{TRUE}, the factor for random effects of columns (or columns within replications if \code{add.rep = TRUE}) will be added to the model.
#'   \item{\code{trend.row}}: A character specifying the type of trend to model across rows. Options are: \code{"none"}, \code{"linear"}, \code{"quadratic"}, or \code{"spline"}.
#'   \item{\code{trend.col}}: A character specifying the type of trend to model across columns. Options are: \code{"none"}, \code{"linear"}, \code{"quadratic"}, or \code{"spline"}.
#'   \item{\code{add.nugget}}: If \code{TRUE}, a nugget random effect (only for autoregressive errors) will be added to the model.
#'   \item{\code{type.residual}}: A character specifying the type of residual terms to fit. Options are: \code{"indep"}, \code{"ar1.row"}, \code{"ar1.col"}, or \code{"ar1.rowcol"}.
#' }
#' @examples
#'
#' head(model.setup)
#'
#' @name model.setup
NULL
