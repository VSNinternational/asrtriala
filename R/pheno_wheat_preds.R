#' Combined spatial single-site model predictions (and weights) from Belamkar et al. (2018) wheat data
#'
#' @description
#' This corresponds to the collected genotype predictions (and their weights) from the 8
#' locations based on the single-trial analyses using the function \link{select.single}
#' run for each trial with all 640 models from \code{model.setup} data frame that selected
#' the \emph{best} models based on the criteria \code{h2.vc}. The \emph{best} models were later
#' fitted using \link{fit.single} with \code{fix.vc = TRUE} to obtain final predicted
#' values (adjusted means) and their weights.
#'
#' @docType data
#'
#' @usage pheno.wheat.preds
#'
#' @format dataframe
#'
#' @keywords datasets
#'
#' @examples
#'
#' head(pheno.wheat.preds)
#'
#' @name pheno.wheat.preds
#'
#' @references Belamkar, V., M.J. Guttieri, W. Hussain, D. Jarquin, I. El-basyoni, et al. 2018.
#' Genomic selection in preliminary yield trials in a winter wheat breeding program.
#' \emph{G3 Genes, Genomes, Genet.} 8(8):2735-2747. doi: 10.1534/g3.118.200415.
NULL
