#' Filters spatial and non-spatial model specifications from the provided default
#' dataset (\link{model.setup}) based on the experimental design conditions
#'
#' @description
#' Filters out spatial and/or non-spatial model specification
#' (configuration) based on the available collection of 640 models provided in the data frame
#' \code{model.setup}. For example, if a design factor (e.g., \code{rep}) is not present in the
#' phenotypic data, the corresponding models can be filtered out from the model specifications
#' data frame \link{model.setup}.
#'
#' @details This function is internally called by the \link{select.single} function.
#' Alternatively, a data frame can be provided (under the option \code{data.model})
#' to list models of interest. This is useful if a different set of models is desired. Note that
#' the same columns are required as with the data frame \code{model.setup} (see column details
#' in arguments).
#'
#' @param data.model A data frame with model specifications. Variable names in this data frame
#' \strong{must} include: \code{"model"}, \code{"add.rep"}, \code{"add.ibk"}, \code{"add.row"},
#' \code{"add.col"}, \code{"trend.row"}, \code{"trend.col"},  \code{"type.rep"}, \code{"type.gen"},
#' \code{"type.residual"}, and \code{"add.nugget"}. For details on structure check data frame
#' \link{model.setup}. (default = \code{NULL}).
#' @param has.rep If \code{TRUE} model specifications with \code{add.rep == TRUE} will not be filtered out (default = \code{TRUE}).
#' @param has.ibk If \code{TRUE} model specifications with \code{add.ibk == TRUE} will not be filtered out (default = \code{TRUE}).
#' @param has.row If \code{TRUE} model specifications with \code{add.row == TRUE}, \code{trend.row != "none"}, and \code{type.residual != "indep"} will not be filtered out (default = \code{TRUE}).
#' @param has.col If \code{TRUE} model specifications with \code{add.col == TRUE}, \code{trend.col != "none"}, and \code{type.residual != "indep"} will not be filtered out (default = \code{TRUE}).
#' @param message If \code{TRUE} diagnostic messages are printed on screen (default = \code{TRUE}).
#'
#' @return Returns a filtered version of the data frame \code{model.setup}.
#'
#' @export filter.specifications
#'
#' @examples
#' # Model specifications where model.setup$add.rep == TRUE will be dropped.
#' new.frame <- filter.specifications(
#'   ASRtriala::model.setup,
#'   has.rep = FALSE, has.ibk = TRUE, has.row = TRUE, has.col = TRUE)
#' dim(new.frame)
#'
filter.specifications <- function(
  data.model = NULL,
  has.rep = TRUE,
  has.ibk = TRUE,
  has.row = TRUE,
  has.col = TRUE,
  message = TRUE){
  mod.par.names <- c("model", "add.rep", "add.ibk", "add.row", "add.col", "trend.row", "trend.col", "type.residual", "add.nugget")
  miss.var <- which( !mod.par.names %in% names(data.model))
  if(length(miss.var) >= 1) {
    stop( paste0("Mandatory variables are missing in the \'data.model' data frame: ",
                 paste0(mod.par.names[miss.var], collapse = " ") ) )
  }
  .argument_class(.data = has.rep,.class = "logical")
  .argument_class(.data = has.ibk,.class = "logical")
  .argument_class(.data = has.row,.class = "logical")
  .argument_class(.data = has.col,.class = "logical")
  add.rep <- "add.rep" ; add.ibk <- "add.ibk" ; add.row <- "add.row" ; add.col <- "add.col"
  .variable_class(.data = data.model, .variable = add.rep, .class = "logical",
              .class.action = "stop")
  .variable_class(.data = data.model, .variable = add.ibk, .class = "logical",
              .class.action = "stop")
  .variable_class(.data = data.model, .variable = add.row, .class = "logical",
              .class.action = "stop")
  .variable_class(.data = data.model, .variable = add.col, .class = "logical",
              .class.action = "stop")
  if (!has.rep){
    models <- data.model[["model"]]
    data.model <- data.model[!data.model[["add.rep"]],]
    rm.models <- models[!models %in% data.model[["model"]]]
    if (length(rm.models) > 0 & message){
    message(paste0("As \'has.rep' is FALSE, ", length(rm.models), " models with \'add.rep == TRUE' have been filtered out of \'data.model'.\n"))
    }
  }
  if (!has.ibk){
    models <- data.model[["model"]]
    data.model <- data.model[!data.model[["add.ibk"]],]
    rm.models <- models[!models %in% data.model[["model"]]]
    if (length(rm.models) > 0 & message){
      message(paste0("As \'has.ibk' is FALSE, ", length(rm.models), " models with \'add.ibk == TRUE' have been filtered out of \'data.model'.\n"))
    }
  }
  if (!has.row){
    models <- data.model[["model"]]
    data.model <- data.model[!data.model[["add.row"]],]
    data.model <- data.model[!data.model[["trend.row"]] != "none",]
    rm.models <- models[!models %in% data.model[["model"]]]
    if (length(rm.models) > 0 & message){
      message(paste0("As \'has.row' is FALSE, ", length(rm.models), " models with \'add.row == TRUE' and \'trend.row != 'none'' have been filtered out of \'data.model'.\n"))
    }
  }
  if (!has.col){
    models <- data.model[["model"]]
    data.model <- data.model[!data.model[["add.col"]],]
    data.model <- data.model[!data.model[["trend.col"]] != "none",]
    rm.models <- models[!models %in% data.model[["model"]]]
    if (length(rm.models) > 0 & message){
      message(paste0("As \'has.col' is FALSE, ", length(rm.models), " models with \'add.col == TRUE' and \'trend.col != 'none'' have been filtered out of \'data.model'.\n"))
    }
  }
  if (!has.row || !has.col){
    models <- data.model[["model"]]
    data.model <- data.model[!data.model[["type.residual"]] != "indep",]
    rm.models <- models[!models %in% data.model[["model"]]]
    if (length(rm.models) > 0 & message){
      message(paste0("As \'has.row' or \'has.col' is FALSE, ", length(rm.models), " models with \'type.residual != \'indep' have been filtered out of \'data.model'.\n"))
    }
  }
  common.specs <- duplicated(data.model[,-1])
  if(sum(common.specs) > 0){
    data.model <- data.model[!duplicated(data.model[,-1]),]
    message(paste0("Removing ", sum(common.specs), " duplicated models after filtering."))
  }
  rownames(data.model) <- NULL
  return(data.model)
}
