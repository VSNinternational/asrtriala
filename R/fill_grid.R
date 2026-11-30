#' Completes missing row x column combinations on field trial layouts, as required for further spatial analyses
#'
#' @description
#' Completes the data frame from a field trial layout
#' that has \eqn{n} observations (a value smaller than the multiplication of the
#' number of rows by the number of columns).
#' This is required for \pkg{asreml} for downstream fitting of spatial models.
#'
#' @param data A data frame with available observations and variables required for downstream
#' analyses (default = \code{NULL}).
#' @param row A character with name of the column in \code{data} with the
#' row positions of each experimental unit (default = \code{NULL}).
#' @param col A character with name of the column in \code{data} with the
#' column positions of each experimental unit (default = \code{NULL}).
#' @param order If \code{TRUE} complete data frame will be sorted in ascending order by row
#' and column (default = \code{TRUE})
#' @param var.complete A character vector indicating which column(s) (other than \code{row} and \code{col})
#' should be completed. This only applies for columns with a single value (or level)
#' (default = \code{NULL}).
#' @param message If \code{TRUE} diagnostic messages are printed on screen (default = \code{TRUE}).
#'
#' @return An expanded (and completed) data frame with all observations corresponding to
#' the full grid combination of rows and columns.
#'
#' @export fill.grid
#'
#' @examples
#' # Collect data from a single trial.
#' st.data <- pheno.wheat[pheno.wheat$location == "Alliance", ]
#'
#' # For testing, remove a couple row x col combinations for demonstration.
#' st.data <- st.data[-c(1:5), ]
#'
#' # Basic call.
#' fill.grid(data = st.data, row = "row", col = "col")[1:10, ]
#'
#' # Fill without reordering.
#' tail(
#'   fill.grid(data = st.data, row = "row", col = "col", order = FALSE),
#'   10
#' )
#'
#' # Complete variable "location" with unique level on data.
#' fill.grid(data = st.data, row = "row", col = "col", var.complete = "location")[1:10, ]
#'
fill.grid <- function(
    data = NULL, row = NULL, col = NULL, order = TRUE,
    var.complete = NULL, message = TRUE) {
  .argument_class(.data = data, .class = c("data.frame"))
  data <- droplevels(data)
  .argument_class(.data = order, .class = "logical")
  .argument_class(.data = message, .class = "logical")
  if (!is.null(var.complete)) {
    if (!is.character(var.complete)) {
      stop("The argument 'var.complete' should be a vector of class character.")
    }
    if (sum(colnames(data) %in% var.complete) != length(var.complete)) {
      stop("The argument 'var.complete' was provided but one or more of the variables are not present in 'data'.")
    }
  }
  roro <- as.numeric(as.character(data[[row]]))
  raro <- as.numeric(as.character(data[[col]]))
  dupl.rc <- duplicated(paste(roro, raro, sep = "x"))
  if (any(dupl.rc)) {
    stop("The provided rows and columns do not represent unique field positions.
            Check if row and column combinations are not repeated across replications.")
  }
  ro1 <- seq(min(roro, na.rm = TRUE), max(roro, na.rm = TRUE))
  ra1 <- seq(min(raro, na.rm = TRUE), max(raro, na.rm = TRUE))
  needed <- expand.grid(ro1, ra1)
  colnames(needed) <- c(row, col)
  needed <- needed[order(needed[[row]], needed[[col]]), ]
  all.comb <- paste(needed[[row]], needed[[col]], sep = ".")
  data <- data[order(data[[row]], data[[col]]), ]
  data$comb <- paste(data[[row]], data[[col]], sep = ".")
  miss.comb <- all.comb[!all.comb %in% data$comb]
  blank.frame <- as.data.frame(matrix(NA, length(miss.comb), ncol(data) - 1))
  colnames(blank.frame) <- colnames(data)[colnames(data) != "comb"]
  blank.frame$comb <- miss.comb
  if (message) {
    message(paste0("A total of ", nrow(blank.frame), " missing row x column combinations were added to the dataset."))
  }
  if (message) {
    message(paste0(
      "The added combinations correspond to ",
      round(100 * nrow(blank.frame) / (nrow(blank.frame) + nrow(data)), 2),
      " percent of the total."
    ))
  }
  blank.frame[[row]] <- needed[match(blank.frame$comb, all.comb), row]
  blank.frame[[col]] <- needed[match(blank.frame$comb, all.comb), col]
  data <- rbind.data.frame(data, blank.frame)
  rm(blank.frame)
  if (order) {
    data <- data[match(all.comb, data$comb), ]
  }
  filled <- which(data$comb %in% miss.comb)
  data$comb <- NULL
  data <- filler_(
    data_ = data, var.complete_ = var.complete
  )
  structure(
    .Data = data,
    filled = filled
  )
}
