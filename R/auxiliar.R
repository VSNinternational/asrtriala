#' Function to check spatial grids.
#'
#' @param data_ A data frame with row and column as variables (default = \code{NULL}).
#' @param row_ A character with name of the column in \code{data} with the
#' row positions of each experimental unit (default = \code{NULL}).
#' @param col_ A character with name of the column in \code{data} with the
#' column positions of each experimental unit (default = \code{NULL}).
#'
#' @return Messages with diagnostics on the spatial grid.
#'
#' @details Function used in \link{audit.single}.
#'
#' @keywords internal
check.grid_ <- function(
    data_ = NULL,
    row_ = NULL,
    col_ = NULL,
    message_ = TRUE) {
  exitcode <- 0
  roro <- as.numeric(as.character(data_[[row_]]))
  raro <- as.numeric(as.character(data_[[col_]]))
  nna <- sum(c(is.na(roro), is.na(raro)))
  if (nna > 0) {
    if (message_) {
      message(
        "There is(are) missing values on `row` or `col`. ",
        "The field map might be incorrect."
      )
    }
    roro <- na.exclude(roro)
    raro <- na.exclude(raro)
  }
  full_grid_n <- length(unique(roro)) * length(unique(raro))
  if (full_grid_n > nrow(data_)) {
    if (message_) {
      message(
        "The provided dataset has missing row x column positions. ",
        "Consider using the 'fill.grid' function to generate a complete ",
        "spatial grid."
      )
    }
    exitcode <- 1
  }
  if (any(duplicated(paste(roro, raro, sep = "x")))) {
    if (message_) {
      message(
        "The provided dataset does not have unique field positions for ",
        "row x column. Check if row and column combinations are not repeated ",
        "across replications."
      )
    }
    exitcode <- 2
  }
  return(exitcode)
}
#' Function to check the adequacy of checks.
#'
#' @param data_ A data frame with variables to be evaluated, including check
#' (default = \code{NULL}).
#' @param check_ A character with name of the column in \code{data} with the
#' checks/controls (0: for test lines, 1: for check/controls) (default = \code{NULL}).
#' @param action_ A character with the action to be taken in case of condition
#' is met (e.g., \code{message}, \code{warning}, and \code{stop}).
#'
#' @return Messages/warning/stops for diagnostics on checks.
#'
#' @details The variable containing checks should have only 0 (no check) and 1 (check).
#' Function used in: \link{audit.single}, \link{fit.single}.
#'
#' @keywords internal
check.check_ <- function(data_ = NULL, check_ = NULL, action_ = NULL) {
  checks <- as.factor(data_[[check_]])
  if (nlevels(checks) != 2) {
    getFunction(action_)("Number of levels for column \'check' is not equal to 2.")
  }
  ck.lev <- levels(checks)
  if (!all(ck.lev %in% c("0", "1"))) {
    getFunction(action_)("The levels for \'check' are not 0 or 1.")
  }
}
#' Function to generate summary statistics for specific sets
#'
#' @param data_ A data frame with variables to be evaluated (default = \code{NULL}).
#' @param index_ A character specifying which variable should be used as the sub-setting
#' index for the summary calculations (default = \code{NULL}).
#' @param var_ A character specifying the variable with the quantitative values
#' (default = \code{NULL}).
#'
#' @return A data frame with several summary statistics.
#' Used in \link{audit.single}, \link{audit.met}.
#'
#' @details This function mimics \link{summary}, but adds new statistics.
#'
#' @keywords internal
by.stats_ <- function(data_ = NULL, index_ = NULL, var_ = NULL) {
  ddply(.data = data_, .variables = index_, .fun = function(byindex) {
    curvar <- byindex[[var_]]
    na.pos <- is.na(curvar)
    curvar <- curvar[!na.pos]
    n <- length(curvar)
    if (length(curvar) > 0) {
      min <- min(curvar)
      mean <- mean(curvar)
      max <- max(curvar)
      sd <- sd(curvar)
      missing <- sum(na.pos)
      CVp <- 100 * sd / mean
    } else {
      min <- mean <- max <- sd <- CVp <- NA
      missing <- sum(na.pos)
    }
    frame <- data.frame(n, min, mean, max, sd, missing, CVp)
    return(frame)
  })
}
#' Fills out variables with unique value
#'
#' @param data_ A data frame with variables to be completed (default = \code{NULL}).
#' @param var.complete_ A character vector with variables to be completed.
#'
#' @return The same data frame with completed relevant variables associated with
#' the filling of a spatial grid. Used in \link{fill.grid}.
#'
#' @details Creating a new level for missing genotypes is resulting in errors later on (MET).
#' Commented out.
#'
#' @keywords internal
filler_ <- function(data_ = NULL, var.complete_ = NULL) {
  if (!is.null(var.complete_)) {
    for (i in 1:length(var.complete_)) {
      cur.var <- data_[[var.complete_[i]]]
      capture.class <- class(cur.var)
      cur.var <- as.character(cur.var)
      val <- na.omit(unique(cur.var))
      if (length(val) > 1) {
        stop(
          paste0(
            "Only variables with single values can be filled with \'var.complete', ",
            var.complete_[i], " has ", as.character(length(unique(val))), " unique values."
          )
        )
      }
      cur.var[is.na(cur.var)] <- val
      if (capture.class == "factor") {
        data_[[var.complete_[i]]] <- as.factor(cur.var)
      } else {
        data_[[var.complete_[i]]] <- as(cur.var, capture.class)
      }
    }
  }
  return(data_)
}
#' Function that reports suggested outliers based on the residuals.
#'
#' @param mod_ An object of class \code{asreml} (default = \code{NULL}).
#' @param threshold_ A numeric value indicating the threshold for flagging
#' suggested outliers (default = \code{NULL}).
#' @param standardized_ A logical value indicating if residuals should be
#' standardized (default = \code{TRUE}).
#'
#' @return Message with suggested outliers. Used in \link{fit.single}.
#'
#' @keywords internal
outlier.single_ <- function(mod_ = NULL, threshold_ = NULL, standardized_ = TRUE) {
  if (standardized_) {
    stand.residuals <- mod_$aom$R[, "stdCondRes"]
    poss.out <- which(abs(stand.residuals) > threshold_)
  }
  if (!standardized_) {
    poss.out <- which(abs(mod_$residuals) > threshold_)
  }
  return(poss.out)
}
#' Function that runs an expression and saves eventual warnings.
#'
#' @param expr_ Common R code.
#'
#' @return List of regular return + warnings.
#'
#' @keywords internal
run.with.warnings_ <- function(expr_) {
  war.holder <- NULL
  war.fun <- function(wh) {
    war.holder <<- c(war.holder, list(wh))
    invokeRestart("muffleWarning")
  }
  model <- withCallingHandlers(expr_, warning = war.fun)
  list(model = model, war.holder = war.holder)
}
#' Clean warnings from \link[asreml]{asreml}.
#'
#' @param war.holder_  The war.holder object from \code{run.with.warnings}.
#'
#' @return Warnings separated by '/' without call and special characters.
#'
#' @keywords internal
clean.warnings_ <- function(war.holder_ = NULL) {
  tmp.war <- lapply(war.holder_, function(x) {
    x$message
  })
  tmp.war <- lapply(tmp.war, function(x) {
    strsplit(x = x, split = "\n", fixed = TRUE)[[1]]
  })
  model.warnings <- paste0(unlist(tmp.war), collapse = " / ")
  if (model.warnings == "") {
    return(NA)
  } else {
    return(model.warnings)
  }
}
#' Estimate avsed from vcov (commented out for now).
#'
#' @param vcov_ Variance-covariance matrix of predictions from \link[asreml]{predict.asreml}.
#'
#' @return The avsed as in \link{asreml::predict.asreml}.
#'
#' @keywords internal
