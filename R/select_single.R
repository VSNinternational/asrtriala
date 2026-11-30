#' Tests several spatial and non-spatial models for single field trials and
#' returns goodness-of-fit statistics
#'
#' Function that wraps around \link{fit.single} (using \pkg{asreml} in the
#' background) to evaluate several spatial and non-spatial single-trial models.
#' It generates a data frame with goodness-of-fit statistics to assist on
#' selecting the \emph{best} model. Models that fail to fit (converge) are not
#' reported.
#'
#' @param data A data frame with all relevant columns and phenotypic responses
#'   to be used (default = \code{NULL}).
#' @param gen A character with name of the column in \code{data} with the
#'   genotypes (or treatments) (default = \code{NULL}).
#' @param check A character (optional) with name of the column in \code{data}
#'   with the checks/controls (\code{0}: for test lines, \code{1}: for
#'   check/controls). In case of \code{type.gen = "fixed"} checks are not
#'   separated from test genotypes (default = \code{NULL}).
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
#' @param resp A character with name of the numeric variable in \code{data} with
#'   the response variable (default = \code{NULL}).
#' @param type.gen A character with specification of assumption for genotypes,
#'   Options are: \code{"random"} or \code{"fixed"} (default = \code{"random"}).
#' @param type.rep A character with specification of assumption for replicates.
#'   Options are: \code{"random"} or \code{"fixed"} (default = \code{"fixed"}).
#' @param criteria A character with name of the criteria to be used for model
#'   selection. Sorting options are: \code{"h2.vc"}, \code{"h2.pev"},
#'   \code{"Aopt"}, and \code{"logDopt"}. Model sorting considers: the lower the
#'   \code{"Aopt"}, \code{"logDopt"} the better; the higher the \code{"h2.vc"},
#'   \code{"h2.pev"} the better. If \code{NULL}, no model sorting is performed.
#'   If \code{"simplified"}, no model sorting is performed and \code{"Aopt"} and
#'   \code{"logDopt"} are not returned for a faster run (default = \code{NULL})
#' @param data.model A data frame with model specifications/configuration for
#'   fitting single-site analyses. Variable names in this data frame
#'   \strong{must} include: \code{"model"}, \code{"add.rep"}, \code{"add.ibk"},
#'   \code{"add.row"}, \code{"add.col"}, \code{"trend.row"}, \code{"trend.col"},
#'   \code{"type.residual"}, \code{"type.rep"}, \code{"type.gen"}, and
#'   \code{"add.nugget"}. For an example check provided data frame
#'   \code{model.setup}. If \code{"NULL"}, data frame \code{model.setup} is be
#'   used (default = NULL).
#' @param threshold A numeric value indicating the threshold for flagging
#'   suggested outliers based on standardized residuals (default = \code{3.5}).
#' @param pworkspace Sets the \code{workspace} needed by the
#'   \link[asreml]{predict.asreml} method. Note that the total \code{workspace}
#'   used for prediction is \code{workspace} + \code{pworkspace} (default =
#'   \code{1e08}).
#' @param message If \code{TRUE} diagnostic messages are printed on screen
#'   (default = \code{TRUE}).
#'
#' @details Evaluates and selects spatial and non-spatial models in a
#' semi-automatic way by testing an array of model specifications that are
#' common in these type of analyses. Once a final model is identified, this can
#' be fitted individually using the function \link{fit.single} to obtain
#' predicted values or adjusted means (and their corresponding weights) to be
#' used in the final interpretation or to be collected to perform other model
#' fitting (such as step 2 on the two-stage analyses).
#'
#' The goodness-of-fit statistics, such as \code{logL, AIC}, and  \code{BIC} are
#' presented in the output \code{$gof.stats} data frame but they should not be
#' used to compare (and select) models with different number of fixed effects as
#' this is incorrect under REML. Any of the other criteria, \code{"h2.vc"},
#' \code{"h2.pev"}, \code{"Aopt"}, and \code{"logDopt"} can be safely used to
#' rank models.
#'
#' @return
#' \itemize{
#'   \item If \code{criteria} is \code{NULL}: A table with goodness-of-fit statistics for all evaluated models will be reported along with their suggested outliers, and the latest set of warnings generated by \pkg{asreml}.
#'   \item If \code{criteria} is not \code{NULL}: A table with goodness-of-fit statistics for models evaluated, ordered by the chosen criteria, will be reported, together with the structure name of the \emph{best} model, its model call, suggested outliers, and latest warnings.
#' }
#'
#' @export select.single
#'
#' @examples
#' \dontrun{
#' # Collect data from a single trial.
#' st.data <- pheno.wheat[pheno.wheat$location == "Alliance",]
#'
#' # Get goodness-of-fit statistics for the first 10 models from model.setup.
#' model.stats <- select.single(
#'   data = st.data, gen = "gen", check = "check", rep = "rep",
#'   ibk = "ibk", row = "row", col = "col", resp = "yield",
#'   data.model = ASRtriala::model.setup[1:10,])
#' model.stats$gof.stats
#' model.stats$outliers
#' model.stats$warnings
#'
#' # Select best model based on simplified criteria.
#' model.stats <- select.single(
#'   data = st.data, gen = "gen", check = "check", rep = "rep",
#'   ibk = "ibk", row = "row", col = "col", resp = "yield",
#'   criteria = "simplified",
#'   data.model = ASRtriala::model.setup[1:10,])
#'
#' # Select best model based on criteria h2.pev.
#' st.criteria <- select.single(
#'   data = st.data, gen = "gen", check = "check", rep = "rep",
#'   ibk = "ibk", row = "row", col = "col", resp = "yield",
#'   data.model = ASRtriala::model.setup[1:10,],
#'   criteria = "h2.pev")
#' st.criteria
#' }
#'
select.single <-
  function(
    data = NULL,
    gen = NULL,
    check = NULL,
    rep = NULL,
    ibk = NULL,
    row = NULL,
    col = NULL,
    cov1 = NULL,
    cov2 = NULL,
    resp = NULL,
    type.gen = c('random', 'fixed'),
    type.rep = c('fixed', 'random'),
    criteria = NULL,
    data.model = NULL,
    threshold = 3.5,
    pworkspace = 1e08,
    message = TRUE
  ) {
    .argument_class(.data = message, .class = "logical")
    .argument_class(.data = data, .class = "data.frame")
    data <- droplevels(data)
    type.gen <- match.arg(type.gen)
    type.rep <- match.arg(type.rep)
    if (is.null(data.model)) {
      data.model <- ASRtriala::model.setup
    }
    mod.par.names <- c(
      "model",
      "add.rep",
      "add.ibk",
      "add.row",
      "add.col",
      "trend.row",
      "trend.col",
      "type.residual",
      "add.nugget"
    )
    miss.var <- which(!mod.par.names %in% names(data.model))
    if (length(miss.var) >= 1) {
      stop(paste0(
        "Mandatory variables are missing in the \'data.model': ",
        paste0(mod.par.names[miss.var], collapse = " ")
      ))
    }
    if (!is.null(criteria)) {
      if (
        !criteria %in% c('h2.pev', 'h2.vc', 'Aopt', 'logDopt', 'simplified')
      ) {
        stop(
          "The criteria for model selection should be: NULL, 'Aopt', 'logDopt', 'h2.vc', 'h2.pev', 'simplified'."
        )
      }
      if (criteria == "simplified") {
        message(
          "Attention: Aopt and logDopt are not being returned for a faster run."
        )
      }
    }
    attributes(message)$criteria <- criteria
    attributes(message)$select_tag <- TRUE
    has.rep <- ifelse(test = is.null(rep), yes = FALSE, no = TRUE)
    has.ibk <- ifelse(test = is.null(ibk), yes = FALSE, no = TRUE)
    has.row <- ifelse(test = is.null(row), yes = FALSE, no = TRUE)
    has.col <- ifelse(test = is.null(col), yes = FALSE, no = TRUE)
    data.model <-
      filter.specifications(
        data.model = data.model,
        has.rep = has.rep,
        has.ibk = has.ibk,
        has.row = has.row,
        has.col = has.col,
        message = message
      )
    if (nrow(data.model) == 0) {
      stop("No model left in \'data.model' after filtering.")
    } else {
      if (message) {
        message(paste0(
          'Number of models to test: ',
          as.character(nrow(data.model))
        ))
      }
    }
    progress_start <- Sys.getenv("PROGRESS_START")
    progress_end <- Sys.getenv("PROGRESS_END")
    if (progress_start != "" && progress_end != "") {
      progress_start <- as.numeric(progress_start)
      progress_end <- as.numeric(progress_end)
      n_models <- nrow(data.model)
      total_progress <- progress_end - progress_start
      progress_increment <- total_progress / (n_models + 1)
      progress_steps <-
        seq(
          progress_start + progress_increment,
          progress_end - progress_increment,
          by = progress_increment
        ) |>
        as.integer()
      names(progress_steps) <- data.model$model
      update_status <- TRUE
    } else {
      update_status <- FALSE
    }
    debug_flag <- exists("DebugEnv")
    if (debug_flag) {
      DebugEnv$timing_fit_single <- list()
      DebugEnv$timing_asreml <- list()
    }
    mod.list <-
      dlply(.data = data.model, .variables = "model", .fun = function(c_model) {
        if (message) {
          cat(paste0('\nFitting model: ', as.character(c_model$model), "\n"))
        }
        if (update_status) {
          .async_update_status(
            progress = progress_steps[c_model$model],
            context = paste0(
              "Estimating statistics (model ",
              which(names(progress_steps) %in% c_model$model),
              " of ",
              n_models,
              ")"
            ),
            category = "inProgress",
            verbose = message
          )
        }
        if (debug_flag) {
          DebugEnv$timing_fit_single[[c_model$model]] <- proc.time()["elapsed"]
        }
        mod.ref <- tryCatch(
          expr = {
            with(
              c_model,
              fit.single(
                data = data,
                gen = gen,
                check = check,
                rep = rep,
                ibk = ibk,
                row = row,
                col = col,
                cov1 = cov1,
                cov2 = cov2,
                resp = resp,
                type.gen = type.gen,
                type.rep = type.rep,
                add.rep = add.rep,
                add.ibk = add.ibk,
                add.row = add.row,
                add.col = add.col,
                trend.row = trend.row,
                trend.col = trend.col,
                add.nugget = add.nugget,
                type.residual = type.residual,
                fix.vc = FALSE,
                vc.table = NULL,
                threshold = threshold,
                pworkspace = pworkspace,
                message = message
              )
            )
          },
          error = function(e) conditionMessage(e)
        )
        if (debug_flag) {
          DebugEnv$timing_fit_single[[c_model$model]] <-
            proc.time()["elapsed"] - DebugEnv$timing_fit_single[[c_model$model]]
          DebugEnv$timing_asreml[[c_model$model]] <-
            DebugEnv$time_delta
        }
        if (is(mod.ref, "character")) {
          mod.ref <- mod.ref |> as.list()
          names(mod.ref) <- "error"
        }
        return(list(
          gof.stats = mod.ref$gof.stats,
          call = mod.ref$call,
          outliers = mod.ref$outliers,
          warnings = mod.ref$warnings,
          errors = mod.ref$error
        ))
      })
    all_failed <- lapply(mod.list, function(x) x$call) |> unlist() |> is.null()
    if (all_failed) {
      common_error <-
        lapply(mod.list, function(x) x$error) |>
        unlist() |>
        unique() |>
        paste0(collapse = "\n")
      stop(
        paste0(
          "No model was able to run, please check the provided arguments.\n",
          "Possible error(s): ",
          common_error
        ),
        call. = FALSE
      )
    }
    gof.stats <- ldply(mod.list, function(x) x$gof.stats)
    gof.stats <- merge(gof.stats, data.model, by = "model", all = TRUE)
    gof.stats <- gof.stats[match(data.model$model, gof.stats$model), ]
    warnings <- ldply(mod.list, function(x) {
      ifelse(is.null(x$warnings), yes = NA_character_, no = x$warnings)
    })
    colnames(warnings)[2] <- "warning"
    errors <- ldply(mod.list, function(x) {
      ifelse(is.null(x$errors), yes = NA_character_, no = x$errors)
    })
    colnames(errors)[2] <- "error"
    outliers <- llply(mod.list, function(x) {
      ifelse(is.null(x$outliers), yes = NA_integer_, no = x$outliers)
    })
    out <- list()
    out$gof.stats <- gof.stats
    rm(gof.stats)
    out$outliers <- outliers
    rm(outliers)
    out$warnings <- warnings
    rm(warnings)
    out$errors <- errors
    rm(errors)
    if (!is.null(criteria)) {
      if (criteria != "simplified") {
        if (criteria %in% c('Aopt', 'logDopt')) {
          decreasing = FALSE
        }
        if (criteria %in% c('h2.vc', 'h2.pev')) {
          decreasing = TRUE
        }
        model.performance <- order(
          out$gof.stats[[criteria]],
          decreasing = decreasing
        )
        out$gof.stats <- out$gof.stats[model.performance, ]
        out$outliers <- out$outliers[model.performance]
        out$warnings <- out$warnings[model.performance, ]
        out$errors <- out$errors[model.performance, ]
        out$best.name <- as.character(out$gof.stats$model[1])
        out$best.call <- mod.list[[out$best.name]]$call
      }
    }
    attr(out$gof.stats, "input") <- list(
      gen = gen,
      check = check,
      rep = rep,
      ibk = ibk,
      row = row,
      col = col,
      cov1 = cov1,
      cov2 = cov2,
      resp = resp,
      type.gen = type.gen,
      type.rep = type.rep
    )
    message(
      "Attention: logL, AIC, and BIC are not recommended for comparing models with different fixed effects."
    )
    return(out)
  }
