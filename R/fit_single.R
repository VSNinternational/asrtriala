#' Fits a specific single trial model and returns related output objects (e.g.,
#' variance components, predictions with weights)
#'
#' @description Function that wraps around \pkg{asreml} using argument-oriented
#' models focused on spatial and non-spatial analyses for single-trials. It
#' considers design factors such as checks (or controls), replicates, incomplete
#' blocks, rows, columns, and covariates. Spatial trends across rows and columns
#' can be specified, together with spatial patches based on an autoregressive of
#' order 1 autocorrelation (AR1) error structure with or without a nugget random
#' effect. Models that fail to fit (converge) are reported as \code{NULL}.
#'
#' Output consists of: the single-trial model fit object, goodness-of-fit
#' statistics and a data frame of predictions with weights. This function will
#' generate the required output to be used in step 2 of the two-stage analysis
#' (Smith \emph{et al.}, 2001) as required by \link{select.met} and
#' \link{fit.met}.
#'
#' @param data A data frame with all relevant columns and phenotypic responses
#'   to be used (default = \code{NULL}).
#' @param gen A character with name of the column in \code{data} with the
#'   genotypes (or treatments) (default = \code{NULL}).
#' @param check A character (optional) with name of the column in \code{data}
#'   with the checks/controls (\code{0}: for test lines, \code{1}: for
#'   check/controls). In case of \code{type.gen = "fixed"} checks are not
#'   separated from test genotypes and both are treated as fixed effects
#'   (default = \code{NULL}).
#' @param rep A character (optional) with name of the column in \code{data} with
#'   the replications or blocks (default = \code{NULL}).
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
#' @param add.rep If \code{TRUE} the factor for replication will be added to the
#'   model (default = \code{FALSE}).
#' @param add.ibk If \code{TRUE} the factor for random effects of incomplete
#'   blocks will be added to the model (default = \code{FALSE}).
#' @param add.row If \code{TRUE} the factor for random effects of row (or row
#'   within rep if \code{add.rep = TRUE}) will be added to the model (default =
#'   \code{FALSE}).
#' @param add.col If \code{TRUE} the factor for random effects of column (or
#'   column within rep if \code{add.rep = TRUE}) will be added to the model
#'   (default = \code{FALSE}).
#' @param trend.row A character with specification of type of trend to model
#'   across rows. Options are: \code{"none"}, \code{"linear"},
#'   \code{"quadratic"} or \code{"spline"} (default = \code{"none"}).
#' @param trend.col A character with specification of type of trend to model
#'   across columns. Options are: \code{"none"}, \code{"linear"},
#'   \code{"quadratic"} or \code{"spline"} (default = \code{"none"}).
#' @param add.nugget If \code{TRUE} a nugget random effect (only for
#'   autoregressive errors) will be added to the model (default = \code{FALSE}).
#' @param type.residual A character with specification of type of residual terms
#'   to fit. Options are: \code{"indep"}, \code{"ar1.row"}, \code{"ar1.col"} or
#'   \code{"ar1.rowcol"} (default = \code{"indep"}).
#' @param data.model A data frame with model specifications/configuration for
#'   fitting single-site analyses. Caution: this will be used instead of the
#'   model arguments above. See further details of this argument in details.
#' @param fix.vc If \code{TRUE} the model variance components will be fixed (F)
#'   based on values obtained from the model fitted with genotype as random. See
#'   details for more information (default = \code{FALSE}).
#' @param vc.table A data frame indicating which variance components are going
#'   to be considered as fixed (F) from the initial run (for internal use)
#'   (default = \code{NULL}).
#' @param threshold A numeric value indicating the threshold for flagging
#'   suggested outliers based on standardized residuals. If \code{fix.vc = TRUE}
#'   outlier detection will be performed with genotypes as a fixed effect
#'   (default = \code{3.5}).
#' @param pworkspace Sets the \code{workspace} needed by
#'   \link[asreml]{predict.asreml} function. Note that the total
#'   \code{workspace} used for prediction is \code{workspace} +
#'   \code{pworkspace} (default = \code{1e08}).
#' @param message If \code{TRUE} diagnostic messages are printed on screen
#'   (default = \code{TRUE}).
#'
#' @details If spatial analysis is to be performed, data is assumed to come in a
#' full grid. If this is not the case, then \link{fill.grid} function needs to
#' be used previously.
#'
#' The modeling of most factors can be switched on and off with the use of
#' \code{add.x} and \code{trend.x} arguments. Note that multiple choice
#' arguments (e.g., \code{trend.row}) will only take the first input. For
#' selections and comparisons of multiple models check function
#' \link{select.single}.
#'
#' Some of the assumptions/restrictions for some factors and covariates are:
#'
#' \itemize{
#'   \item{Covariates 1 or 2: always fixed effects;}
#'   \item{Incomplete block: always random effects;}
#'   \item{Rows and columns defined on itself or within replicate: always random
#'   effects;}
#'   \item{Cubic smoothing splines on rows or columns: adds a fixed linear
#'   covariate (\code{lin()}) + random spline effects (\code{spl()});}
#'   \item{If nugget effect is added (\code{add.nugget = TRUE}), the residuals
#'   used for outlier suggestions only contain the spatial portion of the error,
#'   and nugget (or units) errors are ignored;}
#'   \item{Additional centred covariates for row or col are added by setting
#'   \code{trend.row} and \code{trend.col} to \code{"linear"}, where the new
#'   covariables are named \code{"c_x"} where \code{"x"} is the name indexing
#'   \code{row} or \code{col};}
#'   \item{A similar approach is taken for the quadratic trend, where an
#'   additional term (square of centred trend covariate) is created with names
#'   \code{"c_x_sq"} where \code{"x"} is the name indexing \code{row} or
#'   \code{col}. The name of the new variables can be found in the fixed section
#'   of \code{$call}.}
#' }
#'
#' Notice that for \code{"linear"} and \code{"quadratic"} trends, the
#' \code{$call} cannot be run externally as the created variables are not
#' defined in the original data frame. However, these can be easily generated.
#' For example, if we want linear and quadratic trends on rows for our data then
#' we use:
#'
#' \code{data$c_row <- as.numeric(data$row) - mean(as.numeric(data$row))}
#'
#' \code{data$c_row_sq <- data$c_row^2}
#'
#' The data frame provided in the argument \code{data.model} \strong{must}
#' include: \code{"add.rep"}, \code{"add.ibk"}, \code{"add.row"},
#' \code{"add.col"}, \code{"trend.row"}, \code{"trend.col"},
#' \code{"type.residual"}, \code{"type.rep"}, \code{"type.gen"}, and
#' \code{"add.nugget"}. This argument is used to facilitate the fitting of
#' models tested in \link{select.single}. For example, assuming
#' \code{models.comp} is the object obtained with \link{select.single}, then
#' \code{data.model = models.comp$gof.stats[p,]} can be used, where \code{p} is
#' the number of the model in \code{data.comp$gof.stats} to be fitted in
#' \code{fit.single}. Note that if an object is provided from
#' \code{select.single}, other input arguments will also be passed to
#' \code{fit.single} (such as \code{gen}, \code{check}, \code{rep}, etc.). These
#' attributes have priority and they will be used instead of the arguments
#' indicated. Further details of this can be found in the manual.
#'
#' If \code{fix.vc = TRUE} and \code{type.gen = "random"} the model is first
#' fitted to collect variance component estimates (except for genotype), and
#' then the same model is re-fitted, but this time by considering genotype as a
#' fixed effect and by fixing variance components to those estimated from the
#' first fit. This is done to obtain predictions (and weights) to be used on
#' step 2 of the two-stage MET analysis (Smith \emph{et al.}, 2001) and requires
#' the internal use of \code{vc.table}.
#'
#' All prediction weights are calculated as the diagonal of the inverse of the
#' variance-covariance error prediction matrix. Note that an MET model with
#' checks available and random test genotypes, they will be separated using the
#' \pkg{asreml} command \code{at()}. On the re-fitting (if \code{fix.vc == TRUE}
#' of the model for predictions, checks and test genotypes are not separated as
#' they are both treated as fixed effects.
#'
#' Outliers are suggested based on standardized residuals (refer to \pkg{asreml}
#' user guide for more information). If the absolute value of the residual is
#' larger than the threshold, the outlying sample is reported. The row numbers
#' reported correspond to the data frame lines suggested as outliers.
#'
#' @return Several objects with details of the fitted model, including:
#' \itemize{
#'   \item{\code{call}}: The \pkg{asreml} object call used to fit the single-trial model. Note that the original \code{data} name is not captured in the call, and some covariates might be created internally.
#'   \item{\code{mod}}: The complete \pkg{asreml} object of the fitted single-trial model.
#'   \item{\code{blups}}: A data frame with the best linear unbiased predictions (BLUPs) without checks.
#'   \item{\code{predictions}}: A data frame with the predicted values (or adjusted means) of the genotypes (treatments) based on the fitted single-trial model.
#'   \item{\code{gof.stats}}: A data frame with the goodness-of-fit statistics associated with the fitted single-trial model.
#'   \item{\code{aov}}: Wald test object of fixed effects of the fitted model using the algebraic calculation of degrees of freedom and the incremental (sequential) sum of squares tests.
#'   \item{\code{outliers}}: Suggested outliers based on standardized residuals considering the provided threshold.
#'   \item{\code{vc.table}}: A data frame indicating which variance components constraints used when \code{fix.vc == TRUE}.
#'   \item{\code{warnings}}: The latest set of warnings generated by \pkg{asreml} from fitting the single-trial model.
#' }
#' @export fit.single
#'
#' @references Smith, A., B.R. Cullis, and A.R. Gilmour. 2001. The analysis of
#'   crop variety evaluation data in Australia. \emph{Australian & New Zealand
#'   Journal of Statistics} 43(2):129-145.
#'
#' @examples
#' \dontrun{
#'
#' # Collect data from a single trial.
#' st.data <- pheno.wheat[pheno.wheat$location == "Clay_Center", ]
#'
#' # Full model with simple residual structure.
#' mm1 <- fit.single(
#'   data = st.data, gen = "gen", check = "check",
#'   rep = NULL, ibk = "ibk", row = "row",
#'   col = "col", resp = "yield",
#'   type.gen = "random", type.rep = "fixed",
#'   add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
#'   trend.row = "none", trend.col = "none", add.nugget = FALSE,
#'   type.residual = "indep"
#' )
#' mm1$aov
#' mm1$call
#' mm1$gof.stats
#' class(mm1$mod)
#' summary(mm1$mod)$varcomp
#' head(mm1$predictions)
#' head(mm1$blups)
#'
#' # Add trend on row and col.
#' mm2 <- fit.single(
#'   data = st.data, gen = "gen", check = "check",
#'   rep = NULL, ibk = "ibk", row = "row",
#'   col = "col", resp = "yield",
#'   type.gen = "random", type.rep = "fixed",
#'   add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
#'   trend.row = "linear", trend.col = "quadratic", add.nugget = FALSE,
#'   type.residual = "indep"
#' )
#' mm2$call
#' mm2$gof.stats
#' head(mm2$blups)
#'
#' # Add autoregressive error structure (spatial model).
#' st.data <- st.data[order(st.data$row, st.data$col), ]
#' mm3 <- fit.single(
#'   data = st.data, gen = "gen", check = "check",
#'   rep = NULL, ibk = "ibk", row = "row",
#'   col = "col", resp = "yield",
#'   type.gen = "random", type.rep = "fixed",
#'   add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
#'   trend.row = "linear", trend.col = "quadratic", add.nugget = FALSE,
#'   type.residual = "ar1.rowcol"
#' )
#' mm3$call
#' mm3$gof.stats
#' head(mm3$blups)
#'
#' # Add nugget effect.
#' mm4 <- fit.single(
#'   data = st.data, gen = "gen", check = "check",
#'   rep = NULL, ibk = "ibk", row = "row",
#'   col = "col", resp = "yield",
#'   type.gen = "random", type.rep = "fixed",
#'   add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
#'   trend.row = "linear", trend.col = "quadratic", add.nugget = TRUE,
#'   type.residual = "ar1.rowcol"
#' )
#' mm4$call
#' mm4$gof.stats
#' head(mm4$blups)
#'
#' # Use fix.vc = TRUE: runs the model with type.gen = "random",
#' # collects variance components, and re-run the model with type.gen = "fixed"
#' # to collect adjusted means (BLUEs).
#' mm5 <- fit.single(
#'   data = st.data, gen = "gen", check = "check",
#'   rep = NULL, ibk = "ibk", row = "row",
#'   col = "col", resp = "yield",
#'   type.gen = "random", type.rep = "fixed",
#'   add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
#'   trend.row = "linear", trend.col = "quadratic", add.nugget = TRUE,
#'   type.residual = "ar1.rowcol", fix.vc = TRUE
#' )
#' mm5$call
#' mm5$gof.stats
#' head(mm5$blups)
#'
#' # Using the data.model argument.
#' # Assuming model is selected (from a pool of 10 models) using "h2.pev".
#' model.comp <- select.single(
#'   data = st.data, gen = "gen", check = "check",
#'   rep = NULL, ibk = "ibk", row = "row",
#'   col = "col", resp = "yield",
#'   type.gen = "random", type.rep = "fixed",
#'   criteria = "h2.pev",
#'   data.model = ASRtriala::model.setup[1:10, ]
#' )
#'
#' # Check/collect the best model according to "h2.pev".
#' bm <- model.comp$gof.stats[1, ]
#' attributes(bm)$input
#'
#' # Fit selected model.
#' mm6 <- fit.single(data = st.data, data.model = bm)
#' mm6$call
#' mm6$gof.stats
#'
#' # Genotype as fixed.
#' mm7 <- fit.single(
#'   data = st.data, gen = "gen", check = "check",
#'   rep = NULL, ibk = "ibk", row = "row",
#'   col = "col", resp = "yield",
#'   type.gen = "fixed", type.rep = "fixed",
#'   add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
#'   trend.row = "linear", trend.col = "quadratic", add.nugget = FALSE,
#'   type.residual = "ar1.rowcol", fix.vc = FALSE
#' )
#' mm5$call
#' mm5$gof.stats
#' head(mm5$blups)
#' head(mm5$predictions)
#' }
#'
fit.single <-
  function(data = NULL,
           gen = NULL,
           check = NULL,
           rep = NULL,
           ibk = NULL,
           row = NULL,
           col = NULL,
           cov1 = NULL,
           cov2 = NULL,
           resp = NULL,
           type.gen = c("random", "fixed"),
           type.rep = c("fixed", "random"),
           add.rep = FALSE,
           add.ibk = FALSE,
           add.row = FALSE,
           add.col = FALSE,
           trend.row = c("none", "linear", "quadratic", "spline"),
           trend.col = c("none", "linear", "quadratic", "spline"),
           type.residual = c("indep", "ar1.row", "ar1.col", "ar1.rowcol"),
           add.nugget = FALSE,
           data.model = NULL,
           fix.vc = FALSE,
           vc.table = NULL,
           threshold = 3.5,
           pworkspace = 1e08,
           message = TRUE) {
    if (!requireNamespace("asreml", quietly = TRUE)) {
      stop("The package asreml is not loaded.")
    }
    asreml::asreml.options(trace = FALSE, Cfixed = TRUE, extra = 3, aom = TRUE)
    tryCatch(
      {
        recursive <- get(x = "recursive", envir = parent.frame())
      },
      error = function(e) {
        NULL
      }
    )
    if (!exists("recursive")) {
      recursive <- FALSE
    }
    .argument_class(.data = message, .class = "logical")
    if (!is.null(attributes(message)$select_tag)) {
      select_tag <- TRUE
    } else {
      select_tag <- FALSE
    }
    if (!is.null(data.model)) {
      .argument_class(.data = data.model, .class = "data.frame")
      if (nrow(data.model) > 1) {
        stop("The data frame passed to 'data.model' must have a single row (one model).")
      }
      mod.par.names <- c("add.rep", "add.ibk", "add.row", "add.col", "trend.row", "trend.col", "type.residual", "add.nugget")
      miss.var <- which(!mod.par.names %in% names(data.model))
      if (length(miss.var) >= 1) {
        stop(paste0(
          "Mandatory variables are missing in the \'data.model': ",
          paste0(mod.par.names[miss.var], collapse = " ")
        ))
      }
      input <- attributes(data.model)$input
      if (!is.null(input)) {
        if (message) {
          message("Collecting trial input from \'data.model' attributes. Other arguments will be ignored.")
        }
        gen <- input$gen
        check <- input$check
        rep <- input$rep
        ibk <- input$ibk
        row <- input$row
        col <- input$col
        cov1 <- input$cov1
        cov2 <- input$cov2
        resp <- input$resp
        type.gen <- input$type.gen
        type.rep <- input$type.rep
      }
      if (message) {
        message("Collecting model input from \'data.model'. Other arguments will be ignored.")
      }
      add.rep <- data.model$add.rep
      add.ibk <- data.model$add.ibk
      add.row <- data.model$add.row
      add.col <- data.model$add.col
      trend.row <- data.model$trend.row
      trend.col <- data.model$trend.col
      type.residual <- data.model$type.residual
      add.nugget <- data.model$add.nugget
    }
    .argument_class(.data = data, .class = "data.frame")
    data <- droplevels(data)
    type.gen <- match.arg(type.gen)
    type.rep <- match.arg(type.rep)
    trend.row <- match.arg(trend.row)
    trend.col <- match.arg(trend.col)
    type.residual <- match.arg(type.residual)
    .variable_class(
      .data = data, .mandatory = TRUE, .variable = gen,
      .class = "factor", .class.action = "stop"
    )
    .variable_class(
      .data = data, .variable = resp, .mandatory = TRUE,
      .class = "numeric", .class.action = "stop"
    )
    .variable_class(
      .data = data, .variable = check, .class = "factor",
      .class.action = "stop"
    )
    if (!is.null(check)) {
      check.check_(data_ = data, check_ = check, action_ = "stop")
      check.names <- na.omit(
        as.character(
          unique(data[data[[check]] == "1", ][[gen]])
        )
      )
      test.names <- na.omit(
        as.character(
          unique(data[data[[check]] == "0", ][[gen]])
        )
      )
      if (any(check.names %in% test.names)) {
        stop("There are genotypes being regarded as both check and test.")
      }
    }
    .variable_class(
      .data = data, .variable = rep, .class = "factor",
      .class.action = "stop"
    )
    .variable_class(
      .data = data, .variable = ibk, .class = "factor",
      .class.action = "stop"
    )
    .variable_class(
      .data = data, .variable = cov1, .class = "numeric",
      .class.action = "stop"
    )
    .variable_class(
      .data = data, .variable = cov2, .class = "numeric",
      .class.action = "stop"
    )
    .variable_class(
      .data = data, .variable = row, .class = "factor",
      .class.action = "stop"
    )
    .variable_class(
      .data = data, .variable = col, .class = "factor",
      .class.action = "stop"
    )
    .argument_class(.data = add.rep, .class = "logical")
    .argument_class(.data = add.ibk, .class = "logical")
    .argument_class(.data = add.row, .class = "logical")
    .argument_class(.data = add.col, .class = "logical")
    if (all(!is.null(row), !is.null(col))) {
      check.grid_(data_ = data, row_ = row, col_ = col, message_ = message)
    }
    .argument_class(.data = add.nugget, .class = "logical")
    .argument_class(.data = fix.vc, .class = "logical")
    if (fix.vc & type.gen == "fixed") {
      message("\'fix.vc' is ignored because type.gen == \'fixed'.")
    }
    if (threshold < 0 | !is.numeric(threshold)) {
      stop("The \'threshold' value should be a positive number.")
    }
    if (nlevels(data[[gen]]) < 2) {
      stop(paste0("There is only one level for factor \'", gen, "'."))
    }
    if (!is.null(rep)) {
      if (nlevels(data[[rep]]) < 2) {
        stop(paste0("There is only one level for factor \'", rep, "'."))
      }
    }
    if (!is.null(ibk)) {
      if (nlevels(data[[ibk]]) < 2) {
        stop(paste0("There is only one level for factor \'", ibk, "'."))
      }
    }
    if (!is.null(row)) {
      if (nlevels(data[[row]]) < 2) {
        stop(paste0("There is only one level for factor \'", row, "'."))
      }
    }
    if (!is.null(col)) {
      if (nlevels(data[[col]]) < 2) {
        stop(paste0("There is only one level for factor \'", col, "'."))
      }
    }
    if (is.null(rep) & add.rep) {
      stop("No \'rep' name column provided but \'add.rep == TRUE'.")
    }
    if (is.null(ibk) & add.ibk) {
      stop("No \'ibk' name column provided but \'add.ibk == TRUE'.")
    }
    if (is.null(row) & add.row) {
      stop("No \'row' name column provided but \'add.row == TRUE'.")
    }
    if (is.null(col) & add.col) {
      stop("No \'col' name column provided but \'add.col == TRUE'.")
    }
    code.asr <- as.character()
    code.asr[1] <- paste0("asreml::asreml(fixed=", resp, "~1")
    code.asr[2] <- "random=~"
    code.asr[3] <- "residual=~"
    code.asr[4] <- "na.action=list(x=\'include\',y=\'include\'),data=data)"
    nrand <- 0
    if (!is.null(cov1)) {
      code.asr[1] <- paste(code.asr[1], cov1, sep = "+")
    }
    if (!is.null(cov2)) {
      code.asr[1] <- paste(code.asr[1], cov2, sep = "+")
    }
    if (!is.null(rep) & add.rep) {
      if (type.rep == "random") {
        code.asr[2] <- paste(code.asr[2], rep, sep = "+")
        nrand <- nrand + 1
      }
      if (type.rep == "fixed") {
        code.asr[1] <- paste(code.asr[1], rep, sep = "+")
      }
    }
    if (!is.null(ibk) & add.ibk) {
      if (!add.rep) {
        code.asr[2] <- paste(code.asr[2], ibk, sep = "+")
        nrand <- nrand + 1
      }
      if (!is.null(rep) & add.rep) {
        code.asr[2] <- paste(code.asr[2], paste0(rep, ":", ibk), sep = "+")
        nrand <- nrand + 1
      }
    }
    if (!is.null(row) & add.row) {
      if (!add.rep) {
        code.asr[2] <- paste(code.asr[2], row, sep = "+")
        nrand <- nrand + 1
      }
      if (!is.null(rep) & add.rep) {
        code.asr[2] <- paste(code.asr[2], paste0(rep, ":", row), sep = "+")
        nrand <- nrand + 1
      }
    }
    if (!is.null(col) & add.col) {
      if (!add.rep) {
        code.asr[2] <- paste(code.asr[2], col, sep = "+")
        nrand <- nrand + 1
      }
      if (!is.null(rep) & add.rep) {
        code.asr[2] <- paste(code.asr[2], paste0(rep, ":", col), sep = "+")
        nrand <- nrand + 1
      }
    }
    if (trend.row == "spline") {
      code.asr[1] <- paste(code.asr[1], paste0("lin(", row, ")"), sep = "+")
      code.asr[2] <- paste(code.asr[2], paste0("spl(", row, ")"), sep = "+")
      nrand <- nrand + 1
    }
    if (trend.col == "spline") {
      code.asr[1] <- paste(code.asr[1], paste0("lin(", col, ")"), sep = "+")
      code.asr[2] <- paste(code.asr[2], paste0("spl(", col, ")"), sep = "+")
      nrand <- nrand + 1
    }
    if (trend.row == "linear") {
      row.linear.name <- paste0("c_", row)
      data[[row.linear.name]] <- as.numeric(data[[row]]) - mean(as.numeric(data[[row]]))
      code.asr[1] <- paste(code.asr[1], row.linear.name, sep = "+")
    }
    if (trend.col == "linear") {
      col.linear.name <- paste0("c_", col)
      data[[col.linear.name]] <- as.numeric(data[[col]]) - mean(as.numeric(data[[col]]))
      code.asr[1] <- paste(code.asr[1], col.linear.name, sep = "+")
    }
    if (trend.row == "quadratic") {
      row.linear.name <- paste0("c_", row)
      row.squared.name <- paste0("c_", row, "_sq")
      data[[row.linear.name]] <- as.numeric(data[[row]]) - mean(as.numeric(data[[row]]))
      data[[row.squared.name]] <- data[[row.linear.name]]^2
      code.asr[1] <- paste(code.asr[1], row.linear.name, sep = "+")
      code.asr[1] <- paste(code.asr[1], row.squared.name, sep = "+")
    }
    if (trend.col == "quadratic") {
      col.linear.name <- paste0("c_", col)
      col.squared.name <- paste0("c_", col, "_sq")
      data[[col.linear.name]] <- as.numeric(data[[col]]) - mean(as.numeric(data[[col]]))
      data[[col.squared.name]] <- data[[col.linear.name]]^2
      code.asr[1] <- paste(code.asr[1], col.linear.name, sep = "+")
      code.asr[1] <- paste(code.asr[1], col.squared.name, sep = "+")
    }
    if (type.gen == "fixed") {
      code.asr[1] <- paste(code.asr[1], gen, sep = "+")
    }
    if (type.gen == "random") {
      if (is.null(check)) {
        code.asr[2] <- paste(code.asr[2], gen, sep = "+")
        nrand <- nrand + 1
      }
      if (!is.null(check)) {
        code.asr[1] <- paste(code.asr[1], paste0("at(", check, ",'1'):", gen), sep = "+")
        code.asr[2] <- paste(code.asr[2], paste0("at(", check, ",'0'):", gen), sep = "+")
        nrand <- nrand + 1
      }
    }
    if (type.residual == "indep") {
      code.asr[3] <- "residual=~idv(units)"
    }
    if (type.residual != "indep") {
      if (type.residual == "ar1.rowcol") {
        code.asr[3] <- paste0("residual=~ar1(", row, "):ar1v(", col, ")")
      }
      if (type.residual == "ar1.row") {
        code.asr[3] <- paste0("residual=~ar1(", row, "):idv(", col, ")")
      }
      if (type.residual == "ar1.col") {
        code.asr[3] <- paste0("residual=~id(", row, "):ar1v(", col, ")")
      }
      if (add.nugget) {
        code.asr[2] <- paste(code.asr[2], "units", sep = "+")
        nrand <- nrand + 1
      }
    }
    if (!is.null(vc.table)) {
      code.asr[4] <- paste("G.param=vc.table,R.param=vc.table", code.asr[4], sep = ",")
    }
    if (nrand == 0) {
      str.mod <- paste(code.asr[1], code.asr[3], code.asr[4], sep = ",")
    }
    if (nrand != 0) {
      str.mod <- paste(code.asr[1], code.asr[2], code.asr[3], code.asr[4], sep = ",")
    }
    str.mod <- gsub(pattern = "~+", replacement = "~", x = str.mod, fixed = TRUE)
    if (Sys.getenv("VSN_CALL_EARLY_RETURN") == "TRUE") {
      cur_log <- .try_asreml(
        x = "mod.ref",
        call = str.mod,
        updates = 3,
        message = FALSE
      )
      return(str.mod)
    }
    cur_log <- .try_asreml(
      x = "mod.ref",
      call = str.mod,
      updates = 3,
      message = FALSE
    )
    if (!is.null(cur_log$error) && message) {
      message("Unable to fit ASReml model!")
    }
    if (is.null(cur_log$error)) {
      mod.ref.call <- mod.ref$call
      warnings <- cur_log$warnings
      vc.table <- NULL
      if (fix.vc & type.gen == "random") {
        type.gen <- "fixed"
        recursive <- TRUE
        vc.old <- summary(mod.ref)$varcomp
        vc.table <- data.frame(
          Component = rownames(vc.old),
          Value = vc.old$component,
          Constraint = as.character(vc.old$bound)
        )
        vc.table$Constraint <- rep("F", length(vc.table$Constraint))
        vc.table <- vc.table[vc.table$Component != gen, ]
        mod.ref <- fit.single(
          data = data, gen = gen, check = check, rep = rep, ibk = ibk, row = row,
          col = col, cov1 = cov1, cov2 = cov2, resp = resp,
          add.rep = add.rep, add.ibk = add.ibk, add.row = add.row, add.col = add.col,
          trend.row = trend.row, trend.col = trend.col,
          add.nugget = add.nugget, type.gen = type.gen, type.rep = type.rep,
          type.residual = type.residual, data.model = NULL, fix.vc = FALSE,
          vc.table = vc.table, message = FALSE
        )$mod
      }
      if (recursive) {
        assign(x = "recursive", value = FALSE, envir = parent.frame())
        assign(x = "mod.ref.call", value = mod.ref.call, envir = parent.frame())
        return(list(mod = mod.ref))
      }
      outliers <- outlier.single_(mod_ = mod.ref, threshold_ = threshold, standardized_ = TRUE)
      if (length(outliers) != 0) {
        names(outliers) <- NULL
        if (message) {
          message(
            paste0(
              "A total of ", length(outliers), " observations have residuals larger than the threshold of ",
              as.character(threshold), "."
            )
          )
          if (add.nugget) {
            message("The residuals used for outlier suggestion only contain the spatial portion of the error; nugget (or units) errors are ignored.")
          }
        }
      } else {
        outliers <- NA
      }
      criteria <- attributes(message)$criteria
      simplified <- FALSE
      if (!is.null(criteria)) {
        if (criteria == "simplified") {
          simplified <- TRUE
        }
      }
      if (!simplified) {
        if (!select_tag) {
          suppressWarnings(
            aov.res <- tryCatch(
              expr = {
                asreml::wald.asreml(mod.ref, denDF = "algebraic", ssType = "incremental")$Wald
              },
              error = function(msg) {
                return(NULL)
              }
            )
          )
          if (is.null(aov.res) & message) {
            message("Unable to run Wald tests!")
          }
        } else {
          aov.res <- NULL
        }
        if (type.gen == "fixed") {
          sols <- NULL
          suppressWarnings(
            preds <- tryCatch(
              expr = {
                asreml::predict.asreml(mod.ref, classify = gen, vcov = TRUE, pworkspace = pworkspace)
              },
              error = function(msg) {
                return(NULL)
              }
            )
          )
        }
        if (type.gen == "random") {
          sols <- as.data.frame(summary(mod.ref, coef = TRUE)$coef.random)
          sols <- sols[grep(gen, rownames(sols)), ]
          if (is.null(check)) {
            suppressWarnings(
              preds <- tryCatch(
                expr = {
                  asreml::predict.asreml(mod.ref, classify = gen, vcov = TRUE, pworkspace = pworkspace)
                },
                error = function(msg) {
                  return(NULL)
                }
              )
            )
          }
          if (!is.null(check)) {
            predict.str <- paste0(
              "asreml::predict.asreml(mod.ref, classify = '",
              paste0(check, ":", gen),
              "', levels = list(", check, "='0'), vcov = TRUE, pworkspace = ",
              pworkspace, ")"
            )
            suppressWarnings(
              preds <- tryCatch(
                expr = {
                  eval(parse(text = predict.str))
                },
                error = function(msg) {
                  return(NULL)
                }
              )
            )
            tmp.check.inc <- preds$pvals[[gen]] %in% check.names
            preds$pvals <- preds$pvals[!tmp.check.inc, ]
            preds$vcov <- preds$vcov[!tmp.check.inc, !tmp.check.inc]
            predict.str.check <- paste0(
              "asreml::predict.asreml(mod.ref, classify = '",
              paste0(check, ":", gen),
              "', levels = list(", check, "='1'), vcov = FALSE, pworkspace = ",
              pworkspace, ")"
            )
            suppressWarnings(
              preds.check <- tryCatch(
                expr = {
                  eval(parse(text = predict.str.check))
                },
                error = function(msg) {
                  return(NULL)
                }
              )
            )
            preds.check$pvals <- preds.check$pvals[tmp.check.inc, ]
            sols <- sols[!tmp.check.inc, ]
          }
        }
        n.preds <- sum(!is.na(preds$pvals$predicted.value))
        if (n.preds > 0) {
          pvals <- as.data.frame(preds$pvals)
          vcov <- as.matrix(preds$vcov)
          sel <- matrix(1, ncol = 1, nrow = length(pvals$predicted.value))
          sel[is.na(pvals$predicted.value), ] <- 0
          vcov <- vcov[sel == 1, sel == 1]
          pvals$weight[sel == 1] <- diag(solve(vcov))
          if (!is.null(check)) {
            if (type.gen == "random") {
              preds.check$pvals$weight <- NA
              pvals <- rbind.data.frame(preds.check$pvals, pvals)
            }
            if (type.gen == "fixed") {
              check.inc <- as.integer(pvals[[gen]] %in% check.names)
              pvals <- cbind(check.inc, pvals)
              names(pvals)[1] <- check
            }
          }
        } else {
          rm(preds)
          if (message) {
            message("Unable to get predictions of current model!")
          }
        }
      } else {
        if (type.gen == "fixed") {
          sols <- NULL
        }
        if (type.gen == "random") {
          sols <- as.data.frame(summary(mod.ref, coef = TRUE)$coef.random)
          sols <- sols[grep(gen, rownames(sols)), ]
          if (!is.null(check)) {
            tmp.check.inc <- unique(
              grep(
                paste(check.names, collapse = "|"),
                rownames(sols)
              )
            )
            if (message) {
              if (length(tmp.check.inc) != length(check.names)) {
                message(
                  "Incorrect number of checks found in solutions based on patter matching.",
                  "Consider renaming the checks to unique character combinations."
                )
              }
            }
            sols <- sols[-tmp.check.inc, ]
          }
        }
        preds <- NULL
      }
    }
    if (!cur_log$converged || !exists("preds")) {
      stop(cur_log["error"], call. = FALSE)
    } else {
      gof.stats <- stats.single(object = mod.ref, solution = sols, preds = preds, gen = gen)
      gof.stats <- unlist(gof.stats)
      gof.stats <- as.data.frame(t(gof.stats), row.names = NULL)
      if (!simplified) {
        return(list(
          call = mod.ref.call, mod = mod.ref, blups = sols, predictions = pvals,
          gof.stats = gof.stats, aov = aov.res, outliers = outliers,
          vc.table = vc.table,
          warnings = warnings
        ))
      } else {
        return(list(
          call = mod.ref.call,
          gof.stats = gof.stats,
          outliers = outliers,
          warnings = warnings
        ))
      }
    }
  }
