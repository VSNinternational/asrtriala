#' Calculates stability coefficients from MET analyses
#'
#' Calculates several stability measures/coefficients, including:
#' \itemize{
#'   \item The cultivar-superiority measure of Lin & Binns (Lin and Binns, 1988).
#'   \item Shukla's stability variance (Shukla, 1972).
#'   \item Wricke's ecovalence (Wricke, 1962).
#'   \item Rank coefficient, that gives the mean and variance of the ranks of each genotype across trials where present.
#' }
#'
#' @param data A data frame with all relevant variables that are to be used for
#' calculating stability coefficients. This must have only one record (e.g., predicted value, BLUP or mean)
#' of each genotype in each trial (default = \code{NULL}).
#' @param gen A character with name of the column in \code{data} with the genotypes
#' (or treatments) (default = \code{NULL}).
#' @param trial A character with name of the column in \code{data} with the trial (or
#' environments) (default = \code{NULL}).
#' @param resp A character with name of the numeric variable in \code{data} with the
#' response variable (default = \code{NULL}).
#' @param method A character vector specifying the stability measures to be calculated.
#' Options are: \code{"superiority"} (cultivar-superiority measure),
#' \code{"static"} (Shukla's stability variance), \code{"wricke"} (Wricke's ecovalence) and
#' \code{"rank"} (rank coefficient) (default = \code{"superiority"}).
#' @param best A character specifying how to define the best genotype by numeric value
#' (\code{"min"}, \code{"max"}) (default = \code{"max"}).
#' @param plot If \code{TRUE} a plot of the stability measures will be displayed
#' (default = \code{TRUE}).
#' @param top If \code{TRUE} the best performing genotypes will be highlighted in the displayed plot
#' (default = \code{FALSE}).
#' @param bottom If \code{TRUE} the worst performing genotypes will be highlighted in the displayed plot
#' (default = \code{FALSE}).
#' @param controls A character vector with control/check genotypes to be highlighted
#' with labels in the displayed plot (default = \code{NULL}).
#' @param percentage A numeric value indicating the percentage of top and/or
#' bottom genotypes to be highlighted in the displayed plot (default = \code{10}).
#' @param message If \code{TRUE} diagnostic messages are printed on screen
#' (default = \code{TRUE}).
#'
#' @return A list containing the following elements:
#' \itemize{
#'  \item{\code{stats}}: A data frame with the requested stability measure.
#' }
#'
#' @details
#' The argument of \code{best} for genotype is only relevant for methods \code{"rank"}
#' and \code{"superiority"}.
#'
#' If \code{top = TRUE} and \code{bottom = TRUE}, then the \code{percentage} argument is
#' restricted to the range 0 to 50; otherwise, if only one of them is \code{TRUE}, then
#' \code{percentage} can range from 1 to 99.
#'
#' @export stability
#'
#' @examples
#' \dontrun{
#' # Get predictions with factor analytic of order 3.
#' met.model.fa <- fit.met(
#'   data = pheno.wheat.preds, trial = "location", gen = "gen",
#'   resp = "predicted.value", weight = "weight",
#'   type.gen = "random", type.trial = "fixed", vc.model = "fa3")
#'
#' # Basic call for "rank".
#' stability(
#'   data = met.model.fa$predictions,
#'   trial = "location",
#'   gen = "gen",
#'   resp = "predicted.value",
#'   plot = FALSE,
#'   method = c("rank", "superiority", "wricke", "static"))$stats |>
#'   head()
#'
#' # Plotting top, bottom, and controls.
#' stability(
#'   data = met.model.fa$predictions, trial = "location", gen = "gen",
#'   resp = "predicted.value", method = "superiority",
#'   top = TRUE, bottom = TRUE, percentage = 20,
#'   controls = c("Freeman", "GOODSTREAK"))
#' }
#'
stability <- function(
    data = NULL,
    trial = NULL,
    gen = NULL,
    resp = NULL,
    method = c("superiority", "static", "wricke", "rank"),
    best = c("max", "min") ,
    plot = TRUE,
    top = FALSE,
    bottom = FALSE,
    controls = NULL,
    percentage = 10,
    message = TRUE
) {
  stability_list <- lapply(method, function(x) {
    stability_inner(
      data = data,
      trial = trial,
      gen = gen,
      resp = resp,
      method = x,
      best = best,
      plot = plot,
      top = top,
      bottom = bottom,
      controls = controls,
      percentage = percentage,
      message = message
    )
  })
  names(stability_list) <- method
  stability_list <- lapply(stability_list, function(x) {
    x[["stats"]] <- x[["stats"]][order(x[["stats"]][[gen]]),]
    x
  })
  output <- vector("list", length = 2)
  names(output) <- c("stats", "plot")
  output[["stats"]] <- stability_list[[1]][["stats"]][, c(gen, resp)]
  for (cur_method in method) {
    cur_stats <-
      if (cur_method == "rank") {
        stability_list[[cur_method]][["stats"]][, 2:4, drop = FALSE]
      } else {
        stability_list[[cur_method]][["stats"]][, 2, drop = FALSE]
      }
    output[["stats"]] <- cbind(output[["stats"]], cur_stats)
    rm(cur_stats)
  }
  if (!plot) output[["plot"]] <- NULL
  else output[["plot"]] <- lapply(stability_list, function(x) x[["plot"]])
  return(output)
}
#' @keywords internal
stability_inner <- function(data = NULL, trial = NULL, gen = NULL, resp = NULL,
                            method = c("superiority", "static", "wricke", "rank"),
                            best = c("max", "min") , plot = TRUE, top = FALSE, bottom = FALSE,
                            controls = NULL, percentage = 10, message = TRUE) {
  .argument_class(.data = message, .class = "logical")
  .argument_class(.data = data, .class = "data.frame")
  data <- droplevels(data)
  .variable_class(.data = data, .mandatory = TRUE, .variable = trial,
              .class = "factor", .class.action = "stop")
  .variable_class(.data = data, .mandatory = TRUE, .variable = gen,
              .class = "factor", .class.action = "stop")
  .variable_class(.data = data, .mandatory = TRUE, .variable = resp,
              .class = "numeric", .class.action = "stop")
  method <- match.arg(method)
  best <- match.arg(best)
  .argument_class(.data = plot,.class = "logical")
  .argument_class(.data = top,.class = "logical")
  .argument_class(.data = bottom,.class = "logical")
  if( !is.null(controls) ) {
    if( sum(controls %in% data$gen) < 0 ) {
      stop("One or more of the provided \'controls' are not found on the factor \'gen' in \'data'.")
    }
  }
  if( !is.null(percentage) ) {
    if( !is.numeric(percentage) ) {
      stop("The \'percentage' argument must be numeric.")
    }
    if( percentage < 1 |  percentage > 99 ) {
      stop("The \'percentage' argument should be a number ranging from 1 to 99.")
    }
    if( percentage > 50 & top & bottom ) {
      stop("The \'percentage' argument should be equal to or smaller than 50 if \'top' and \'bottom' genotypes are to be shown.")
    }
  }
  names(data)[which(names(data) == trial)] <- "trial"
  names(data)[which(names(data) == gen)] <- "gen"
  names(data)[which(names(data) == resp)] <- "resp"
  namesGeno <- levels(data[["gen"]])
  nGeno <- length(namesGeno)
  namesEnv <- levels(data[["trial"]])
  nEnv <- length(namesEnv)
  if(method %in% c("rank", "superiority") & message) {
    message(paste0("Considering \'", best, "\' as definition for the best genotypes for response: ", resp, "."))
  }
  data <- data[, c('trial', 'gen', 'resp')]
  Ej <- ddply(.data = data, .variables = 'trial', summarise, mean = mean(resp, na.rm = TRUE))
  if(best == "max") {
    Bj <- ddply(.data = data, .variables = 'trial', summarise, mean = max(resp, na.rm = TRUE))
  }
  if(best == "min") {
    Bj <- ddply(.data = data, .variables = 'trial', summarise, mean = min(resp, na.rm = TRUE))
  }
  Ei <- ddply(.data = data, .variables = 'gen', summarise, mean = mean(resp, na.rm = TRUE))
  E <- mean(data$resp, na.rm = T)
  LB <- S <- W <- rep(NA, nGeno)
  for (i in seq_along(namesGeno)) {
    Mij <- sapply(X = namesEnv, FUN = function(x) {
      mean(data[data$gen == namesGeno[i] & data$trial ==  x,][["resp"]], na.rm = TRUE)
    })
    pos <- (1:nEnv)[!is.na(Mij)]
    if (length(pos) > 0) {
      if ("superiority" %in% method) {
        LB[i] <- sum(sapply(X = pos, FUN = function(j) {
          (Mij[j] - Bj$mean[j])^2})/(2 * nEnv))
      }
      if ("static" %in% method) {
        S[i] <- sum(sapply(X = pos, FUN = function(j) {
          (Mij[j] - Ei$mean[i])^2})/(nEnv - 1))
      }
      if ("wricke" %in% method) {
        W[i] <- sum(sapply(X = pos, FUN = function(j) {
          (Mij[j] - Ei$mean[i] - Ej$mean[j] + E)^2}))
      }
    }
  }
  if ("rank" %in% method) {
    means <- ddply(.data = data, .variables = c('trial','gen'),
                   summarise, mean = mean(resp, na.rm = TRUE))
    gen.ranked <- ddply(.data = means, .variables = 'trial', .fun = function(x){
      if(best == 'min') ranked <- rank(x$mean, ties.method = "min")
      if(best == 'max') ranked <- rank(-x$mean, ties.method = "min")
      ranked <- data.frame(ranked) })
    Rij <- data.frame(means, rank = gen.ranked$ranked)
    stats.gen.rank <- ddply(.data = Rij, .variables = 'gen', summarise,
                            mean.rank = mean(rank), var.rank = var(rank))
    rank.of.ranks <- rank(stats.gen.rank$mean.rank)
    Ri <- data.frame(stats.gen.rank, rank = rank.of.ranks)
  }
  p <- NULL
  theme <-
    theme(panel.grid.major = element_blank(),
          panel.background = element_rect(fill = "#EBEBEB"))
  colors <- c("top" = "#0072B2", "bottom" = "#B9D9EB")
  colors <- colors[c(top, bottom)]
  if (!top && !bottom) colors <- NULL
  if ("superiority" %in% method) {
    orderLB <- order(LB, decreasing = FALSE)
    LBOut <- setNames(data.frame(namesGeno, LB, Ei$mean, row.names = 1:nGeno)[orderLB,],
                      c(gen, "superiority", resp))
    res <- LBOut
    labels.toshow <- ceiling((percentage*nrow(res))/100)
    res <- res[order(res[[resp]], decreasing = T),]
    if(plot == TRUE){
      p <- ggplot(res, aes(x = !!as.name(resp), y = superiority)) +
        geom_point(colour = "black", fill = "white", shape = 21) +
        theme
      if(top == TRUE){
        p <- p + geom_point(data = head(res, labels.toshow),
                            aes(x = !!as.name(resp), y = superiority, fill = "top"), shape = 21) +
          geom_text(data = head(res, labels.toshow), color = "#6495ED",
                    aes(x = !!as.name(resp), y = superiority, label = !!as.name(gen)), size = 3, hjust = 0, vjust = 1)
      }
      if(bottom == TRUE){
        p <- p + geom_point(data =  tail(res, labels.toshow),
                            aes(x = !!as.name(resp), y = superiority, fill = "bottom"), shape = 21) +
          geom_text(data = tail(res, labels.toshow), color = "#6495ED",
                    aes(x = !!as.name(resp), y = superiority, label = !!as.name(gen)), size = 3, hjust = 0, vjust = 1)
      }
      if(!is.null(controls)){
        p <- p + geom_label(data = res[res[[gen]] %in% controls,],
                            aes(x = !!as.name(resp), y = superiority, label = !!as.name(gen)), size = 3, hjust = 0, vjust = 1,
                            color = 'black', label.padding = unit(0.2, "lines"),
                            label.r = unit(0.1, "lines"), linewidth = 0.1)
      }
      p <- p + labs(y = "Superiority", fill = "") +
        scale_fill_manual(values = colors)
    }
  }
  if ("static" %in% method){
    orderS <- order(S, decreasing = FALSE)
    SOut <- setNames(data.frame(namesGeno, S, Ei$mean, row.names = 1:nGeno)[orderS,],
                     c(gen, "static", resp))
    res <- SOut
    labels.toshow <- ceiling((percentage*nrow(res))/100)
    res <- res[order(res[[resp]], decreasing = T),]
    if(plot == TRUE){
      p <- ggplot(res, aes(x = !!as.name(resp), y = static)) +
        geom_point(colour = "black", fill = "white", shape = 21) +
        theme
      if(top == TRUE){
        p <- p + geom_point(data = head(res, labels.toshow),
                            aes(x = !!as.name(resp), y = static, fill = "top"), shape = 21) +
          geom_text(data = head(res, labels.toshow), color = "#6495ED",
                    aes(x = !!as.name(resp), y = static, label = !!as.name(gen)), size = 3, hjust = 0, vjust = 1)
      }
      if(bottom == TRUE){
        p <- p + geom_point(data =  tail(res, labels.toshow),
                            aes(x = !!as.name(resp), y = static, fill = "bottom"), shape = 21) +
          geom_text(data = tail(res, labels.toshow), color = "#6495ED",
                    aes(x = !!as.name(resp), y = static, label = !!as.name(gen)), size = 3, hjust = 0, vjust = 1)
      }
      if(!is.null(controls)){
        p <- p + geom_label(data = res[res[[gen]] %in% controls,],
                            aes(x = !!as.name(resp), y = static, label = !!as.name(gen)), size = 3, hjust = 0, vjust = 1,
                            color = 'black', label.padding = unit(0.2, "lines"),
                            label.r = unit(0.1, "lines"), linewidth = 0.1)
      }
      p <- p + labs(y = "Static", fill = "") +
        scale_fill_manual(values = colors)
    }
  }
  if ("wricke" %in% method) {
    orderW <- order(W, decreasing = FALSE)
    WOut <- setNames(data.frame(namesGeno, W, Ei$mean, row.names = 1:nGeno)[orderW,],
                     c(gen, "wricke", resp))
    res <- WOut
    labels.toshow <- ceiling((percentage*nrow(res))/100)
    res <- res[order(res[[resp]], decreasing = T),]
    if(plot == TRUE){
      p <- ggplot(res, aes(x = !!as.name(resp), y = wricke)) +
        geom_point(colour = "black", fill = "white", shape = 21) +
        theme
      if(top == TRUE){
        p <- p + geom_point(data = head(res, labels.toshow),
                            aes(x = !!as.name(resp), y = wricke, fill = "top"), shape = 21) +
          geom_text(data = head(res, labels.toshow), color = "#6495ED",
                    aes(x = !!as.name(resp), y = wricke, label = !!as.name(gen)), size = 3, hjust = 0, vjust = 1)
      }
      if(bottom == TRUE){
        p <- p + geom_point(data =  tail(res, labels.toshow),
                            aes(x = !!as.name(resp), y = wricke, fill = "bottom"), shape = 21) +
          geom_text(data = tail(res, labels.toshow), color = "#6495ED",
                    aes(x = !!as.name(resp), y = wricke, label = !!as.name(gen)), size = 3, hjust = 0, vjust = 1)
      }
      if(!is.null(controls)){
        p <- p + geom_label(data = res[res[[gen]] %in% controls,],
                            aes(x = !!as.name(resp), y = wricke, label = !!as.name(gen)), size = 3, hjust = 0, vjust = 1,
                            color = 'black', label.padding = unit(0.2, "lines"),
                            label.r = unit(0.1, "lines"), linewidth = 0.1)
      }
      p <- p + labs(y = "Wricke's Ecovalence", fill = "") +
        scale_fill_manual(values = colors)
    }
  }
  if ("rank" %in% method) {
    orderR <- order(Ri$mean.rank, decreasing = FALSE)
    ROut <- setNames(
      data.frame(namesGeno, Ri$mean.rank, Ri$var.rank, Ri$rank, Ei$mean, row.names = 1:nGeno)[orderR,],
      c(gen, "mean.rank", "var.rank", "rank", resp))
    res <- ROut
    labels.toshow <- ceiling((percentage*nrow(res))/100)
    res <- res[order(res[[resp]], decreasing = T),]
    if(plot == TRUE){
      p <- ggplot(res, aes(x = !!as.name(resp), y = mean.rank)) +
        geom_point(colour = "black", fill = "white", shape = 21) +
        theme
      if(top == TRUE){
        p <- p + geom_point(data = head(res, labels.toshow),
                            aes(x = !!as.name(resp), y = mean.rank, fill = "top"), shape = 21)+
          geom_text(data = head(res, labels.toshow), color = "#6495ED",
                    aes(x = !!as.name(resp), y = mean.rank, label = !!as.name(gen)), size = 3, hjust = 0, vjust = 1)
      }
      if(bottom == TRUE){
        p <- p + geom_point(data =  tail(res, labels.toshow),
                            aes(x = !!as.name(resp), y = mean.rank, fill = "bottom"), shape = 21)+
          geom_text(data = tail(res, labels.toshow), color = "#6495ED",
                    aes(x = !!as.name(resp), y = mean.rank, label = !!as.name(gen)), size = 3, hjust = 0, vjust = 1)
      }
      if(!is.null(controls)){
        p <-
          p + geom_label(data = res[res[[gen]] %in% controls,],
                         aes(x = !!as.name(resp), y = mean.rank, label = !!as.name(gen)), size = 3, hjust = 0, vjust = 1,
                         color = 'black', label.padding = unit(0.2, "lines"),
                         label.r = unit(0.1, "lines"), linewidth = 0.1)
      }
      p <- p + labs(y = "Mean Ranks", fill = "")+
        scale_fill_manual(values = colors)
    }
  }
  if(!is.null(controls))
    res$controls <- res[[gen]] %in% controls
  if (is.null(p)) {
    return(list(stats = res))
  } else {
    return(list(stats = res, plot = p))
  }
}
