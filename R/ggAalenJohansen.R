utils::globalVariables(c("id", "time"))

ggAJ.fit <- function(data_input, conf.type) {
  survival::survfit(survival::Surv(tstart, tstop, event) ~ 1, data = data_input,
                    id = id, conf.type = conf.type,
                    se.fit = conf.type != "none")
}

# probability of being in `state` at `times`, read off the Aalen–Johansen step function
ggAJ.pstate <- function(fit, state, times) {
  k <- match(state, fit$states)
  if (is.na(k)) return(rep(0, length(times)))
  i <- findInterval(times, fit$time)
  output <- rep(fit$p0[[k]], length(times))
  output[i > 0] <- fit$pstate[i[i > 0], k]
  return(output)
}

ggAJ.bootstrap <- function(data_input, state, censorname, n_boot) {
  factors <- unique(data_input$strata)
  output <- list()
  for (f in factors) {
    subdata_input <- data_input[data_input$strata == f,]
    # every step of a resampled curve falls on one of these times
    times <- sort(unique(c(0, subdata_input$tstop[subdata_input$event != censorname])))
    surv <- ggAJ.pstate(ggAJ.fit(subdata_input, "none"), state, times)
    ids <- unique(subdata_input$id)
    rows_by_id <- split(seq_len(nrow(subdata_input)), subdata_input$id)
    boot <- matrix(NA_real_, n_boot, length(times))
    for (b in seq_len(n_boot)) {
      draw <- ids[sample.int(length(ids), replace = TRUE)]
      rows <- rows_by_id[as.character(draw)]
      boot_input <- subdata_input[unlist(rows),]
      # a patient drawn twice counts as two patients
      boot_input$id <- rep(seq_along(draw), lengths(rows))
      boot[b,] <- ggAJ.pstate(ggAJ.fit(boot_input, "none"), state, times)
    }
    lower <- upper <- rep(NA_real_, length(times))
    for (j in seq_along(times)) {
      limits <- stats::quantile(boot[, j], c(0.025, 0.975))
      lower[j] <- limits[[1]]
      upper[j] <- limits[[2]]
    }
    output[[as.character(f)]] <- data.frame("time" = times, "surv" = surv,
                                            "lower" = lower, "upper" = upper, "strata" = f)
  }
  return(do.call(rbind, output))
}

ggAJ.logit <- function(data_input, state) {
  factors <- unique(data_input$strata)
  output <- list()
  for (f in factors) {
    fit <- ggAJ.fit(data_input[data_input$strata == f,], "logit")
    k <- match(state, fit$states)
    p0 <- fit$p0[[k]]
    output[[as.character(f)]] <- data.frame(
      "time" = c(0, fit$time),
      "surv" = c(p0, fit$pstate[, k]),
      "lower" = c(p0, fit$lower[, k]),
      "upper" = c(p0, fit$upper[, k]),
      "strata" = f)
  }
  return(do.call(rbind, output))
}

################################################################################

#' Aalen–Johansen plot
#'
#' Generates a plot of the Aalen–Johansen estimate¹ of the probability of being
#' in one state of a multistate model (for example, the probability of being in
#' response²), with optional confidence intervals and a table of the number
#' under follow-up.
#' @param id Vector of patient identifiers.
#' @param tstart Numeric vector of interval start times.
#' @param tstop Numeric vector of interval stop times.
#' @param event Vector of the state entered at `tstop`, or `censorname` if the
#' interval ends in censoring.
#' @param group Optional integer vector grouping variable (one value per row;
#' constant within patient).
#' @param state String naming the state whose probability is plotted.
#' @param breaks.s Y-axis (probability) tick marks. Default = `seq(0, 1, 0.25)`.
#' @param breaks.t X-axis (time) tick marks. Default =
#' `seq(0, max(tstop), by = 12)`.
#' @param censorname Value of `event` that indicates censoring. Default =
#' `"censor"`.
#' @param CI String indicating the CI type:
#'   \itemize{
#'     \item `"none"`: none
#'     \item Pointwise confidence intervals:
#'     \itemize{
#'       \item `"logit"` (default): infinitesimal jackknife variance with logit
#'       transformation
#'       \item `"bootstrap"`: percentile bootstrap, resampling patients within
#'       `group`
#'     }
#'   }
#' @param CI.n.boot Number of bootstrap resamples for `CI = "bootstrap"`.
#' Default = `1000`.
#' @param CI.seed Optional random seed for `CI = "bootstrap"`.
#' @param line.width Line width of the curves. Default = `0.5`.
#' @param margin.risk Numeric value specifying the horizontal spacing between
#' the table labels and the table. Default = `16`.
#' @param max.t Optional numeric value specifying the maximum time up to which
#' the plot and table are displayed.
#' @param risk.table Integer specifying the table mode:
#' \itemize{
#'   \item `0`: No table
#'   \item `1`: Labelled table
#'   \item `2` (default): Color-coded table
#' }
#' @param risk.table.prop Relative height of the table. Default = `0.1`.
#' @param risk.table.zero Logical; if `TRUE`, numbers under follow-up of zero
#' are shown as `0`, otherwise they are left blank. Default = `FALSE`.
#' @param textsize.risk Table text size. Default = `12`.
#' @param title.s Y-axis (probability) title. Default =
#' `paste("Probability in", state)`.
#' @inheritParams ggKM
#' @return A `ggplot` (and `patchwork` if `risk.table` ≥ `1`) object.
#' The returned object stores additional data as attributes:
#' \itemize{
#'   \item Processed input data: `attr(x, "id")`, `attr(x, "tstart")`,
#'   `attr(x, "tstop")`, `attr(x, "event")`,
#'   `attr(x, "group")`, `attr(x, "state")`
#'   \item Aalen–Johansen estimates (truncated at `max.t`):
#'   \itemize{
#'     \item `attr(x, "AJ_time")`: step times
#'     \item `attr(x, "AJ_pstate")`: probability of being in `state`
#'     \item `attr(x, "AJ_lower")`: lower confidence limits
#'     \item `attr(x, "AJ_upper")`: upper confidence limits
#'     \item `attr(x, "AJ_group")`: grouping variable
#'   }
#' }
#' @details
#' Each row of the input is one interval `(tstart, tstop]` for a patient, ending
#' with entry into the state `event` or with censoring. All patients start in a
#' common initial state, and the state occupied during each interval follows
#' from the patient's previous events. The data are checked by 
#' `survival::survfit()`, which requires each patient's intervals to be 
#' contiguous and non-overlapping. The number under follow-up at time *t* is the 
#' number of patients whose last `tstop` is at least *t*.
#' @references
#' 1. Aalen, O.O. and Johansen, S., 1978. An empirical transition matrix for
#' non-homogeneous Markov chains based on censored observations.
#' *Scandinavian Journal of Statistics*, 5(3), pp. 141–150.
#' 2. Temkin, N.R., 1978. An analysis for transient states with application to
#' tumor shrinkage. *Biometrics*, 34(4), pp. 571–580.
#' @examples
#' data <- survival::myeloid
#' data <- survival::tmerge(data[, c("id", "trt")], data, id = id,
#'                          death = event(futime, death), cr = event(crtime),
#'                          relapse = event(rltime))
#' data$event <- ifelse(data$death == 1, "death",
#'                      ifelse(data$relapse == 1, "relapse",
#'                             ifelse(data$cr == 1, "CR", "censor")))
#' fig1 <- ggAJ(data$id, data$tstart * 12 / 365.2425, data$tstop * 12 / 365.2425,
#'              data$event, as.numeric(data$trt == "B"), state = "CR",
#'              legend.labels = c("Arm A", "Arm B"),
#'              title.s = "Probability of being in CR", title.t = "Time (months)")
#' print(fig1)
#' @export
ggAJ <- function(id, tstart, tstop, event, group = NULL, state,
                 breaks.s = seq(0, 1, 0.25), breaks.t = NULL, censorname = "censor",
                 CI = "logit", CI.alpha = 0.2, CI.n.boot = 1000, CI.seed = NULL,
                 colors = c("#0087BD", "#C40233", "#009F6B", "#F47600",
                            "#8E52BD", "#62B2B6",  "#FFD300", "#EC9696"),
                 grid.color = grDevices::rgb(0.95, 0.95, 0.95),
                 grid.s = seq(0, 1, 0.25), grid.t = NULL, grid.width = 0.5,
                 legend.direction = "vertical", legend.just = c("right", "top"),
                 legend.label.pos = "left",
                 legend.labels = NULL, legend.ncol = NULL, legend.nrow = NULL,
                 legend.pos = c(1, 1), legend.text.align = 1,
                 margin.plot.b = 0, margin.plot.l = 0, margin.plot.r = 0, margin.plot.t = 4,
                 margin.risk = 16, line.width = 0.5, max.t = NULL,
                 risk.table = 2, risk.table.prop = 0.1, risk.table.zero = FALSE,
                 t.labels = NULL,
                 textsize.axis = 12, textsize.legend = 12, textsize.risk = 12,
                 title.s = NULL, title.t = "Time") {
  if (is.null(group)) group <- rep(1, length(id))
  n_missing <- sum(is.na(id) | is.na(tstart) | is.na(tstop) | is.na(event) | is.na(group))
  if (n_missing > 0) stop("[ggAJ] id, tstart, tstop, event and group must not contain missing values")
  event <- as.character(event)
  states <- unique(event)
  states <- states[states != censorname]
  if (sum(states == state) == 0) stop("[ggAJ] state not found in event")
  colors <- c(colors, "#00000000") # need an extra dummy color
  group <- as.numeric(group)
  n_group <- length(unique(group))
  if (n_group == 1) legend.pos = "none"
  if (is.null(breaks.t)) breaks.t <- seq(0, max(tstop), by = 12)
  if (is.null(legend.labels)) legend.labels <- 0:(n_group - 1)
  if (is.null(t.labels)) t.labels <- breaks.t
  if (is.null(title.s)) title.s <- paste("Probability in", state)
  # the first level of event must be censoring
  data_input <- data.frame("id" = id, "tstart" = tstart, "tstop" = tstop,
                           "event" = factor(event, levels = c(censorname, states)),
                           "strata" = group, "time" = tstop)
  if (CI == "bootstrap") {
    if (!is.null(CI.seed)) set.seed(CI.seed)
    data_summary <- ggAJ.bootstrap(data_input, state, censorname, CI.n.boot)
  } else if (CI == "logit" | CI == "none") {
    data_summary <- ggAJ.logit(data_input, state)
  } else stop("[ggAJ] invalid CI")
  if (is.null(max.t)) max.t <- max(tstop)
  x_lim <- c(0, max.t)
  data_step <- ggKM.step(data_summary, data_input, max.t)
  levels_order <- sort(unique(group)) # enforce factor level order consistency
  data_step$fstrata <- factor(data_step$strata, levels = levels_order)
  data_pruned <- data_step[!is.na(data_step$lower),]
  g_AJ <- ggplot2::ggplot(data_step, ggplot2::aes(time, surv, color = fstrata, fill = fstrata)) +
    ggplot2::coord_cartesian(ylim = c(0, 1), xlim = x_lim, clip = "off") +
    ggplot2::geom_hline(yintercept = grid.s, color = grid.color, linewidth = grid.width) +
    ggplot2::geom_vline(xintercept = grid.t, color = grid.color, linewidth = grid.width) +
    ggplot2::guides(color = ggplot2::guide_legend(label.position = legend.label.pos, ncol = legend.ncol, nrow = legend.nrow),
                    fill  = ggplot2::guide_legend(label.position = legend.label.pos, ncol = legend.ncol, nrow = legend.nrow)) +
    ggplot2::labs(x = title.t, y = title.s, color = NULL) +
    ggplot2::scale_color_manual(
      name = "",
      values = colors,
      labels = legend.labels,
      aesthetics = c("color", "fill")
    ) +
    ggplot2::scale_x_continuous(breaks = breaks.t, labels = t.labels, expand = c(0, 0)) +
    ggplot2::scale_y_continuous(breaks = breaks.s, expand = c(0, 0)) +
    ggplot2::theme_classic() +
    ggplot2::theme(axis.text = ggplot2::element_text(size = textsize.axis),
                   axis.text.y = ggplot2::element_text(margin = ggplot2::margin(r = 1)),
                   axis.title.x = ggplot2::element_text(size = textsize.axis),
                   legend.background = ggplot2::element_rect(fill = NA, color = NA),
                   legend.box.background = ggplot2::element_rect(fill = NA, color = NA),
                   legend.direction = legend.direction,
                   legend.justification = legend.just,
                   legend.position = legend.pos,
                   legend.text = ggplot2::element_text(size = textsize.legend),
                   legend.text.align = legend.text.align,
                   legend.title = ggplot2::element_blank(),
                   plot.margin = ggplot2::margin(t = margin.plot.t, r = margin.plot.r,
                                                 b = margin.plot.b, l = margin.plot.l))
  if (CI != "none") {
    g_AJ <- g_AJ +
      ggplot2::geom_ribbon(data = data_pruned,
                           ggplot2::aes(ymin = lower, ymax = upper, fill = fstrata),
                           alpha = CI.alpha, colour = NA)
  }
  g_AJ <- g_AJ + ggplot2::geom_line(linewidth = line.width)
  if (risk.table >= 1) {
    # number under follow-up: patients whose last tstop is at least t
    data_last <- data_input[order(data_input$id, -data_input$tstop),]
    data_last <- data_last[!duplicated(data_last$id),]
    data_risk <- data.frame(
      time = rep(breaks.t, n_group),
      strata = rep(levels_order, each = length(breaks.t)),
      n_risk = NA_real_
    )
    for (i in seq_len(nrow(data_risk))) {
      data_risk$n_risk[i] <- sum(data_last$strata == data_risk$strata[i] &
                                   data_last$tstop >= data_risk$time[i])
    }
    if (!risk.table.zero) data_risk <- data_risk[data_risk$n_risk > 0,]
    data_risk$n_risk <- formatC(data_risk$n_risk, format = "f", digits = 0)
    if (risk.table == 1) {
      if (n_group > 1) {
        data_risk$strata <- as.character(data_risk$strata)
        data_risk <- rbind(data.frame(time = 0, strata = "Under follow-up:", n_risk = ""), data_risk)
        data_risk$strata <- factor(data_risk$strata,
                                   levels = c("Under follow-up:", as.character(levels_order)),
                                   labels = c("Under follow-up:", legend.labels))
      } else {
        data_risk$strata <- "Under follow-up:"
      }
      g_risk <- ggplot2::ggplot(data_risk[data_risk$time <= max.t,],
                                ggplot2::aes(time, strata, label = n_risk)) +
        ggplot2::coord_cartesian(xlim = x_lim, clip = "off") +
        ggplot2::geom_text(size = textsize.risk * 127/360) +
        ggplot2::scale_x_continuous(breaks = breaks.t, expand = c(0, 0)) +
        ggplot2::scale_y_discrete(expand = c(0, 0), limits = rev) +
        ggplot2::theme_classic() +
        ggplot2::theme(
          axis.line = ggplot2::element_blank(),
          axis.text.x = ggplot2::element_blank(),
          axis.text.y = ggplot2::element_text(margin = ggplot2::margin(r = margin.risk),
                                              size = textsize.risk),
          axis.ticks = ggplot2::element_blank(),
          axis.title = ggplot2::element_blank(),
          panel.grid = ggplot2::element_blank()
        )
    } else if (risk.table == 2) {
      data_risk$strata <- factor(data_risk$strata, levels = levels_order)
      colors_risk <- colors[seq_len(n_group)]
      g_risk <- ggplot2::ggplot(
        data_risk[data_risk$time <= max.t,],
        ggplot2::aes(time, strata, label = n_risk)) +
        ggplot2::coord_cartesian(xlim = x_lim, clip = "off") +
        ggplot2::geom_text(ggplot2::aes(color = strata), size = textsize.risk * 127/360) +
        ggplot2::scale_color_manual(values = colors_risk, guide = "none", drop = FALSE) +
        ggplot2::scale_x_continuous(breaks = breaks.t, expand = c(0, 0)) +
        ggplot2::scale_y_discrete(expand = c(0, 0), limits = rev(levels(data_risk$strata))) +
        ggplot2::theme_classic() + ggplot2::ggtitle(" ") +
        ggplot2::theme(
          axis.line   = ggplot2::element_blank(),
          axis.text.x = ggplot2::element_blank(),
          axis.text.y = ggplot2::element_blank(),
          axis.ticks  = ggplot2::element_blank(),
          axis.title  = ggplot2::element_blank(),
          panel.grid  = ggplot2::element_blank(),
          plot.title = ggplot2::element_text(hjust = 0, size = textsize.axis,
                                             margin = ggplot2::margin(b = 0)),
          plot.title.position = "plot"
        ) + ggplot2::labs(y = NULL) +
        ggplot2::annotation_custom(
          grid::textGrob(
            "Under\nfollow-up", rot = 90, x = grid::unit(-2.75, "lines"),
            gp = grid::gpar(fontsize = textsize.axis)
          )
        )
    } else stop("[ggAJ] invalid risk.table")
    if (risk.table == 2) {
      y_lab <- "" # dummy title for spacing
    } else {
      y_lab <- NULL
    }
    g_AJ <- g_AJ + ggplot2::labs(y = y_lab) +
      ggplot2::annotation_custom(
        grid::textGrob(
          title.s, rot = 90, x = grid::unit(-2.75, "lines"),
          gp = grid::gpar(fontsize = textsize.axis)
        )
      )
    g <- g_AJ / g_risk +
      patchwork::plot_layout(heights = c(((1 - risk.table.prop) / risk.table.prop), 1))
  } else {
    g <- g_AJ
  }
  attr(g, "id") <- id
  attr(g, "tstart") <- tstart
  attr(g, "tstop") <- tstop
  attr(g, "event") <- event
  attr(g, "group") <- group
  attr(g, "state") <- state
  attr(g, "AJ_time") <- data_pruned$time
  attr(g, "AJ_pstate") <- data_pruned$surv
  attr(g, "AJ_lower") <- data_pruned$lower
  attr(g, "AJ_upper") <- data_pruned$upper
  attr(g, "AJ_group") <- data_pruned$strata
  return(g)
}