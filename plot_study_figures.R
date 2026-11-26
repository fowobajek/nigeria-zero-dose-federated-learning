# Render the manuscript figures from the unzipped aggregate results.
# Rscript plot_study_figures.R path/to/aggregate/results path/to/figures
library(ggplot2)
library(grid)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Supply the aggregate results directory followed by the figure directory.")
}
input <- normalizePath(args[1], mustWork = TRUE)
output <- args[2]
dir.create(output, recursive = TRUE, showWarnings = FALSE)
read_result <- function(file) read.csv(file.path(input, file), check.names = FALSE)
format_count <- function(count) format(count, big.mark = ",", scientific = FALSE, trim = TRUE)

# Each panel uses the same material, widths and colours in the TIFF and reading copy.
save_tiff <- function(file, width, height, draw) {
  grDevices::tiff(file.path(output, file), width = width, height = height, units = "in",
                  res = 600, compression = "lzw", type = "cairo", bg = "white")
  on.exit(grDevices::dev.off())
  draw()
}

draw_flow <- function() {
  eligibility <- read_result("eligibility.csv")
  cohort <- read_result("Table_1_cohort.csv")
  flow <- read_result("cohort_flow.csv")
  stopifnot(all(eligibility$eligible_before_outcome - eligibility$unclassifiable ==
                eligibility$included), nrow(flow) == 3L,
            identical(cohort$year, eligibility$year),
            identical(cohort$children, eligibility$included),
            sum(cohort$children) == flow$n[1], sum(cohort$events) == flow$events[1],
            sum(cohort$PSUs) == flow$psus[1], sum(flow$n[-1L]) == flow$n[1])
  ink <- "#243C4A"
  edge <- "#53717E"
  grid.newpage()
  box <- function(x, y, width, height, heading, text, fill) {
    grid.roundrect(x, y, width, height, r = unit(1.5, "mm"),
                   gp = gpar(fill = fill, col = edge, lwd = 0.9))
    grid.text(heading, x, y + height * 0.21,
              gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 11, col = ink))
    grid.text(text, x, y - height * 0.18,
              gp = gpar(fontfamily = "Arial", fontsize = 10, lineheight = 1.07, col = ink))
  }
  link <- function(x, y, end = TRUE) {
    grid.lines(x, y, gp = gpar(col = edge, lwd = 1.05),
               arrow = if (end) arrow(length = unit(2, "mm"), type = "closed") else NULL)
  }
  counts <- function(i) {
    paste0(format_count(flow$n[i]), " children in ", format_count(flow$psus[i]),
           " sampling units\n", format_count(flow$events[i]), " with zero-dose status")
  }
  link(c(.36, .36), c(.80, .62))
  link(c(.36, .685), c(.715, .715))
  link(c(.36, .36), c(.415, .32), FALSE)
  link(c(.26, .74), c(.32, .32), FALSE)
  link(c(.26, .26), c(.32, .235))
  link(c(.74, .74), c(.32, .235))
  box(.36, .89, .64, .18, "Living children aged 12–23 months",
      paste(format_count(sum(eligibility$eligible_before_outcome)),
            "with positive survey weights"), "#EDF4F6")
  box(.835, .715, .30, .16, "Status unclassifiable",
      paste(format_count(sum(eligibility$unclassifiable)), "children excluded"), "#F4F4F2")
  box(.36, .515, .64, .20, "Children with recorded first-dose status",
      counts(1), "#E1EEF1")
  box(.26, .13, .47, .21, "Development, 2008–2018", counts(2), "#EDF4F6")
  box(.74, .13, .47, .21, "Temporal evaluation, 2024", counts(3), "#EDF4F6")
}

draw_clients <- function() {
  clients <- read_result("Table_clients.csv")
  years <- sort(unique(clients$year))
  stopifnot(all(table(clients$state, clients$year) == 1L))
  totals <- aggregate(n ~ state, clients, sum)
  ranked <- totals$state[order(-totals$n, totals$state)]
  clients$block <- ifelse(match(clients$state, ranked) <= ceiling(length(ranked) / 2), 1L, 2L)
  clients$state <- factor(clients$state, levels = rev(ranked))
  clients$survey <- factor(clients$year, levels = years)
  colours <- c("2008" = "#0072B2", "2013" = "#D55E00", "2018" = "#009E73", "2024" = "#785B94")
  plot <- ggplot(clients, aes(n, state, fill = survey)) +
    geom_col(position = position_dodge2(width = .88, padding = .07, reverse = TRUE),
             width = .86, orientation = "y") +
    facet_wrap(~block, ncol = 2, scales = "free_y") +
    scale_fill_manual(values = colours) +
    scale_x_continuous(breaks = c(0, 100, 200, 300, 400),
                       limits = c(0, 400), expand = expansion(mult = c(0, .02))) +
    labs(x = "Eligible children", y = NULL, fill = "Survey") +
    theme_minimal(base_size = 10, base_family = "Arial") +
    theme(
      axis.text = element_text(colour = "#253642", size = 9),
      axis.title.x = element_text(size = 10, margin = margin(t = 5)),
      panel.grid.major.x = element_line(colour = "grey86", linewidth = .22),
      panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
      panel.spacing.x = unit(4.5, "mm"), strip.text = element_blank(),
      legend.position = "bottom", legend.key.size = unit(3, "mm"),
      legend.title = element_text(size = 9.5), legend.text = element_text(size = 9),
      legend.margin = margin(0, 0, 0, 0),
      plot.margin = margin(4, 5, 3, 4)
    )
  print(plot)
}

draw_calibration <- function() {
  calibration <- read_result("primary_calibration.csv")
  methods <- c(central = "A. Centralised network", FedProx = "B. FedProx", ridge = "C. Ridge regression",
               FedAvg = "D. FedAvg", SCAFFOLD = "E. SCAFFOLD", boosting = "F. Boosting")
  stopifnot(setequal(unique(calibration$model), names(methods)))
  calibration$model <- factor(calibration$model, levels = names(methods), labels = methods)
  plot <- ggplot(calibration, aes(predicted, observed)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey58", linetype = 2, linewidth = .4) +
    geom_line(colour = "#155469", linewidth = .55) +
    geom_point(colour = "#155469", size = 1.55) +
    facet_wrap(~model, ncol = 3) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    scale_x_continuous(breaks = c(0, .5, 1), labels = c("0", "0.5", "1")) +
    scale_y_continuous(breaks = c(0, .5, 1), labels = c("0", "0.5", "1")) +
    labs(x = "Predicted probability of zero-dose status", y = "Observed weighted proportion") +
    theme_bw(base_size = 10, base_family = "Arial") +
    theme(panel.spacing.x = unit(4, "mm"), panel.grid.minor = element_blank(),
          strip.background = element_blank(), strip.text = element_text(face = "bold", size = 10),
          axis.text = element_text(size = 9),
          panel.grid.major = element_line(colour = "grey93", linewidth = .25),
          panel.border = element_rect(colour = "grey70", linewidth = .35))
  print(plot)
}

save_tiff("Fig1.tif", 6.8, 3.85, draw_flow)
save_tiff("Fig2.tif", 7.2, 6.2, draw_clients)
save_tiff("Fig3.tif", 7.2, 5.1, draw_calibration)
