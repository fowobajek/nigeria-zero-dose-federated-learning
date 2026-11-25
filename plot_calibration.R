plot_calibration <- function(source_csv, destination) {
  library(ggplot2)
  calibration <- read.csv(source_csv)
  calibration$model <- factor(
    calibration$model,
    levels = c("central", "FedProx", "ridge", "FedAvg", "SCAFFOLD", "boosting"),
    labels = c("Centralised network", "FedProx", "Ridge regression",
               "FedAvg", "SCAFFOLD", "Boosting")
  )

  plot <- ggplot(calibration, aes(predicted, observed)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey58",
                linetype = 2, linewidth = 0.4) +
    geom_line(colour = "#155469", linewidth = 0.55) +
    geom_point(colour = "#155469", size = 1.55) +
    facet_wrap(~model, ncol = 3) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    labs(x = "Predicted probability of zero-dose status",
         y = "Observed weighted proportion") +
    theme_bw(base_size = 10) +
    theme(
      panel.spacing.x = grid::unit(4, "mm"),
      panel.grid.minor = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold"),
      panel.grid.major = element_line(colour = "grey93", linewidth = 0.25),
      panel.border = element_rect(colour = "grey70", linewidth = 0.35)
    )

  ggsave(destination, plot, width = 7.2, height = 5.1, dpi = 600,
         compression = "lzw", bg = "white")
}
