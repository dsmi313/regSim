# Build a single set of manuscript figures from the two plotting passes.
# Called by sim_everything.R, or run scripts/plot_main_saved.R using saved RDS.
collector <- getOption("regsim.figure_collector")
if (is.null(collector)) stop("Figure collector is not set.")
out <- file.path("figures", "manuscript")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (f in c(paste0("Fig", 1:7, ".png"), paste0("FigS", 1:6, ".png"))) {
  a <- collector[[paste(0.55, f)]]; b <- collector[[paste(0.90, f)]]
  if (is.null(a) || is.null(b)) stop("Missing figure pass: ", f)
  if (f %in% c("Fig2.png", "Fig4.png", "Fig5.png", "Fig7.png")) {
    title <- function(rate) cowplot::ggdraw() + cowplot::draw_label(paste0("Bass: ", rate, "% legal release"), fontface = "bold")
    panel <- function(x, rate) cowplot::plot_grid(title(rate), x$plot, ncol = 1, rel_heights = c(.035, 1))
    p <- cowplot::plot_grid(panel(a, 55), panel(b, 90), ncol = 2)
    ggplot2::ggsave(file.path(out, f), p, width = 2 * a$width, height = a$height + .5, dpi = 300, bg = "white", limitsize = FALSE)
  } else ggplot2::ggsave(file.path(out, f), a$plot, width = a$width, height = a$height, dpi = 300, bg = "white", limitsize = FALSE)
}
cat("Saved combined manuscript figures to ", out, "\n", sep = "")
