# Figure for archive/R/revision-impact.R (run that first). Output: archive/figs/revision-impact.png
source("R/01-style.R")
out <- "archive/figs"
x <- readRDS("data/revision_impact_results.rds")
B <- x$B |> mutate(h = factor(horizon))
phase_cols <- c("All weeks" = "black", "Rising" = "#D55E00", "Falling" = "#0072B2")
pd <- position_dodge(width = 0.5)

# B. pass-through
pA <- B |> filter(name == "k_ens") |>
    ggplot(aes(h, est)) +
    geom_hline(yintercept = 1, colour = "grey60", linewidth = 0.8, linetype = 2) +
    geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.8) + geom_point(size = 3) +
    scale_y_continuous(limits = c(0, 1.25), breaks = seq(0, 1.25, 0.25), labels = scales::percent) +
    grid_y + labs(title = "B. Share of the first-report error the ensemble carries",
                  subtitle = "Dashed line: the FluSight baseline carries all of it",
                  x = "Horizon (weeks)", y = "Pass-through")

# A. revision cost by direction of the epidemic
cost <- B |> filter(str_detect(name, "^(ens|base)_")) |>
    separate_wider_delim(name, "_", names = c("model", "phase")) |>
    mutate(model = factor(model, c("ens", "base"),
                          c("FluSight ensemble (estimated)", "FluSight baseline (exact)")),
           phase = factor(phase, names(phase_cols)))
pB <- ggplot(cost, aes(h, 100 * est, colour = phase)) +
    geom_hline(yintercept = 0, colour = "grey40") +
    geom_linerange(aes(ymin = 100 * lo, ymax = 100 * hi), position = pd, linewidth = 0.8) +
    geom_point(position = pd, size = 3) +
    facet_wrap(~model) + scale_colour_manual(values = phase_cols) + grid_y +
    theme(legend.position = "top", legend.justification = "left") +
    labs(title = "A. Revision cost: % of WIS that would disappear if first reports were final",
         x = "Horizon (weeks)", y = "Revision cost (% of WIS)")

# C. why not a regression on log WIS: it fails on the baseline
chk <- B |> filter(name %in% c("base_All weeks", "reg_base")) |>
    mutate(method = if_else(name == "reg_base", "Regression on log WIS", "Exact (re-scored)"))
pC <- ggplot(chk, aes(h, 100 * est, colour = method)) +
    geom_hline(yintercept = 0, colour = "grey40") +
    geom_linerange(aes(ymin = 100 * lo, ymax = 100 * hi), position = pd, linewidth = 0.8) +
    geom_point(position = pd, size = 3) +
    scale_colour_manual(values = c("Exact (re-scored)" = "grey40", "Regression on log WIS" = "#CC79A7")) +
    grid_y + theme(legend.position = "top", legend.justification = "left") +
    labs(title = "C. Check on the baseline: a regression gets it wrong",
         x = "Horizon (weeks)", y = "Baseline revision cost (% of WIS)")

p <- plot_grid(pB, plot_grid(pA, pC, nrow = 1, align = "h"), ncol = 1, rel_heights = c(1.05, 1))
save_fig(p, "revision-impact.png", 13, 10)
