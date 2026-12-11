# Slide figure: receiver separation, stable PGEE covariates with GEE and LASSO for comparison.
# Reads output/explore_pgee_full_set3.csv (from analysis/explore_pgee_full.R 3).
# Writes figures/separation_coefs.pdf. Run from the repository root:
#   Rscript analysis/fig_separation_coefs.R
suppressMessages(library(ggplot2))

r <- read.csv("output/explore_pgee_full_set3.csv")
r <- r[r$stab_exc >= 0.8, ]                     # stable set: kept in >= 80% of half-samples

labels <- c(rt_go = "Route: go", rt_hitch = "Route: hitch", rt_in = "Route: in", rt_post = "Route: post",
            rt_out = "Route: out", rt_corner = "Route: corner", rt_cross = "Route: cross", rt_slant = "Route: slant",
            cushion = "Defender's start distance", man = "Man coverage", cov2 = "Cover 2 zone",
            cov0 = "Cover 0", red_zone = "Red zone", s0 = "Moving at the snap", ytg = "Yards to go")
r$label <- ifelse(r$term %in% names(labels), labels[r$term], r$term)
r$label <- factor(r$label, levels = r$label[order(r$pgee_1se_exc)])

long <- rbind(data.frame(label = r$label, method = "GEE",   est = r$gee_exc),
              data.frame(label = r$label, method = "LASSO", est = r$lasso_1se),
              data.frame(label = r$label, method = "PGEE",  est = r$pgee_1se_exc))
long$method <- factor(long$method, levels = c("PGEE", "GEE", "LASSO"))

p <- ggplot(long, aes(est, label, colour = method, shape = method)) +
  geom_vline(xintercept = 0, colour = "grey70") +
  geom_point(size = 2.6, stroke = 1) +
  scale_colour_manual(values = c(PGEE = "#5B3FA0", GEE = "grey55", LASSO = "#E0882B")) +
  scale_shape_manual(values = c(PGEE = 16, GEE = 1, LASSO = 4)) +
  labs(x = "Effect on separation (SD per SD of covariate)", y = NULL, colour = NULL, shape = NULL) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "top", panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())

dir.create("figures", showWarnings = FALSE)
ggsave("figures/separation_coefs.pdf", p, width = 5.5, height = 5, device = "pdf")
cat("Wrote figures/separation_coefs.pdf\n")
