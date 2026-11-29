# Figure S2. Propensity score distributions before and after matching

library(haven)
library(dplyr)
library(ggplot2)

root <- "."
scores <- read_dta(file(file.path(root, "Output", "psm_diagnostics_long.dta"), "rb")) |>
  mutate(
    cohort = factor(cohort, levels = c("HRS", "ELSA")),
    group = if_else(pain_group == 1, "First moderate/severe report",
                    "No moderate/severe report")
  )

before <- scores |> mutate(sample = "Before matching")
after <- scores |>
  filter(psm_sample == 1) |>
  mutate(sample = "After matching")
scores <- bind_rows(before, after) |>
  mutate(sample = factor(sample,
                         levels = c("Before matching", "After matching")))

figure <- ggplot(scores, aes(x = propensity_score, color = group)) +
  geom_density(linewidth = 0.6) +
  facet_grid(cohort ~ sample) +
  labs(x = "Propensity score", y = "Density", color = NULL) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank())

ggsave(file.path(root, "Output", "FigS2_propensity_scores.pdf"),
       figure, width = 10, height = 6)
