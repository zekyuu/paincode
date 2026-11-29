# FigS4. Third cognitive domain subgroup analysis

library(haven)
library(dplyr)
library(ggplot2)

root <- "."

results <- read_dta(file(file.path(root, "Output", "subgroup_estimates.dta"), "rb")) |>
  filter(outcome == "calculation_z") |>
  arrange(subgroup_order, level) |>
  mutate(
    label = paste(subgroup_label, level_label, sep = ": "),
    label = factor(label, levels = rev(unique(label)))
  )

figure <- ggplot(results, aes(x = label, y = estimate)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(ymin = lb, ymax = ub), width = 0.15) +
  geom_point(size = 1.8) +
  coord_flip() +
  facet_wrap(~ study, ncol = 2) +
  labs(x = NULL, y = "Within-pain-group annual slope change (SD/year)") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank())

ggsave(
  file.path(root, "Output", "FigS4_attention_calculation_semantic_fluency_subgroup.pdf"),
  figure,
  width = 12,
  height = 10
)
