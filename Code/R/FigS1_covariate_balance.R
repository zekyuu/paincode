# Figure S1. Covariate balance before and after propensity score matching

library(haven)
library(dplyr)
library(ggplot2)

root <- "."
balance <- read_dta(file(file.path(root, "Output", "psm_balance.dta"), "rb"))
balance <- balance |>
  mutate(cohort = factor(cohort, levels = c("HRS", "ELSA")),
         covariate = ifelse(cohort == "ELSA" &
                              covariate == "Attention and calculation",
                            "Semantic fluency", covariate))

before <- balance |>
  transmute(cohort, covariate, smd = smd_before,
            balance = if_else(abs(smd_before) > 0.1, "Imbalanced", "Balanced"))
after <- balance |>
  transmute(cohort, covariate, smd = smd_after)

figure <- ggplot() +
  geom_vline(xintercept = c(-0.1, 0.1), linetype = "dashed",
             color = "#F16A6A") +
  geom_segment(data = balance,
               aes(x = smd_before, xend = smd_after, y = covariate, yend = covariate),
               color = "#BFC0C0", linewidth = 0.28) +
  geom_point(data = before, aes(x = smd, y = covariate, color = balance),
             shape = 1, size = 2) +
  geom_point(data = after, aes(x = smd, y = covariate),
             color = "#007900", size = 2) +
  scale_color_manual(values = c(Balanced = "#007900",
                                Imbalanced = "#F16A6A")) +
  scale_x_continuous(breaks = seq(-0.6, 0.6, 0.2),
                     labels = scales::label_number(accuracy = 0.1)) +
  coord_cartesian(xlim = c(-0.6, 0.6)) +
  facet_wrap(~ cohort, ncol = 2, scales = "free_y") +
  labs(x = "Standardized mean difference", y = NULL, color = NULL) +
  theme_bw(base_family = "Times New Roman", base_size = 10) +
  theme(panel.grid.minor = element_blank())

ggsave(file.path(root, "Output", "FigS1_covariate_balance.pdf"),
       figure, width = 10, height = 6)
