# Table S4. Subgroup analyses of within-pain-group slope change

Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")
library(haven)
library(lme4)
library(mice)

subgroups <- c("age_group", "sex_imp", "edu_imp", "wealth_imp",
               "married_imp", "smoke_imp", "drink_imp", "hibpe_imp",
               "diabe_imp", "hearte_imp", "lunge_imp", "arthre_imp",
               "cancre_imp")
covariates <- setdiff(subgroups, "age_group")
outcomes <- c("cognitive_z", "orientation_z", "calculation_z", "memory_z")

subgroup_labels <- c(
  age_group = "Age", sex_imp = "Sex", edu_imp = "Education",
  wealth_imp = "Household wealth", married_imp = "Marital status",
  smoke_imp = "Current smoking", drink_imp = "Alcohol use",
  hibpe_imp = "Hypertension", diabe_imp = "Diabetes",
  hearte_imp = "Heart disease", lunge_imp = "Chronic lung disease",
  arthre_imp = "Arthritis", cancre_imp = "Cancer"
)
level_labels <- list(
  age_group = c("<70 years", ">=70 years"),
  sex_imp = c("Male", "Female"),
  edu_imp = c("Below high school", "High school or above"),
  wealth_imp = c("Low", "Intermediate", "High"),
  married_imp = c("Not married", "Married"),
  smoke_imp = c("No", "Yes"), drink_imp = c("No", "Yes"),
  hibpe_imp = c("No", "Yes"), diabe_imp = c("No", "Yes"),
  hearte_imp = c("No", "Yes"), lunge_imp = c("No", "Yes"),
  arthre_imp = c("No", "Yes"), cancre_imp = c("No", "Yes")
)

pool_effect <- function(fits, terms) {
  beta <- vapply(fits, function(fit) sum(fixef(fit)[terms]), numeric(1))
  variance <- vapply(fits, function(fit) {
    sum(as.matrix(vcov(fit))[terms, terms, drop = FALSE])
  }, numeric(1))
  pooled <- pool.scalar(beta, variance)
  se <- sqrt(pooled$t)
  margin <- qt(0.975, pooled$df) * se
  c(estimate = pooled$qbar, lb = pooled$qbar - margin,
    ub = pooled$qbar + margin,
    p = 2 * pt(-abs(pooled$qbar / se), pooled$df))
}

rows <- list()
for (study in c("HRS", "ELSA")) {
  for (outcome in outcomes) {
    variables <- c("_mi_m", "cohort", "psm_sample", "pid_num", "time",
                   "pain_group", "time_after_pain", "age_f", outcome,
                   subgroups)
    data <- read_dta("Output/two_cohorts_mi_psm_long.dta",
                     col_select = tidyselect::all_of(variables))
    data <- subset(data, cohort == study & psm_sample == 1 & `_mi_m` > 0)
    outcome_label <- if (outcome == "cognitive_z") "Global cognition" else
      if (outcome == "orientation_z") "Orientation" else
        if (outcome == "memory_z") "Episodic memory" else
          if (study == "HRS") "Attention and calculation" else
            "Semantic fluency"

    for (subgroup in subgroups) {
      controls <- setdiff(covariates, subgroup)
      age_term <- if (subgroup == "age_group") "" else "age_f +"
      model <- as.formula(paste(
        outcome, "~ time * pain_group * factor(", subgroup, ") +",
        "time_after_pain * factor(", subgroup, ") +", age_term,
        paste(paste0("factor(", controls, ")"), collapse = " + "),
        "+ (1 + time | pid_num)"
      ))
      fits <- lapply(1:20, function(m) {
        lmer(model, data = subset(data, `_mi_m` == m), REML = FALSE)
      })

      levels <- if (subgroup == "wealth_imp") 1:3 else 0:1
      fixed_names <- names(fixef(fits[[1]]))
      interaction_terms <- fixed_names[
        grepl("time_after_pain", fixed_names, fixed = TRUE) &
          grepl(paste0("factor(", subgroup, ")"), fixed_names,
                fixed = TRUE)
      ]
      if (subgroup == "wealth_imp") {
        reduced <- update(model,
                          paste(". ~ . - time_after_pain:factor(", subgroup, ")"))
        reduced_fits <- lapply(1:20, function(m) {
          lmer(reduced, data = subset(data, `_mi_m` == m), REML = FALSE)
        })
        p_interaction <- summary(D1(as.mira(fits), as.mira(reduced_fits)))$
          comparisons$p.value[1]
      } else {
        p_interaction <- pool_effect(fits, interaction_terms)["p"]
      }

      first <- subset(data, `_mi_m` == 1 & !is.na(data[[outcome]]))
      first <- first[!duplicated(first$pid_num), ]
      for (level in levels) {
        terms <- "time_after_pain"
        if (level != min(levels)) {
          term <- fixed_names[
            grepl("time_after_pain", fixed_names, fixed = TRUE) &
              grepl(paste0("factor(", subgroup, ")", level),
                    fixed_names, fixed = TRUE)
          ]
          stopifnot(length(term) == 1)
          terms <- c(terms, term)
        }
        effect <- pool_effect(fits, terms)
        rows[[length(rows) + 1]] <- data.frame(
          study = study, outcome = outcome, outcome_label = outcome_label,
          subgroup = subgroup, subgroup_label = subgroup_labels[[subgroup]],
          level = level, level_label = level_labels[[subgroup]][level - min(levels) + 1],
          estimate = unname(effect["estimate"]),
          lb = unname(effect["lb"]), ub = unname(effect["ub"]),
          p = unname(effect["p"]), p_interaction = unname(p_interaction),
          participants = sum(first[[subgroup]] == level, na.rm = TRUE),
          pain_participants = sum(first[[subgroup]] == level &
                                    first$pain_group == 1, na.rm = TRUE),
          imputations = 20,
          subgroup_order = match(subgroup, subgroups)
        )
      }
    }
    cat(study, outcome, "complete\n")
  }
}

results <- do.call(rbind, rows)
write_dta(results, "Output/subgroup_estimates.dta")

table <- data.frame(
  "Cohort" = results$study,
  "Outcome" = results$outcome_label,
  "Subgroup" = results$subgroup_label,
  "Level" = results$level_label,
  "Participants in imputation 1" = results$participants,
  "Pain participants in imputation 1" = results$pain_participants,
  "Imputations" = results$imputations,
  "β (95% CI)" = sprintf("%.3f (%.3f, %.3f)", results$estimate,
                         results$lb, results$ub),
  "P value" = results$p,
  "P for interaction" = results$p_interaction,
  check.names = FALSE
)
table$`P value` <- ifelse(table$`P value` < 0.001, "<0.001",
                          sprintf("%.3f", table$`P value`))
table$`P for interaction` <- ifelse(table$`P for interaction` < 0.001,
                                    "<0.001", sprintf("%.3f", table$`P for interaction`))
writexl::write_xlsx(table, "Output/TableS4_subgroup_analysis.xlsx")
