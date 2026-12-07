required_packages <- c("ggplot2", "survey", "survival")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Install required packages before running this script: ",
    paste(missing_packages, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(survey)
  library(survival)
})

options(survey.lonely.psu = "adjust")

data_url <- paste0(
  "https://raw.githubusercontent.com/rfordatascience/tidytuesday/main/",
  "data/2026/2026-11-17/cholesterol_mortality.csv"
)
output_dir <- file.path("outputs", "cholesterol_mortality")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

dat <- utils::read.csv(data_url, na.strings = c("", "NA"))
required_columns <- c(
  "cycle", "age", "sex", "race", "total_chol", "hdl", "ldl",
  "triglycerides", "non_hdl", "tc_hdl_ratio", "ldl_hdl_ratio",
  "died", "followup_months", "cause_of_death", "survey_weight",
  "psu", "strata"
)
missing_columns <- setdiff(required_columns, names(dat))
if (length(missing_columns)) {
  stop("The downloaded data is missing columns: ",
       paste(missing_columns, collapse = ", "))
}
if (anyNA(dat[c("cycle", "age", "sex", "race", "died",
                "followup_months", "survey_weight", "psu", "strata")])) {
  stop("Required demographic, outcome, or survey-design fields contain missing values.")
}
if (any(!dat$died %in% c(0, 1)) || any(dat$followup_months < 0) ||
    any(dat$survey_weight <= 0)) {
  stop("Unexpected values found in the mortality outcome, follow-up, or weights.")
}
if (any(dat$died == 1 & is.na(dat$cause_of_death))) {
  stop("Some deaths have no recorded cause; cause-specific models would exclude them.")
}

dat$cycle <- factor(dat$cycle, levels = unique(dat$cycle))
dat$sex <- factor(dat$sex)
dat$race <- factor(dat$race)
dat$age_group <- cut(
  dat$age,
  breaks = c(18, 30, 45, 60, Inf),
  right = FALSE,
  labels = c("18-29", "30-44", "45-59", "60+")
)
dat$log_triglycerides <- ifelse(
  dat$triglycerides > 0,
  log(dat$triglycerides),
  NA_real_
)

marker_map <- data.frame(
  marker = c(
    "total_chol", "hdl", "ldl", "log_triglycerides",
    "non_hdl", "tc_hdl_ratio", "ldl_hdl_ratio"
  ),
  source = c(
    "total_chol", "hdl", "ldl", "log_triglycerides",
    "non_hdl", "tc_hdl_ratio", "ldl_hdl_ratio"
  ),
  label = c(
    "Total cholesterol", "HDL", "LDL", "Log triglycerides",
    "Non-HDL cholesterol", "Total cholesterol / HDL",
    "LDL / HDL"
  ),
  stringsAsFactors = FALSE
)

for (i in seq_len(nrow(marker_map))) {
  source <- marker_map$source[i]
  marker <- marker_map$marker[i]
  marker_sd <- stats::sd(dat[[source]], na.rm = TRUE)
  if (!is.finite(marker_sd) || marker_sd == 0) {
    stop("Cannot standardize biomarker: ", source)
  }
  dat[[paste0("z_", marker)]] <-
    (dat[[source]] - mean(dat[[source]], na.rm = TRUE)) / marker_sd
}

dat$survey_stratum <- interaction(dat$cycle, dat$strata, drop = TRUE)
dat$survey_psu <- interaction(
  dat$cycle, dat$strata, dat$psu,
  drop = TRUE
)

cause_map <- data.frame(
  cause = c("Heart disease", "Non-heart causes"),
  event = c("event_heart_disease", "event_non_heart"),
  stringsAsFactors = FALSE
)
dat$event_heart_disease <- as.integer(
  dat$died == 1 & !is.na(dat$cause_of_death) &
    dat$cause_of_death == "Heart disease"
)
dat$event_non_heart <- as.integer(
  dat$died == 1 & !is.na(dat$cause_of_death) &
    dat$cause_of_death != "Heart disease"
)

design <- survey::svydesign(
  ids = ~survey_psu,
  strata = ~survey_stratum,
  weights = ~survey_weight,
  data = dat,
  nest = TRUE
)

observed_design <- function(design, variable) {
  design$variables$.marker_observed <-
    !is.na(design$variables[[variable]])
  subset(design, .marker_observed)
}

model_formula <- function(outcome, terms) {
  stats::as.formula(paste(outcome, "~", paste(terms, collapse = " + ")))
}

adjustment_terms <- c(
  "splines::ns(age, df = 3)", "sex", "race", "cycle"
)

extract_effect <- function(fit, term, biomarker, model_name) {
  beta <- stats::coef(fit)[term]
  standard_error <- sqrt(diag(stats::vcov(fit)))[term]
  if (length(beta) != 1L || is.na(beta) ||
      length(standard_error) != 1L || !is.finite(standard_error)) {
    stop("Could not extract model estimate for ", biomarker, " (", model_name, ").")
  }

  if (inherits(fit, "svyglm")) {
    degrees_freedom <- stats::df.residual(fit)
    if (!is.finite(degrees_freedom) || degrees_freedom <= 0) {
      degrees_freedom <- survey::degf(fit$survey.design)
    }
    critical_value <- stats::qt(0.975, df = degrees_freedom)
    p_value <- 2 * stats::pt(
      abs(beta / standard_error),
      df = degrees_freedom,
      lower.tail = FALSE
    )
  } else {
    critical_value <- stats::qnorm(0.975)
    p_value <- 2 * stats::pnorm(
      abs(beta / standard_error),
      lower.tail = FALSE
    )
  }

  data.frame(
    biomarker = biomarker,
    model = model_name,
    estimate = exp(beta),
    conf_low = exp(beta - critical_value * standard_error),
    conf_high = exp(beta + critical_value * standard_error),
    p_value = p_value,
    stringsAsFactors = FALSE
  )
}

cat("Dataset:", nrow(dat), "records;",
    sum(dat$died), "deaths across", nlevels(dat$cycle), "cycles.\n")
cat("Provided survey weights are used as supplied. Verify their pooled-cycle\n",
    "construction against the dataset documentation before interpreting population estimates.\n",
    sep = "")

missingness <- data.frame(
  biomarker = marker_map$label,
  variable = marker_map$source,
  n_available = vapply(
    marker_map$source,
    function(variable) sum(!is.na(dat[[variable]])),
    integer(1)
  ),
  n_missing = vapply(
    marker_map$source,
    function(variable) sum(is.na(dat[[variable]])),
    integer(1)
  ),
  percent_missing = vapply(
    marker_map$source,
    function(variable) mean(is.na(dat[[variable]])) * 100,
    numeric(1)
  )
)
utils::write.csv(
  missingness,
  file.path(output_dir, "biomarker_missingness.csv"),
  row.names = FALSE
)

cat("Calculating weighted descriptive summaries...\n")
descriptive_metrics <- c("total_chol", "hdl", "ldl", "triglycerides")
descriptive_labels <- c(
  total_chol = "Total cholesterol",
  hdl = "HDL",
  ldl = "LDL",
  triglycerides = "Triglycerides"
)
group_variables <- c("age_group", "sex", "race", "cycle")
descriptive_results <- list()
result_index <- 1L

for (metric in descriptive_metrics) {
  for (group_variable in group_variables) {
    estimates <- survey::svyby(
      stats::as.formula(paste0("~", metric)),
      stats::as.formula(paste0("~", group_variable)),
      design,
      survey::svymean,
      na.rm = TRUE,
      vartype = "se",
      keep.names = FALSE
    )
    estimates <- as.data.frame(estimates)
    se_column <- grep("^se($|\\.)", names(estimates), value = TRUE)[1]
    if (is.na(se_column)) {
      stop("Could not find standard errors for ", metric, " by ", group_variable)
    }

    group_values <- as.character(estimates[[group_variable]])
    counts <- vapply(group_values, function(group_value) {
      sum(
        as.character(dat[[group_variable]]) == group_value &
          !is.na(dat[[metric]])
      )
    }, integer(1))
    marker_label <- unname(descriptive_labels[metric])
    descriptive_results[[result_index]] <- data.frame(
      group_variable = group_variable,
      group = group_values,
      biomarker = marker_label,
      n_unweighted = counts,
      weighted_mean = estimates[[metric]],
      standard_error = estimates[[se_column]],
      conf_low = estimates[[metric]] - 1.96 * estimates[[se_column]],
      conf_high = estimates[[metric]] + 1.96 * estimates[[se_column]],
      stringsAsFactors = FALSE
    )
    result_index <- result_index + 1L
  }
}
descriptive_results <- do.call(rbind, descriptive_results)
utils::write.csv(
  descriptive_results,
  file.path(output_dir, "weighted_descriptive_summary.csv"),
  row.names = FALSE
)

for (group_variable in group_variables) {
  plot_data <- descriptive_results[
    descriptive_results$group_variable == group_variable, ,
    drop = FALSE
  ]
  plot <- ggplot(
    plot_data,
    aes(x = group, y = weighted_mean, group = biomarker)
  ) +
    geom_line(color = "#3973AC", linewidth = 0.5) +
    geom_point(color = "#174A7E", size = 1.8) +
    geom_errorbar(
      aes(ymin = conf_low, ymax = conf_high),
      width = 0.15,
      color = "#174A7E"
    ) +
    facet_wrap(~biomarker, scales = "free_y", ncol = 2) +
    labs(
      title = paste("Weighted cholesterol measures by", group_variable),
      x = group_variable,
      y = "Weighted mean (95% CI)"
    ) +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))
  ggplot2::ggsave(
    file.path(output_dir, paste0("descriptive_by_", group_variable, ".png")),
    plot,
    width = 10,
    height = 8,
    dpi = 160
  )
}

cat("Fitting survey-weighted mortality and survival models...\n")
logistic_results <- list()
survival_results <- list()
nonlinearity_results <- list()
spline_fits <- list()

for (i in seq_len(nrow(marker_map))) {
  marker <- marker_map$marker[i]
  z_marker <- paste0("z_", marker)
  marker_label <- marker_map$label[i]
  marker_design <- observed_design(design, z_marker)

  logistic_fit <- survey::svyglm(
    model_formula("died", c(z_marker, adjustment_terms)),
    design = marker_design,
    family = stats::quasibinomial()
  )
  logistic_row <- extract_effect(
    logistic_fit, z_marker, marker_label, "Survey-weighted logistic regression"
  )
  logistic_row$n_unweighted <- nrow(marker_design$variables)
  logistic_results[[i]] <- logistic_row

  linear_formula <- model_formula(
    "Surv(followup_months, died)",
    c(z_marker, adjustment_terms)
  )
  linear_fit <- survey::svycoxph(linear_formula, design = marker_design)
  survival_row <- extract_effect(
    linear_fit, z_marker, marker_label, "Survey-weighted Cox (linear)"
  )
  survival_row$n_unweighted <- nrow(marker_design$variables)
  survival_row$events <- sum(marker_design$variables$died)
  survival_results[[i]] <- survival_row

  spline_formula <- model_formula(
    "Surv(followup_months, died)",
    c(paste0("splines::ns(", z_marker, ", df = 3)"), adjustment_terms)
  )
  spline_fit <- survey::svycoxph(spline_formula, design = marker_design)
  comparison <- stats::anova(
    linear_fit,
    spline_fit,
    method = "Wald",
    test = "F"
  )
  nonlinearity_results[[i]] <- data.frame(
    biomarker = marker_label,
    n_unweighted = nrow(marker_design$variables),
    events = sum(marker_design$variables$died),
    nonlinear_df = comparison$df,
    nonlinear_F = comparison$Ftest,
    p_nonlinear = comparison$p,
    stringsAsFactors = FALSE
  )
  spline_fits[[marker]] <- spline_fit
}

logistic_results <- do.call(rbind, logistic_results)
logistic_results$p_adjusted_BH <- stats::p.adjust(
  logistic_results$p_value, method = "BH"
)
survival_results <- do.call(rbind, survival_results)
survival_results$p_adjusted_BH <- stats::p.adjust(
  survival_results$p_value, method = "BH"
)
nonlinearity_results <- do.call(rbind, nonlinearity_results)
nonlinearity_results$p_adjusted_BH <- stats::p.adjust(
  nonlinearity_results$p_nonlinear, method = "BH"
)
utils::write.csv(
  logistic_results,
  file.path(output_dir, "mortality_logistic_associations.csv"),
  row.names = FALSE
)
utils::write.csv(
  survival_results,
  file.path(output_dir, "all_cause_survival_cox.csv"),
  row.names = FALSE
)
utils::write.csv(
  nonlinearity_results,
  file.path(output_dir, "survival_nonlinearity_tests.csv"),
  row.names = FALSE
)

curve_results <- list()
curve_index <- 1L
for (i in seq_len(nrow(marker_map))) {
  marker <- marker_map$marker[i]
  z_marker <- paste0("z_", marker)
  fit <- spline_fits[[marker]]
  marker_values <- dat[[z_marker]]
  curve_range <- stats::quantile(
    marker_values, probs = c(0.025, 0.975), na.rm = TRUE
  )
  z_values <- seq(curve_range[1], curve_range[2], length.out = 100)
  newdata <- data.frame(
    age = rep(stats::median(dat$age), length(z_values)),
    sex = factor(rep(levels(dat$sex)[1], length(z_values)),
                 levels = levels(dat$sex)),
    race = factor(rep(levels(dat$race)[1], length(z_values)),
                  levels = levels(dat$race)),
    cycle = factor(rep(levels(dat$cycle)[1], length(z_values)),
                   levels = levels(dat$cycle))
  )
  newdata[[z_marker]] <- z_values
  reference_data <- newdata[1, , drop = FALSE]
  reference_data[[z_marker]] <- 0

  prediction_terms <- stats::delete.response(stats::terms(fit))
  design_matrix <- stats::model.matrix(
    prediction_terms, newdata, contrasts.arg = fit$contrasts
  )
  reference_matrix <- stats::model.matrix(
    prediction_terms, reference_data, contrasts.arg = fit$contrasts
  )
  coefficients <- stats::coef(fit)
  covariance <- stats::vcov(fit)[names(coefficients), names(coefficients),
                                  drop = FALSE]
  design_matrix <- design_matrix[, names(coefficients), drop = FALSE]
  reference_matrix <- reference_matrix[, names(coefficients), drop = FALSE]
  contrast_matrix <- sweep(
    design_matrix, 2, as.numeric(reference_matrix[1, ]), "-"
  )
  log_hazard_ratio <- as.numeric(contrast_matrix %*% coefficients)
  standard_error <- sqrt(pmax(
    0,
    rowSums((contrast_matrix %*% covariance) * contrast_matrix)
  ))
  curve_results[[curve_index]] <- data.frame(
    biomarker = marker_map$label[i],
    z_score = z_values,
    hazard_ratio = exp(log_hazard_ratio),
    conf_low = exp(log_hazard_ratio - 1.96 * standard_error),
    conf_high = exp(log_hazard_ratio + 1.96 * standard_error)
  )
  curve_index <- curve_index + 1L
}
curve_results <- do.call(rbind, curve_results)
utils::write.csv(
  curve_results,
  file.path(output_dir, "survival_spline_curves.csv"),
  row.names = FALSE
)
curve_plot <- ggplot(
  curve_results,
  aes(x = z_score, y = hazard_ratio)
) +
  geom_ribbon(aes(ymin = conf_low, ymax = conf_high), alpha = 0.18) +
  geom_line(color = "#174A7E", linewidth = 0.7) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray40") +
  facet_wrap(~biomarker, scales = "free_y", ncol = 2) +
  labs(
    title = "Adjusted all-cause mortality hazard across biomarker levels",
    subtitle = "Survey-weighted spline Cox models; reference is the sample mean",
    x = "Biomarker (standard deviations from mean)",
    y = "Hazard ratio"
  ) +
  theme_minimal(base_size = 11)
ggplot2::ggsave(
  file.path(output_dir, "survival_nonlinearity.png"),
  curve_plot,
  width = 10,
  height = 12,
  dpi = 160
)

cat("Fitting cause-specific Cox models...\n")
cause_results <- list()
cause_index <- 1L
for (cause_index_map in seq_len(nrow(cause_map))) {
  cause <- cause_map$cause[cause_index_map]
  event_variable <- cause_map$event[cause_index_map]
  for (i in seq_len(nrow(marker_map))) {
    marker <- marker_map$marker[i]
    z_marker <- paste0("z_", marker)
    marker_design <- observed_design(design, z_marker)
    cause_formula <- model_formula(
      paste0("Surv(followup_months, ", event_variable, ")"),
      c(z_marker, adjustment_terms)
    )
    fit <- survey::svycoxph(cause_formula, design = marker_design)
    row <- extract_effect(
      fit, z_marker, marker_map$label[i],
      paste("Cause-specific Cox:", cause)
    )
    row$cause <- cause
    row$n_unweighted <- nrow(marker_design$variables)
    row$events <- sum(marker_design$variables[[event_variable]])
    cause_results[[cause_index]] <- row
    cause_index <- cause_index + 1L
  }
}
cause_results <- do.call(rbind, cause_results)
cause_results$p_adjusted_BH <- ave(
  cause_results$p_value,
  cause_results$cause,
  FUN = function(p) stats::p.adjust(p, method = "BH")
)
utils::write.csv(
  cause_results,
  file.path(output_dir, "cause_specific_cox.csv"),
  row.names = FALSE
)

cat("Fitting subgroup interaction and subgroup-specific models...\n")
moderators <- c("age_group", "sex", "race")
interaction_results <- list()
subgroup_results <- list()
interaction_index <- 1L
subgroup_index <- 1L

for (i in seq_len(nrow(marker_map))) {
  marker <- marker_map$marker[i]
  z_marker <- paste0("z_", marker)
  marker_label <- marker_map$label[i]
  marker_design <- observed_design(design, z_marker)

  for (moderator in moderators) {
    adjusters <- adjustment_terms
    if (moderator %in% c("sex", "race")) {
      adjusters <- setdiff(adjusters, moderator)
    }
    interaction_formula <- model_formula(
      "Surv(followup_months, died)",
      c(paste0(z_marker, " * ", moderator), adjusters)
    )
    interaction_fit <- survey::svycoxph(
      interaction_formula,
      design = marker_design
    )
    interaction_test <- survey::regTermTest(
      interaction_fit,
      stats::as.formula(paste0("~", z_marker, ":", moderator)),
      method = "Wald"
    )
    interaction_results[[interaction_index]] <- data.frame(
      biomarker = marker_label,
      moderator = moderator,
      n_unweighted = nrow(marker_design$variables),
      events = sum(marker_design$variables$died),
      interaction_df = interaction_test$df,
      interaction_F = interaction_test$Ftest,
      p_interaction = interaction_test$p,
      stringsAsFactors = FALSE
    )
    interaction_index <- interaction_index + 1L

    subgroup_levels <- levels(dat[[moderator]])
    for (subgroup_level in subgroup_levels) {
      subgroup_design <- marker_design
      subgroup_design$variables$.in_subgroup <-
        !is.na(subgroup_design$variables[[moderator]]) &
        subgroup_design$variables[[moderator]] == subgroup_level
      subgroup_design <- subset(subgroup_design, .in_subgroup)

      subgroup_formula <- model_formula(
        "Surv(followup_months, died)",
        c(z_marker, adjusters)
      )
      subgroup_fit <- survey::svycoxph(
        subgroup_formula,
        design = subgroup_design
      )
      subgroup_row <- extract_effect(
        subgroup_fit,
        z_marker,
        marker_label,
        paste("Subgroup Cox:", moderator, subgroup_level)
      )
      subgroup_row$moderator <- moderator
      subgroup_row$subgroup <- subgroup_level
      subgroup_row$n_unweighted <- nrow(subgroup_design$variables)
      subgroup_row$events <- sum(subgroup_design$variables$died)
      subgroup_results[[subgroup_index]] <- subgroup_row
      subgroup_index <- subgroup_index + 1L
    }
  }
}

interaction_results <- do.call(rbind, interaction_results)
interaction_results$p_adjusted_BH <- ave(
  interaction_results$p_interaction,
  interaction_results$moderator,
  FUN = function(p) stats::p.adjust(p, method = "BH")
)
subgroup_results <- do.call(rbind, subgroup_results)
utils::write.csv(
  interaction_results,
  file.path(output_dir, "subgroup_interaction_tests.csv"),
  row.names = FALSE
)
utils::write.csv(
  subgroup_results,
  file.path(output_dir, "subgroup_survival_estimates.csv"),
  row.names = FALSE
)

cat("\nAll analyses completed. Results saved in ", output_dir, ".\n", sep = "")
cat("\nAll-cause Cox estimates (HR per SD):\n")
print(survival_results[
  order(survival_results$p_value),
  c("biomarker", "estimate", "conf_low", "conf_high",
    "p_value", "p_adjusted_BH", "n_unweighted", "events")
], row.names = FALSE)
cat("\nNonlinearity tests:\n")
print(nonlinearity_results[
  order(nonlinearity_results$p_nonlinear),
  c("biomarker", "nonlinear_df", "p_nonlinear", "p_adjusted_BH")
], row.names = FALSE)
