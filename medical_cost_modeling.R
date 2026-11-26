# Medical Cost Modeling in R
# Dataset: https://www.kaggle.com/datasets/mirichoi0218/insurance
# Run the full script in a Kaggle R notebook, or use Rscript locally.
# No external R packages are required.
#
# Both screening flags are computed on the complete sample. The cleaned
# sample excludes observations flagged by either rule, reproducing the
# report's 1,127 rows and AIC values with the Kaggle data.

csv_path <- Sys.getenv("INSURANCE_CSV", unset = "insurance.csv")
if (!file.exists(csv_path) && csv_path == "insurance.csv" && dir.exists("/kaggle/input")) {
  candidates <- list.files(
    "/kaggle/input", pattern = "^insurance[.]csv$", recursive = TRUE,
    full.names = TRUE
  )
  if (length(candidates) == 1L) {
    csv_path <- candidates[[1L]]
  } else if (length(candidates) > 1L) {
    stop("Several insurance.csv files were found. Set INSURANCE_CSV to the intended file.")
  }
}
if (!file.exists(csv_path)) {
  stop("Add the Medical Cost Personal Datasets input on Kaggle or put insurance.csv next to the script.")
}

required_columns <- c("charges", "age", "sex", "bmi", "children", "smoker", "region")
raw <- read.csv(csv_path, stringsAsFactors = FALSE)
missing_columns <- setdiff(required_columns, names(raw))
if (length(missing_columns)) {
  stop("Missing columns: ", paste(missing_columns, collapse = ", "))
}
insurance <- raw[complete.cases(raw[required_columns]), required_columns, drop = FALSE]
insurance$sex <- relevel(factor(insurance$sex), ref = "female")
insurance$smoker <- relevel(factor(insurance$smoker), ref = "no")
insurance$region <- relevel(factor(insurance$region), ref = "southeast")
if (any(!is.finite(insurance$charges) | insurance$charges <= 0)) {
  stop("Charges must be finite and positive for the log and Gamma models.")
}

# 1. Explore charges and reconstruct the sensitivity analysis in the report.
full_formula <- charges ~ age + sex + bmi + children + smoker + region
linear_full <- lm(full_formula, data = insurance)
charge_limits <- boxplot.stats(insurance$charges)$stats[c(1L, 5L)]
within_whiskers <- with(insurance, charges >= charge_limits[1L] & charges <= charge_limits[2L])
cook_distance <- cooks.distance(linear_full)
cook_threshold <- 4 / nrow(insurance)
within_cook_threshold <- cook_distance <= cook_threshold
analysis_data <- droplevels(
  insurance[within_whiskers & within_cook_threshold, , drop = FALSE]
)

cat("\nObservation counts\n")
print(c(
  complete = nrow(insurance),
  after_boxplot_screen_only = sum(within_whiskers),
  after_cook_screen_only = sum(within_cook_threshold),
  after_both_screens = nrow(analysis_data)
))
boxplot(insurance$charges, main = "Medical charges", ylab = "Charges (USD)")
plot(charges ~ age, data = insurance, main = "Charges by age", ylab = "Charges (USD)")
plot(cook_distance, type = "h", main = "Cook's distance on the complete sample")
abline(h = cook_threshold, col = "red", lty = 2)

# 2. Fit OLS and compare fit before and after screening.
linear_model <- lm(full_formula, data = analysis_data)
linear_null <- lm(charges ~ 1, data = analysis_data)
cat("\nMultiple linear regression\n")
print(summary(linear_model))
cat("\nOLS fit on each analysis sample\n")
print(rbind(
  complete = c(adjusted_R2 = summary(linear_full)$adj.r.squared,
               residual_SE = sigma(linear_full)),
  screened = c(adjusted_R2 = summary(linear_model)$adj.r.squared,
               residual_SE = sigma(linear_model))
))

# 3. Select variables by AIC and check collinearity.
selection_scope <- list(lower = formula(linear_null), upper = full_formula)
forward_model <- step(linear_null, scope = selection_scope, direction = "forward", trace = 0)
stepwise_model <- step(linear_null, scope = selection_scope, direction = "both", trace = 0)
cat("\nAIC-based variable selection\n")
print(formula(forward_model))
print(formula(stepwise_model))
print(AIC(forward_model, stepwise_model))

# Generalized VIF uses the coefficient correlation matrix and term groups.
coefficient_correlation <- cov2cor(vcov(linear_model)[-1L, -1L, drop = FALSE])
term_index <- attr(model.matrix(linear_model), "assign")[-1L]
terms_in_model <- attr(terms(linear_model), "term.labels")
gvif <- vapply(seq_along(terms_in_model), function(i) {
  in_term <- term_index == i
  det(coefficient_correlation[in_term, in_term, drop = FALSE]) *
    det(coefficient_correlation[!in_term, !in_term, drop = FALSE]) /
    det(coefficient_correlation)
}, numeric(1))
term_df <- tabulate(term_index, nbins = length(terms_in_model))
cat("\nCollinearity diagnostics\n")
print(data.frame(term = terms_in_model, GVIF = gvif, df = term_df,
                 adjusted_GVIF = gvif^(1 / (2 * term_df))))
predictor_matrix <- model.matrix(stepwise_model)[, -1L, drop = FALSE]
standardized_coefficients <- coef(stepwise_model)[colnames(predictor_matrix)] *
  apply(predictor_matrix, 2L, sd) / sd(analysis_data$charges)
cat("\nStandardized stepwise coefficients\n")
print(sort(standardized_coefficients, decreasing = TRUE))

# 4. Test categorical predictors and study OLS residuals.
smoker_model <- lm(charges ~ smoker, data = analysis_data)
smoker_sex_model <- lm(charges ~ smoker + sex, data = analysis_data)
cat("\nNested ANOVA: add smoker, then sex\n")
print(anova(linear_null, smoker_model, smoker_sex_model))
cat("\nGlobal F-test for the full OLS model\n")
print(anova(linear_null, linear_model))

log_model <- lm(update(full_formula, log(charges) ~ .), data = analysis_data)
cat("\nShapiro-Wilk tests on OLS residuals before and after logging charges\n")
print(shapiro.test(residuals(linear_model)))
print(shapiro.test(residuals(log_model)))

# Studentized Breusch-Pagan statistic from the auxiliary regression.
auxiliary_data <- transform(analysis_data, squared_residual = residuals(linear_model)^2)
auxiliary_model <- lm(update(full_formula, squared_residual ~ .), data = auxiliary_data)
bp_df <- length(coef(auxiliary_model)) - 1L
bp_statistic <- nobs(auxiliary_model) * summary(auxiliary_model)$r.squared
cat("\nStudentized Breusch-Pagan test\n")
print(c(statistic = bp_statistic, df = bp_df,
        p_value = pchisq(bp_statistic, bp_df, lower.tail = FALSE)))
plot(linear_model, which = c(1L, 2L))
plot(log_model, which = c(1L, 2L))

# 5. Fit a Gamma GLM with log link to the same charges used for OLS.
gamma_model <- glm(full_formula, data = analysis_data, family = Gamma(link = "log"))
cat("\nGamma regression\n")
print(summary(gamma_model))
cat("\nProportion of null deviance explained\n")
print(1 - deviance(gamma_model) / gamma_model$null.deviance)
cat("\nMultiplicative associations with expected charges\n")
print(exp(coef(gamma_model)))

gamma_residuals <- residuals(gamma_model, type = "deviance")
hist(gamma_residuals, main = "Gamma deviance residuals", xlab = "Residual")
plot(fitted(gamma_model), gamma_residuals,
     xlab = "Fitted charges", ylab = "Deviance residual")
abline(h = 0, lty = 2)
gamma_cook <- cooks.distance(gamma_model)
gamma_threshold <- 4 / nobs(gamma_model)
plot(gamma_cook, type = "h", main = "Cook's distance for Gamma regression")
abline(h = gamma_threshold, col = "red", lty = 2)
cat("\nGamma observations above the Cook's distance threshold\n")
print(sum(gamma_cook > gamma_threshold))

cat("\nNested likelihood-ratio comparisons for region and sex\n")
print(anova(update(gamma_model, . ~ . - region), gamma_model, test = "LRT"))
print(anova(update(gamma_model, . ~ . - sex), gamma_model, test = "LRT"))

cat("\nAIC and BIC on the same observations and response scale\n")
print(AIC(linear_model, gamma_model))
print(BIC(linear_model, gamma_model))
