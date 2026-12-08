library(lavaan)

ess <- read.csv("k6/Duomenys/ESS10.csv", stringsAsFactors = FALSE)
v <- c("ppltrst", "pplfair", "pplhlp", "trstlgl", "trstplc", "stfdem")

lt <- ess[ess$cntry == "LT", c(v, "pspwght")]
for (x in v) lt[[x]][lt[[x]] %in% c(77, 88, 99)] <- NA   # trūkstamos reikšmės



# Modelio prielaidos #####################################################
## Normalumas ###########################################################

hist_directory <- "k10/lt_histograms"
qq_directory <- "k10/lt_qqplots"

dir.create(hist_directory, showWarnings = FALSE, recursive = TRUE)
dir.create(qq_directory, showWarnings = FALSE, recursive = TRUE)

for (current_variable in v) {
  values <- lt[[current_variable]]
  values <- values[!is.na(values)]
  
  if (length(values) < 2) {
    next
  }
  
  # Histograma
  histogram_breaks <- seq(from = min(values) - 0.5, to = max(values) + 0.5, by = 1)
  hist_file_path <- file.path(hist_directory, paste0("hist_LT_", current_variable, ".png"))
  
  png(filename = hist_file_path, width = 900, height = 600, res = 120)
  hist(
    values,
    breaks = histogram_breaks,
    main = paste("Lietuva (LT) histograma:", current_variable),
    xlab = current_variable,
    ylab = "Dažnis"
  )
  dev.off()
  
  # Normalumo Q-Q grafikas
  qq_file_path <- file.path(qq_directory, paste0("qq_LT_", current_variable, ".png"))
  
  png(filename = qq_file_path, width = 900, height = 600, res = 120)
  qqnorm(
    values,
    main = paste("Lietuva (LT) Q-Q grafikas:", current_variable),
    xlab = "Teoriniai kvantiliai",
    ylab = "Imties kvantiliai"
  )
  qqline(values, lwd = 2, lty = 2)
  dev.off()
}

# Isskirciu nera (kas gerai)
# Normalumo taip pat (kas blogai)

library(car)

lt_boxcox <- lt
lambda_values <- numeric(length(v))
names(lambda_values) <- v

base_dir <- "k10"
hist_dir <- file.path(base_dir, "lt_boxcox_histograms")
qq_dir <- file.path(base_dir, "lt_boxcox_qqplots")

dir.create(hist_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(qq_dir, showWarnings = FALSE, recursive = TRUE)

shapiro_results <- data.frame(
  variable = v,
  n_used = NA_integer_,
  lambda = NA_real_,
  sw_raw_W = NA_real_,
  sw_raw_p = NA_real_,
  sw_bc_W = NA_real_,
  sw_bc_p = NA_real_,
  stringsAsFactors = FALSE
)

for (i in seq_along(v)) {
  current_variable <- v[i]
  raw_values <- lt[[current_variable]]
  non_missing_idx <- which(!is.na(raw_values))
  values <- raw_values[non_missing_idx]
  
  if (length(values) < 2 || length(unique(values)) < 2) {
    next
  }
  
  # Shapiro-Wilk testas reikalauja 3–5000 reikšmių; didesnei imčiai imamasi atsitiktinė imtis (seed nustatytas)
  sw_sample <- values
  if (length(sw_sample) > 5000) {
    set.seed(123)
    sw_sample <- sample(sw_sample, size = 5000)
  }
  
  sw_raw <- if (length(sw_sample) >= 3) shapiro.test(sw_sample) else NULL
  
  # Box-Cox reikalauja reikšmių > 0; jei yra <= 0, pridedame poslinkį
  shift_amount <- if (min(values) <= 0) abs(min(values)) + 1 else 0
  shifted_values <- values + shift_amount
  
  pt_fit <- powerTransform(shifted_values ~ 1, family = "bcPower")
  best_lambda <- as.numeric(pt_fit$lambda)
  lambda_values[current_variable] <- best_lambda
  
  transformed_values <- bcPower(shifted_values, lambda = best_lambda)
  lt_boxcox[[current_variable]][non_missing_idx] <- transformed_values
  
  sw_sample_bc <- transformed_values[seq_along(sw_sample)]
  if (length(values) > 5000) {
    set.seed(123)
    sw_sample_bc <- transformed_values[sample(seq_along(transformed_values), size = 5000)]
  }
  sw_bc <- if (length(sw_sample_bc) >= 3) shapiro.test(sw_sample_bc) else NULL
  
  shapiro_results$n_used[i] <- length(values)
  shapiro_results$lambda[i] <- best_lambda
  if (!is.null(sw_raw)) {
    shapiro_results$sw_raw_W[i] <- unname(sw_raw$statistic)
    shapiro_results$sw_raw_p[i] <- sw_raw$p.value
  }
  if (!is.null(sw_bc)) {
    shapiro_results$sw_bc_W[i] <- unname(sw_bc$statistic)
    shapiro_results$sw_bc_p[i] <- sw_bc$p.value
  }
  
  # Histograma
  hist_path <- file.path(hist_dir, paste0("hist_LT_boxcox_", current_variable, ".png"))
  png(filename = hist_path, width = 900, height = 600, res = 120)
  hist(
    transformed_values,
    breaks = "Sturges",
    main = paste0("Lietuva (LT), Box-Cox (lambda = ", round(best_lambda, 2), "): ", current_variable),
    xlab = paste0("bcPower(", current_variable, ")"),
    ylab = "Dažnis"
  )
  dev.off()
  
  # Normalumo Q-Q grafikas
  qq_path <- file.path(qq_dir, paste0("qq_LT_boxcox_", current_variable, ".png"))
  png(filename = qq_path, width = 900, height = 600, res = 120)
  qqnorm(
    transformed_values,
    main = paste0("Q-Q grafikas, Box-Cox (lambda = ", round(best_lambda, 2), "): ", current_variable),
    xlab = "Teoriniai kvantiliai",
    ylab = "Imties kvantiliai"
  )
  qqline(transformed_values, lwd = 2, lty = 2)
  dev.off()
}

write.csv(shapiro_results, file.path(base_dir, "shapiro_wilk_lt_boxcox.csv"), row.names = FALSE)
print(shapiro_results, digits = 4)


# trstplc taikom tranformacija, nes labai skiriasi nuo normalaus

library(car)

target_variable <- "trstplc"
raw_values <- lt[[target_variable]]
non_missing_idx <- which(!is.na(raw_values))
values <- raw_values[non_missing_idx]

shift_amount <- if (min(values) <= 0) abs(min(values)) + 1 else 0
shifted_values <- values + shift_amount

pt_fit <- powerTransform(shifted_values ~ 1, family = "bcPower")
best_lambda <- as.numeric(pt_fit$lambda)

lt$trstplc_boxcox <- NA_real_
lt$trstplc_boxcox[non_missing_idx] <- bcPower(shifted_values, lambda = best_lambda)






## Praleistos reiksmes #####################################

# 1. Missing percentage per variable in v
missing_per_var <- colMeans(is.na(lt[v])) * 100

missing_summary <- data.frame(
  variable = v,
  missing_n = colSums(is.na(lt[v])),
  total_n = nrow(lt),
  missing_pct = round(missing_per_var, 2),
  row.names = NULL
)
print(missing_summary)

# 2. Overall missing cell percentage across all variables in v
overall_missing_pct <- mean(is.na(lt[v])) * 100
cat(sprintf("\nOverall missing cells in v: %.2f%%\n", overall_missing_pct))

# 3. Percentage of rows with at least one missing value (impact of listwise deletion)
incomplete_rows_pct <- mean(!complete.cases(lt[v])) * 100
cat(sprintf("Rows with at least one NA (dropped under listwise deletion): %.2f%%\n", incomplete_rows_pct))

## Multikolinearumo problema #############################

vif_table <- data.frame(
  variable = v,
  vif = NA_real_,
  stringsAsFactors = FALSE
)

for (i in seq_along(v)) {
  target <- v[i]
  predictors <- setdiff(v, target)
  formula_str <- paste(target, "~", paste(predictors, collapse = " + "))
  fit_i <- lm(as.formula(formula_str), data = lt, na.action = na.omit)
  r2_i <- summary(fit_i)$r.squared
  vif_val <- if (r2_i < 1) 1 / (1 - r2_i) else Inf
  vif_table$vif[i] <- vif_val
}

print(vif_table, digits = 3)


## Tiesiškumo patikra (CFA faktorių įverčiai) #############

cfa_lin_model <- '
  social =~ ppltrst + pplfair + pplhlp
  legal  =~ trstlgl + trstplc_boxcox
'
cfa_lin_fit <- cfa(cfa_lin_model, data = lt, estimator = "MLR", missing = "fiml")
fs_lin <- as.data.frame(lavPredict(cfa_lin_fit, method = "Bartlett"))
fs_lin$stfdem <- lt$stfdem

cat("\n--- Tiesiškumo patikra (kvadratinio nario p-reikšmės) ---\n")
cat(sprintf("legal ~ social + social^2:  p = %.3f\n",
            summary(lm(legal ~ social + I(social^2), data = fs_lin))$coefficients[3, 4]))
cat(sprintf("stfdem ~ social + social^2: p = %.3f\n",
            summary(lm(stfdem ~ social + I(social^2), data = fs_lin))$coefficients[3, 4]))
cat(sprintf("stfdem ~ legal + legal^2:   p = %.3f\n",
            summary(lm(stfdem ~ legal + I(legal^2), data = fs_lin))$coefficients[3, 4]))


#########

cat("n =", nrow(lt), "\n\n")

model_m0 <- '
  # matavimo dalis
  social =~ ppltrst + pplfair + pplhlp     # socialinis pasitikėjimas
  legal  =~ trstlgl + trstplc_boxcox              # pasitikėjimas teisine sistema (teismai, policija)

  # indikatorių likutinių paklaidų kovariacija
  ppltrst ~~ pplfair

  # struktūrinė dalis
  stfdem ~ a*legal + b*social
  social ~~ legal
'

model_m1 <- '
  # matavimo dalis
  social =~ ppltrst + pplfair + pplhlp     # socialinis pasitikėjimas
  legal  =~ trstlgl + trstplc_boxcox              # pasitikėjimas teisine sistema (teismai, policija)

  # struktūrinė dalis
  stfdem ~ a*legal + social
  social ~~ legal
'

fit_m0 <- sem(model_m0, data = lt, estimator = "MLR", missing = "fiml")
fit_m1 <- sem(model_m1, data = lt, estimator = "MLR", missing = "fiml")

# Galutinis modelis grafikui
fit <- fit_m1

fit_measure_names <- c(
  "npar",
  "chisq.scaled",
  "df",
  "pvalue.scaled",
  "rmsea",
  "rmsea.ci.lower",
  "rmsea.ci.upper",
  "rmsea.robust",
  "cfi.robust",
  "srmr",
  "aic",
  "bic"
)

print_model_report <- function(model_fit, label) {
  cat(sprintf("\n================ %s ================\n", label))
  print(summary(model_fit, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE))

  # RMSEA robust, nes neturim normalumo
  fm <- fitMeasures(model_fit, fit_measure_names)
  print(fm)

  cat(sprintf("\n--- %s kriterijai ---\n", label))
  cat(sprintf("Chi^2 = %.2f, df = %d, p = %.3f  (reikia p >= 0.01, geriau >= 0.05)\n",
              fm["chisq.scaled"], as.integer(fm["df"]), fm["pvalue.scaled"]))
  cat(sprintf("Chi^2/df = %.2f  (reikia < 3, jei p < 0.01)\n",
              fm["chisq.scaled"] / fm["df"]))
  cat(sprintf("RMSEA = %.3f, RMSEA (robust) = %.3f  (reikia < 0.10)\n",
              fm["rmsea"], fm["rmsea.robust"]))
  cat(sprintf("RMSEA PI = [%.3f, %.3f]  (reikia < 0.10)\n",
              fm["rmsea.ci.lower"], fm["rmsea.ci.upper"]))

  cat(sprintf("\n--- %s standartizuoti parametrai ---\n", label))
  ss <- standardizedSolution(model_fit)
  print(ss[ss$op %in% c("=~", "~", "~~") & ss$lhs != ss$rhs |
             ss$op == "~~" & ss$lhs == ss$rhs,
           c("lhs", "op", "rhs", "est.std", "se", "pvalue")], digits = 3)
}

print_model_report(fit_m0, "M0")
print_model_report(fit_m1, "M1")

cat("\n================ M0 vs M1 (LRT) ================\n")
print(lavTestLRT(fit_m0, fit_m1))


library(semPlot)
library(semptools)

ess_labels <- c(
  "Dauguma žmonių\ngalima pasitikėti",
  "Dauguma žmonių\nstengtųsi elgtis\nsąžiningai",
  "Dauguma žmonių\ndažniausiai stengiasi\npadėti kitiems",
  "Pasitikėjimas teisine\nsistema",
  "Pasitikėjimas policija\n(Box-Cox)",
  "Patenkinimas demokratijos\nveikimu šalyje",
  "Socialinis\npasitikėjimas",
  "Pasitikėjimas teisine\nsistema (bendras)"
)

semPaths(
  fit,
  what = "std",
  whatLabels = "std",
  layout = "tree",
  structural = FALSE,
  residuals = FALSE,
  intercepts = FALSE,
  fade = FALSE,
  nCharNodes = 0,
  nodeLabels = ess_labels,
  sizeMan = 16,
  sizeMan2 = 8,
  sizeLat = 15,
  edge.label.cex = 2.0,    # Dar didesni skaičiai ant rodyklių
  esize = 5,             # Plonesnės rodyklės (sumažintas bazinis rodyklių storis)
  label.cex = 1.05
)





