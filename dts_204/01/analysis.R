# DTS 204 Lab Assessment: Palmer Penguins
# Samson Okunola | 2025/C/CSC/0938
# Run from the project folder: Rscript analysis.R

## ---- setup
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

set.seed(204)
dir.create("figures", showWarnings = FALSE)

num_vars <- c("bill_length_mm", "bill_depth_mm",
              "flipper_length_mm", "body_mass_g")
species_cols <- c(Adelie = "#E69F00", Chinstrap = "#8E44AD",
                  Gentoo = "#0F7B7B")

theme_set(theme_minimal(base_size = 11) +
            theme(plot.title = element_text(face = "bold"),
                  legend.position = "bottom"))

save_fig <- function(plot, file, width = 6.5, height = 4.2) {
  ggsave(file.path("figures", file), plot,
         width = width, height = height, dpi = 300, bg = "white")
}

fmt_p <- function(p, digits = 4) {
  ifelse(p < 0.001, "< 0.001", formatC(p, format = "f", digits = digits))
}

## ---- task1-load
penguins <- read_excel("data/DTS_204_Dataset.xlsx", sheet = "Sheet1") |>
  mutate(across(c(species, island, sex), as.factor))

dim(penguins)
str(penguins)

## ---- task1-head
head(penguins, 6)

## ---- task1-missing
missing_tbl <- penguins |>
  summarise(across(everything(), ~ sum(is.na(.x)))) |>
  pivot_longer(everything(), names_to = "variable",
               values_to = "missing") |>
  mutate(percent = round(100 * missing / nrow(penguins), 2))
missing_tbl

empty_rows <- penguins |> filter(if_all(all_of(num_vars), is.na))
empty_rows

penguins_num <- penguins |> filter(!if_all(all_of(num_vars), is.na))
penguins_sex <- penguins |> filter(!is.na(sex))

c(original = nrow(penguins), penguins_num = nrow(penguins_num),
  penguins_sex = nrow(penguins_sex))
table(penguins$species)
table(penguins$sex, useNA = "ifany")

## ---- task1-summary
summary_tbl <- penguins_num |>
  pivot_longer(all_of(num_vars), names_to = "variable") |>
  group_by(variable) |>
  summarise(n = n(), mean = mean(value), median = median(value),
            min = min(value), max = max(value),
            range = max - min, sd = sd(value)) |>
  mutate(variable = factor(variable, levels = num_vars)) |>
  arrange(variable) |>
  mutate(across(mean:sd, ~ round(.x, 2)))
print(summary_tbl, width = Inf)

## ---- task2-ttest
ag <- penguins_num |>
  filter(species %in% c("Adelie", "Gentoo")) |>
  mutate(species = droplevels(species))

group_stats <- ag |>
  group_by(species) |>
  summarise(n = n(), mean = mean(body_mass_g), sd = sd(body_mass_g),
            variance = var(body_mass_g))
group_stats

f_test <- var.test(body_mass_g ~ species, data = ag)
f_test

welch <- t.test(body_mass_g ~ species, data = ag, var.equal = FALSE)
welch

shapiro_tbl <- ag |>
  group_by(species) |>
  summarise(W = shapiro.test(body_mass_g)$statistic,
            p_value = shapiro.test(body_mass_g)$p.value)
shapiro_tbl

qq_plot <- ggplot(ag, aes(sample = body_mass_g, colour = species)) +
  stat_qq(alpha = 0.7) +
  stat_qq_line(colour = "grey30") +
  facet_wrap(~ species, scales = "free") +
  scale_colour_manual(values = species_cols, guide = "none") +
  labs(title = "Normal Q-Q plots of body mass by species",
       x = "Theoretical quantiles", y = "Body mass (g)")
save_fig(qq_plot, "fig_ttest_qq.png", height = 3.4)

## ---- task2-prop
n_male <- sum(penguins_sex$sex == "male")
n_known <- nrow(penguins_sex)
p_hat <- n_male / n_known
c(males = n_male, known_sex = n_known, p_hat = round(p_hat, 4))

prop_res <- prop.test(n_male, n_known, p = 0.5, correct = TRUE)
prop_res

binom_res <- binom.test(n_male, n_known, p = 0.5)
binom_res

## ---- task3-cor
cor_mat <- cor(penguins_num[, num_vars], method = "pearson")
round(cor_mat, 3)

cor_tests <- combn(num_vars, 2, simplify = FALSE) |>
  lapply(function(v) {
    ct <- cor.test(penguins_num[[v[1]]], penguins_num[[v[2]]])
    tibble(var1 = v[1], var2 = v[2], r = unname(ct$estimate),
           t = unname(ct$statistic), df = unname(ct$parameter),
           p_value = ct$p.value)
  }) |>
  bind_rows() |>
  arrange(desc(abs(r)))
print(cor_tests, width = Inf)

## ---- task3-heatmap
cor_long <- as.data.frame(as.table(cor_mat)) |>
  setNames(c("x", "y", "r")) |>
  mutate(x = factor(x, levels = num_vars),
         y = factor(y, levels = rev(num_vars))) |>
  filter(as.integer(x) <= length(num_vars) + 1 - as.integer(y))

heatmap_plot <- ggplot(cor_long, aes(x, y, fill = r)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", r),
                colour = abs(r) > 0.6), size = 4) +
  scale_fill_gradient2(low = "#B2182B", mid = "#F7F7F7",
                       high = "#2166AC", midpoint = 0,
                       limits = c(-1, 1), name = "Pearson r") +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"),
                      guide = "none") +
  coord_fixed() +
  labs(title = "Correlation heatmap of penguin measurements",
       x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        panel.grid = element_blank(), legend.position = "right")
save_fig(heatmap_plot, "fig_cor_heatmap.png", width = 6, height = 4.8)

## ---- task3-simpson
within_cor <- penguins_num |>
  group_by(species) |>
  summarise(n = n(),
            r_depth_mass = cor(bill_depth_mm, body_mass_g),
            p_value = cor.test(bill_depth_mm, body_mass_g)$p.value) |>
  bind_rows(tibble(species = "All species", n = nrow(penguins_num),
                   r_depth_mass = cor_mat["bill_depth_mm", "body_mass_g"],
                   p_value = cor_tests |>
                     filter(var1 == "bill_depth_mm",
                            var2 == "body_mass_g") |>
                     pull(p_value)))
within_cor

simpson_plot <- ggplot(penguins_num,
                       aes(bill_depth_mm, body_mass_g)) +
  geom_point(aes(colour = species), alpha = 0.6, size = 1.6) +
  geom_smooth(aes(colour = species), method = "lm", formula = y ~ x,
              se = FALSE, linewidth = 1) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              colour = "black", linetype = "dashed", linewidth = 1) +
  scale_colour_manual(values = species_cols, name = "Species") +
  labs(title = "Simpson's paradox: bill depth vs body mass",
       subtitle = "Dashed: all penguins pooled; solid: within species",
       x = "Bill depth (mm)", y = "Body mass (g)")
save_fig(simpson_plot, "fig_simpson.png")

## ---- task4-simple
m1 <- lm(body_mass_g ~ flipper_length_mm, data = penguins_num)
summary(m1)
confint(m1)

## ---- task4-multiple
m2 <- lm(body_mass_g ~ flipper_length_mm + bill_length_mm + bill_depth_mm,
         data = penguins_num)
summary(m2)
confint(m2)

## ---- task4-compare
model_stats <- function(m, name) {
  s <- summary(m)
  tibble(model = name, predictors = length(coef(m)) - 1,
         r_squared = s$r.squared, adj_r_squared = s$adj.r.squared,
         residual_se = s$sigma, AIC = AIC(m), BIC = BIC(m))
}
comparison_tbl <- bind_rows(model_stats(m1, "Simple (flipper)"),
                            model_stats(m2, "Multiple (flipper + bill)"))
print(comparison_tbl, width = Inf)

nested_anova <- anova(m1, m2)
nested_anova

preds <- c("flipper_length_mm", "bill_length_mm", "bill_depth_mm")
vif_tbl <- tibble(
  predictor = preds,
  r2_j = sapply(preds, function(p) {
    summary(lm(reformulate(setdiff(preds, p), p),
               data = penguins_num))$r.squared
  })
) |>
  mutate(VIF = 1 / (1 - r2_j))
vif_tbl

## ---- task4-diagnostics
for (m in list(list(fit = m1, file = "fig_diag_simple.png"),
               list(fit = m2, file = "fig_diag_multiple.png"))) {
  png(file.path("figures", m$file), width = 7, height = 6,
      units = "in", res = 300)
  par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
  plot(m$fit, col = adjustcolor(species_cols[penguins_num$species], 0.6),
       pch = 16)
  dev.off()
}

bp_stat <- function(m) {
  aux <- lm(residuals(m)^2 ~ fitted(m))
  lm_stat <- length(residuals(m)) * summary(aux)$r.squared
  c(statistic = lm_stat, p_value = pchisq(lm_stat, df = 1,
                                          lower.tail = FALSE))
}
hetero_tbl <- rbind(simple = bp_stat(m1), multiple = bp_stat(m2))
hetero_tbl

max_cooks <- c(simple = max(cooks.distance(m1)),
               multiple = max(cooks.distance(m2)))
max_cooks

resid_by_species <- penguins_num |>
  mutate(resid_m1 = residuals(m1), resid_m2 = residuals(m2)) |>
  group_by(species) |>
  summarise(mean_resid_simple = mean(resid_m1),
            mean_resid_multiple = mean(resid_m2))
resid_by_species

## ---- task4-extension
m3 <- lm(body_mass_g ~ flipper_length_mm + bill_length_mm + bill_depth_mm +
           species, data = penguins_num)
summary(m3)
extension_tbl <- bind_rows(comparison_tbl,
                           model_stats(m3, "Multiple + species"))
print(extension_tbl, width = Inf)

ext_anova <- anova(m2, m3)
ext_anova

## ---- task5-scatter
scatter_plot <- ggplot(penguins_num,
                       aes(flipper_length_mm, body_mass_g)) +
  geom_point(aes(colour = species), alpha = 0.65, size = 1.8) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black",
              fill = "grey70", linewidth = 1) +
  scale_colour_manual(values = species_cols, name = "Species") +
  labs(title = "Body mass increases with flipper length",
       subtitle = "One least-squares line for all penguins (95% CI shaded)",
       x = "Flipper length (mm)", y = "Body mass (g)")
save_fig(scatter_plot, "fig_scatter.png")

## ---- task5-boxplot
box_plot <- ggplot(penguins_num, aes(species, body_mass_g, fill = species)) +
  geom_boxplot(alpha = 0.55, outlier.shape = NA, width = 0.6) +
  geom_jitter(aes(colour = species), width = 0.15, alpha = 0.35,
              size = 1.2) +
  scale_fill_manual(values = species_cols, guide = "none") +
  scale_colour_manual(values = species_cols, guide = "none") +
  labs(title = "Body mass by species",
       x = "Species", y = "Body mass (g)")
save_fig(box_plot, "fig_boxplot.png")

## ---- task5-histogram
mass_mean <- mean(penguins_num$body_mass_g)
mass_sd <- sd(penguins_num$body_mass_g)
mass_skew <- mean((penguins_num$body_mass_g - mass_mean)^3) / mass_sd^3

hist_plot <- ggplot(penguins_num, aes(body_mass_g)) +
  geom_histogram(aes(y = after_stat(density)), binwidth = 200,
                 fill = "#0F7B7B", colour = "white", alpha = 0.8) +
  stat_function(fun = dnorm, args = list(mean = mass_mean, sd = mass_sd),
                colour = "#B2182B", linewidth = 1.1) +
  scale_y_continuous(labels = function(x) format(x, scientific = FALSE)) +
  labs(title = "Distribution of body mass with fitted normal curve",
       subtitle = sprintf("Normal curve: mean = %.1f g, SD = %.1f g",
                          mass_mean, mass_sd),
       x = "Body mass (g)", y = "Density")
save_fig(hist_plot, "fig_histogram.png")

c(mean = mass_mean, sd = mass_sd, skewness = mass_skew)
