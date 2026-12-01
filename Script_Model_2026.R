###############################################################################
#  Bayesian models of daily movement, directionality and feeding activity
#  Author: Camilla Brunet
#
#  Response variables (all modelled per individual per day):
#    1. Directionality index   (dir_index)   - continuous, bounded in (0, 1)
#    2. Sum of daily distances (sumdist)     - continuous, positive
#    3. Maximum daily distance (max_distance)- continuous, positive
#    4. Feeding activity       (feeding)     - binary (feeding event yes/no)
#
#  Common predictors: group * day_count (days since release) + weather
#  covariates (wind speed, precipitation, temperature, boundary layer height),
#  with a random intercept for individual.
#
#  Script structure:
#    0. Setup
#    1. Data loading and preparation
#    2. Directionality index
#    3. Sum of daily distances
#    4. Maximum daily distance
#    5. Feeding activity
#    6. Combined figures
#    7. Group comparisons (emmeans) and slope comparisons (emtrends)
###############################################################################


# ============================================================================
# 0. SETUP
# ============================================================================

library(brms)
library(tidyverse)   # includes dplyr and ggplot2
library(emmeans)
library(patchwork)   # to combine plots into one figure
library(car)

# Print numbers in full instead of exponential notation
options(scipen = 999)

# Colour-blind-friendly palette (one colour per group)
my_colors <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7")

# Legend labels, in the order of the group levels
group_labels <- c("Solitary", "Residents", "Travelers", "Social")

# Paths:
setwd("~/UNI/MAX PLANCK/materials/")
data_dir  <- "Data/"      # input data
model_dir <- "Data/models_outcomes"    # fitted models (.rds)
fig_dir   <- "Draf/Figures_models/"   # output figures

dir.create(model_dir, showWarnings = FALSE)
dir.create(fig_dir,   showWarnings = FALSE)


# ============================================================================
# 1. DATA LOADING AND PREPARATION
# ============================================================================

# Daily movement, feeding and environmental data
df <- read.csv(file.path(data_dir, "GPS_indexEnvFeed_100days_10min_20250817.csv"))

# Inspect structure
head(df)
str(df)

df <- df %>%
  rename(dir_index = exp_index) %>%               # the directionality index is stored as "exp_index" in the raw file
  mutate(date = as.Date(date),
         temperature = temperature - 273.15)      # Kelvin -> Celsius

df$group <- as.character(df$group)
unique(df$group)

# Date range of each individual
aggregate(date ~ individual, df, range)


# ---- Prepare the modelling dataset ------------------------------------------

# 1) Directionality index: values of exactly 0 or 1 are moved just inside the
#    interval, and all values are then squeezed, so that the index is strictly
#    within (0, 1) (required by e.g. the Beta family).
# 2) Weather covariates are standardised (mean 0, SD 1).
# 3) Unused summary columns are dropped.

df_clean <- df %>%
  mutate(
    dir_index = case_when(
      dir_index <= 0 ~ 0.001,
      dir_index >= 1 ~ 0.999,
      TRUE ~ dir_index
    ),
    dir_index = (dir_index * (n() - 2 * 0.001) + 0.001) / n()   # squeeze all values
  ) 
df_clean <- df_clean %>%
  mutate(
    wind_speed     = scale(wind_speed),
    precipitation  = scale(precipitation),
    temperature    = scale(temperature),
    boundary_layer = scale(boundary_layer)
  ) %>%
  select(-m_meanExp, -m_meanSum, -m_meanDist)

# Collinearity check among predictors (VIF).
# "release" and "group" were collinear, so "release" was excluded from the models.
car::vif(lm(dir_index ~ group + day_count + wind_speed + precipitation +
              temperature + boundary_layer, data = df_clean))


# ============================================================================
# 2. DIRECTIONALITY INDEX
# ============================================================================

hist(df_clean$dir_index, 50)
range(df$dir_index)

# ---- 2.1 Choice of the response distribution (intercept-only models) --------
# Candidate families are compared visually (posterior predictive checks)
# and with leave-one-out cross-validation (LOO).

fit.null.beta      <- brm(dir_index ~ 1, family = Beta(),       data = df_clean)
fit.null.logNorm   <- brm(dir_index ~ 1, family = lognormal(),  data = df_clean)
fit.null.weibull   <- brm(dir_index ~ 1, family = weibull(),    data = df_clean)
fit.null.Gamma     <- brm(dir_index ~ 1, family = Gamma(),      data = df_clean)
fit.null.skewdGaus <- brm(dir_index ~ 1, family = skew_normal(), data = df_clean)

# The hurdle model handles exact zeros, so it is fitted on the unmodified data
fit.null.hurdle    <- brm(dir_index ~ 1, family = hurdle_lognormal(), data = df)

# Posterior predictive checks
pp_beta    <- pp_check(fit.null.beta)    + ggtitle("beta")
pp_gamma   <- pp_check(fit.null.Gamma)   + ggtitle("gamma")
pp_logNorm <- pp_check(fit.null.logNorm) + ggtitle("logNorm")
pp_hurdle  <- pp_check(fit.null.hurdle)  + ggtitle("hurdle")
pp_weibull <- pp_check(fit.null.weibull) + ggtitle("weibull")
pp_skew    <- pp_check(fit.null.skewdGaus) + ggtitle("skew normal")

combined_plot_ppchecks <- (pp_beta | pp_gamma | pp_logNorm) /
  (pp_hurdle | pp_weibull | pp_skew)
combined_plot_ppchecks

# LOO cross-validation
loo(fit.null.beta)
loo(fit.null.logNorm)
loo(fit.null.weibull)
loo(fit.null.Gamma)
loo(fit.null.hurdle)
loo(fit.null.skewdGaus)

# ---- 2.2 Full model (skew-normal family) ------------------------------------

fit.dir_index <- brm(dir_index ~ group * day_count + wind_speed + precipitation +
                       temperature + boundary_layer + (1 | individual),
                     family = skew_normal(),
                     data   = df_clean)

saveRDS(fit.dir_index, file = file.path(model_dir, "fit_dir_index.rds"))
# fit.dir_index <- readRDS(file.path(model_dir, "fit_dir_index.rds"))   # to reload

summary(fit.dir_index)
loo(fit.dir_index)

# ---- 2.3 Model checks -------------------------------------------------------

pp_dir_index <- pp_check(fit.dir_index)
pp_check(fit.dir_index, type = "scatter")
pp_check(fit.dir_index, type = "error_hist")
pp_check(fit.dir_index, type = "loo_pit_qq")

# ---- 2.4 Plot: group x day_count interaction --------------------------------

# Shared plot theme, used for all four result figures
theme_pub <- theme_minimal() +
  theme(
    legend.position  = "bottom",
    legend.direction = "horizontal",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line        = element_line(color = "black"),
    plot.title       = element_text(size = 18, face = "bold", hjust = 0.5),
    axis.title.x     = element_text(size = 16, margin = margin(t = 10)),
    axis.title.y     = element_text(size = 16, margin = margin(r = 10)),
    axis.text        = element_text(size = 14),
    legend.title     = element_text(size = 16, face = "bold"),
    legend.text      = element_text(size = 14)
  )

# Extract the model-predicted values and plot them with ggplot2
# (credible-interval limits are also drawn as dashed lines)
ce <- conditional_effects(fit.dir_index, effects = "day_count:group")[[1]]

p_dir_index <- ggplot(ce, aes(x = day_count, y = estimate__,
                              color = group, fill = group)) +
  geom_ribbon(aes(ymin = lower__, ymax = upper__), alpha = 0.3, color = NA) +
  geom_line(linewidth = 1) +
  geom_line(aes(y = lower__), linetype = "dashed", linewidth = 0.5) +
  geom_line(aes(y = upper__), linetype = "dashed", linewidth = 0.5) +
  scale_color_manual(values = my_colors, labels = group_labels) +
  scale_fill_manual(values = my_colors) +
  labs(title = "Directionality index over time by group",
       x = "Days since release",
       y = "Directionality index") +
  guides(fill = "none") +
  theme_pub

ggsave(file.path(fig_dir, "Interaction_groups_dirIndex.png"),
       plot = p_dir_index, width = 20, height = 15, dpi = 300,
       units = "cm", bg = "white")


# ============================================================================
# 3. SUM OF DAILY DISTANCES
# ============================================================================

hist(df_clean$sumdist, 50)
range(df_clean$sumdist)
quantile(df_clean$sumdist, probs = seq(0, 1, 0.05))

# ---- 3.1 Choice of the response distribution (intercept-only models) --------

fit.null.gaussian <- brm(sumdist ~ 1, family = gaussian(link = "log"), data = df_clean)
fit.null.gamma    <- brm(sumdist ~ 1, family = Gamma(link = "log"),    data = df_clean)
fit.null.lognorm  <- brm(sumdist ~ 1, family = lognormal(),            data = df_clean)

pp_check(fit.null.gaussian)
pp_check(fit.null.gamma)
pp_check(fit.null.lognorm)

loo_gaussian <- loo(fit.null.gaussian)
loo_gamma    <- loo(fit.null.gamma)
loo_lognorm  <- loo(fit.null.lognorm)
loo_compare(loo_gaussian, loo_gamma, loo_lognorm)   # lognormal performs best

# ---- 3.2 Full model (lognormal family) --------------------------------------

fit.sumdist <- brm(sumdist ~ group * day_count + wind_speed + precipitation +
                     temperature + boundary_layer + (1 | individual),
                   family = lognormal(link = "identity"),
                   data   = df_clean)

saveRDS(fit.sumdist, file = file.path(model_dir, "fit_sumdist.rds"))
# fit.sumdist <- readRDS(file.path(model_dir, "fit_sumdist.rds"))   # to reload

summary(fit.sumdist)
loo(fit.sumdist)

# ---- 3.3 Model checks -------------------------------------------------------

pp_sumdist <- pp_check(fit.sumdist)
pp_check(fit.sumdist, type = "scatter")
pp_check(fit.sumdist, type = "error_hist")
pp_check(fit.sumdist, type = "loo_pit_qq")

# ---- 3.4 Plot: group x day_count interaction --------------------------------
# Distances are divided by 1000 for plotting

ce <- conditional_effects(fit.sumdist, effects = "day_count:group")[[1]]

p_sumdist <- ggplot(ce, aes(x = day_count, y = estimate__ / 1000,
                            color = group, fill = group)) +
  geom_ribbon(aes(ymin = lower__ / 1000, ymax = upper__ / 1000),
              alpha = 0.3, color = NA) +
  geom_line(linewidth = 1) +
  geom_line(aes(y = lower__ / 1000), linetype = "dashed", linewidth = 0.5) +
  geom_line(aes(y = upper__ / 1000), linetype = "dashed", linewidth = 0.5) +
  scale_color_manual(values = my_colors, labels = group_labels) +
  scale_fill_manual(values = my_colors) +
  labs(title = "Daily travelled distance over time by group",
       x = "Days since release",
       y = "Distance travelled") +
  guides(fill = "none") +
  theme_pub

ggsave(file.path(fig_dir, "Interaction_groups_sumdist.png"),
       plot = p_sumdist, width = 20, height = 15, dpi = 300,
       units = "cm", bg = "white")


# ============================================================================
# 4. MAXIMUM DAILY DISTANCE
# ============================================================================

# ---- 4.1 Choice of the response distribution (intercept-only models) --------

fit.M.null.gaussian <- brm(max_distance ~ 1, family = gaussian(link = "log"), data = df_clean)
fit.M.null.gamma    <- brm(max_distance ~ 1, family = Gamma(link = "log"),    data = df_clean)
fit.M.null.lognorm  <- brm(max_distance ~ 1, family = lognormal(),            data = df_clean)

pp_check(fit.M.null.gaussian)
pp_check(fit.M.null.gamma)
pp_check(fit.M.null.lognorm)

loo(fit.M.null.gaussian)
loo(fit.M.null.gamma)
loo(fit.M.null.lognorm)

# ---- 4.2 Full model (lognormal family) --------------------------------------

fit.max_distance <- brm(max_distance ~ group * day_count + wind_speed + precipitation +
                          temperature + boundary_layer + (1 | individual),
                        family = lognormal(),
                        data   = df_clean)

saveRDS(fit.max_distance, file = file.path(model_dir, "fit_max_distance.rds"))
# fit.max_distance <- readRDS(file.path(model_dir, "fit_max_distance.rds"))   # to reload

summary(fit.max_distance)

# ---- 4.3 Model checks -------------------------------------------------------

pp_maxdist <- pp_check(fit.max_distance)

# ---- 4.4 Plot: group x day_count interaction --------------------------------

ce <- conditional_effects(fit.max_distance, effects = "day_count:group")[[1]]

p_maxdistance <- ggplot(ce, aes(x = day_count, y = estimate__ / 1000,
                                color = group, fill = group)) +
  geom_ribbon(aes(ymin = lower__ / 1000, ymax = upper__ / 1000),
              alpha = 0.3, color = NA) +
  geom_line(linewidth = 1) +
  geom_line(aes(y = lower__ / 1000), linetype = "dashed", linewidth = 0.5) +
  geom_line(aes(y = upper__ / 1000), linetype = "dashed", linewidth = 0.5) +
  scale_color_manual(values = my_colors, labels = group_labels) +
  scale_fill_manual(values = my_colors) +
  labs(title = "Maximum daily distance over time by group",
       x = "Days since release",
       y = "Maximum distance") +
  guides(fill = "none") +
  theme_pub

ggsave(file.path(fig_dir, "Interaction_groups_maxdist.png"),
       plot = p_maxdistance, width = 20, height = 15, dpi = 300,
       units = "cm", bg = "white")


# ============================================================================
# 5. FEEDING ACTIVITY
# ============================================================================

# Feeding counts were strongly overdispersed (Pearson dispersion of ~10.9 in a
# Poisson model), so feeding was analysed as a binary variable:
# 1 = at least one feeding event on that day, 0 = none.
df_clean <- df_clean %>%
  mutate(feeding = ifelse(Nfeed > 0, 1, 0))

# Remove rows with missing values
df_clean <- na.omit(df_clean)

# ---- 5.1 Filter by battery level --------------------------------------------
# Feeding events are detected from accelerometer data, which are not recorded
# when the battery is low. Days with low battery and no detected feeding may
# therefore be false zeros, so they are excluded.

dat <- read.csv(file.path(data_dir, "Annotated_GPS10min_100days_20250521.csv"))

# Minimum battery charge (%) of each individual on each day
battery_level <- dat %>%
  mutate(date = as.Date(date)) %>%
  group_by(individual, date) %>%
  summarise(min_battery = min(bat_soc_pct))

quantile(battery_level$min_battery, probs = seq(0, 1, 0.05))

df_battery <- df_clean %>%
  left_join(battery_level, by = c("individual", "date"))

# Exclude days with battery < 50% AND no feeding recorded
df_battery_50 <- df_battery %>%
  filter(!(min_battery < 50 & feeding == 0))

table(df_battery_50$feeding)

# ---- 5.2 Full model (Bernoulli family) --------------------------------------

fit.feeding <- brm(feeding ~ group * day_count + wind_speed + precipitation +
                     temperature + boundary_layer + (1 | individual),
                   family = bernoulli(),
                   data   = df_battery_50)

saveRDS(fit.feeding, file = file.path(model_dir, "fit_feeding.rds"))
# fit.feeding <- readRDS(file.path(model_dir, "fit_feeding.rds"))   # to reload

summary(fit.feeding)

# ---- 5.3 Model checks -------------------------------------------------------

pp_feeding <- pp_check(fit.feeding)
pp_check(fit.feeding, type = "scatter")
pp_check(fit.feeding, type = "error_hist")
pp_check(fit.feeding, type = "loo_pit_qq")

# ---- 5.4 Plot: group x day_count interaction --------------------------------

ce <- conditional_effects(fit.feeding, effects = "day_count:group")[[1]]

p_feed <- ggplot(ce, aes(x = day_count, y = estimate__,
                         color = group, fill = group)) +
  geom_ribbon(aes(ymin = lower__, ymax = upper__), alpha = 0.3, color = NA) +
  geom_line(linewidth = 1) +
  geom_line(aes(y = lower__), linetype = "dashed", linewidth = 0.5) +
  geom_line(aes(y = upper__), linetype = "dashed", linewidth = 0.5) +
  scale_color_manual(values = my_colors, labels = group_labels) +
  scale_fill_manual(values = my_colors) +
  labs(title = "Feeding activity over time by group",
       x = "Days since release",
       y = "Feeding events") +
  guides(fill = "none") +
  theme_pub

ggsave(file.path(fig_dir, "Interaction_groups_feeding.png"),
       plot = p_feed, width = 20, height = 15, dpi = 300,
       units = "cm", bg = "white")


# ============================================================================
# 6. COMBINED FIGURES
# ============================================================================

# ---- 6.1 Posterior predictive checks of the four final models ---------------

pp_dir_index <- pp_check(fit.dir_index) + ggtitle("Directionality Index")
pp_sum       <- pp_check(fit.sumdist)   + ggtitle("Sum of Daily Distances")
pp_max       <- pp_check(fit.max_distance) + ggtitle("Maximum Daily Distance")
pp_feed      <- pp_check(fit.feeding)   + ggtitle("Feeding Activity")

combined_pp <- (pp_dir_index | pp_sum) / (pp_max | pp_feed)

ggsave(file.path(fig_dir, "pp_check_plots.png"),
       plot = combined_pp, width = 10, height = 8, dpi = 300, bg = "white")

# ---- 6.2 Model predictions of the four final models -------------------------
# Panel titles are removed, panels are labelled A-D and share a single legend.

p_dir_index   <- p_dir_index   + labs(title = NULL)
p_sumdist     <- p_sumdist     + labs(title = NULL)
p_maxdistance <- p_maxdistance + labs(title = NULL)
p_feed        <- p_feed        + labs(title = NULL)

combined_plot <- (p_sumdist | p_maxdistance) / (p_dir_index | p_feed) +
  plot_layout(guides = "collect") +
  plot_annotation(
    tag_levels = "A",
    theme = theme(legend.position = "bottom", legend.direction = "horizontal")
  )

ggsave(file.path(fig_dir, "conEffects_plots.png"),
       plot = combined_plot, width = 12, height = 8, dpi = 300, bg = "white")

ggsave(file.path(fig_dir, "conEffects_plots.pdf"),
       plot = combined_plot, width = 10, height = 8, bg = "white")


# ============================================================================
# 7. GROUP COMPARISONS
# ============================================================================
# For each model:
#   - emmeans: estimated marginal means for each group x day_count combination,
#              with pairwise contrasts between groups
#   - emtrends: slope of day_count within each group, with pairwise comparisons
#               of the slopes between groups

# ---- Directionality index ---------------------------------------------------
group_compare_dirIndex <- emmeans(fit.dir_index, ~ group:day_count)
pairs(group_compare_dirIndex)
summary(group_compare_dirIndex, infer = c(TRUE, TRUE))

tr_dir_index <- emtrends(fit.dir_index, ~ group, var = "day_count")
tr_dir_index; pairs(tr_dir_index)

# ---- Sum of daily distances -------------------------------------------------
group_compare_sumdist <- emmeans(fit.sumdist, ~ group:day_count)
pairs(group_compare_sumdist)
summary(group_compare_sumdist, infer = c(TRUE, TRUE))

tr_sumdist <- emtrends(fit.sumdist, ~ group, var = "day_count")
tr_sumdist; pairs(tr_sumdist)

# ---- Maximum daily distance -------------------------------------------------
group_compare_max_distance <- emmeans(fit.max_distance, ~ group:day_count)
pairs(group_compare_max_distance)
summary(group_compare_max_distance, infer = c(TRUE, TRUE))

tr_max_distance <- emtrends(fit.max_distance, ~ group, var = "day_count")
tr_max_distance; pairs(tr_max_distance)

# ---- Feeding activity -------------------------------------------------------
group_compare_feeding <- emmeans(fit.feeding, ~ group:day_count)
pairs(group_compare_feeding)
summary(group_compare_feeding, infer = c(TRUE, TRUE))

tr_feeding <- emtrends(fit.feeding, ~ group, var = "day_count")
tr_feeding; pairs(tr_feeding)