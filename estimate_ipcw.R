# Intra-articular corticosteroid injections for symptomatic osteoarthritis:
# The effects of injection dose, frequency, and timing on safety
#
# Estimate inverse probability of censoring weights
#
# Date created: 20261203
# Last modified: 20261203
# John M Sahrmann


# * Setup

library(dplyr)
library(ggplot2)
library(patchwork)
library(splines)

source("./simulate_data.R")


# * Input data

fixed_var_generators <- list(
  age = \(n) gen_ages(n = n, mean = 37, sd = 13, min = 67),
  sex = \(n) sample(c("F", "M"), size = n, replace = TRUE, prob = c(0.6, 0.4)),
  urban = \(n) rbinom(n = n, size = 1, prob = 0.8),
  region = \(n) sample(c("S", "W", "NE", "MW"), size = n, replace = TRUE, prob = c(0.38, 0.24, 0.21, 0.17))
)
varying_var_generators <- list(
  kim = \(n, end_fu) gen_frailty_series(n = n, end_fu = end_fu),
  htn = \(n, end_fu) gen_step_series(n = n, end_fu = end_fu, S1 = 0.4, t1 = 1, S2 = 0.2, t2 = 60),
  obese = \(n, end_fu) gen_step_series(n = n, end_fu = end_fu, S1 = 0.5, t1 = 1, S2 = 0.4, t2 = 60),
  copd = \(n, end_fu) gen_step_series(n = n, end_fu = end_fu, S1 = 0.8, t1 = 1, S2 = 0.75, t2 = 60),
  ulcer = \(n, end_fu) gen_step_series(n = n, end_fu = end_fu, S1 = 0.95, t1 = 1, S2 = 0.93, t2 = 60),
  unctrl_dm = \(n, end_fu) gen_time_varying_series(n = n, end_fu = end_fu, mean = 0.4)
)
event_generators <- list(
  death = \(n, end_fu) gen_exp_series(n = n, end_fu = end_fu, S1 = 0.7, t1 = 60),
  disenrol = \(n, end_fu) gen_unif_series(n = n, end_fu = end_fu, S1 = 0.6, t1 = 60),
  hlth_stus = \(n, end_fu) gen_exp_series(n = n, end_fu = end_fu, S1 = 0.80, t1 = 60),
  nonadher_prota = \(n, end_fu) gen_weib2_series(n = n, end_fu = end_fu, S1 = 0.25, t1 = 12, S2 = 0.05, t2 = 60),
  nonadher_protb = \(n, end_fu) gen_weib2_series(n = n, end_fu = end_fu, S1 = 0.75, t1 = 12, S2 = 0.50, t2 = 60),
  nonadher_protc = \(n, end_fu) gen_weib2_series(n = n, end_fu = end_fu, S1 = 0.95, t1 = 12, S2 = 0.90, t2 = 60),
  ami = \(n, end_fu) gen_weib2_series(n = n, end_fu = end_fu, S1 = 0.90, t1 = 12, S2 = 0.83, t2 = 60)
)

set.seed(62494600)

sim_data <- simulate_data(
  n = 10000,
  time_fixed_generator_list = fixed_var_generators,
  time_varying_generator_list = varying_var_generators,
  time_to_event_generator_list = event_generators,
  end_fu = 60
)
sim_data

# * IPC modeling


# ** Disenrollment

# *** Preliminaries

# Subset the complete input data set to time points where patients are
# at risk, i.e., exclude time points after a patient has already
# disenrolled.
disenrol_data <- sim_data |>
  filter_out(is.na(disenrol))

# Record marginal probabilities of disenrollment at each time point.
disenrol_marg_prob_data <- disenrol_data |>
  group_by(time) |>
  summarise(
    at_risk = n(),
    disenrol = sum(disenrol),
    marg_prob_disenrol = disenrol / at_risk
  ) |>
  ungroup()

disenrol_marg_prob_data |>
  ggplot(aes(time, marg_prob_disenrol)) +
  geom_point() +
  geom_smooth() +
  scale_y_continuous(limits = c(0, NA)) +
  xlab("Time") +
  ylab("Proportion disenrolled")


# *** Spline preparation

# Per `?splines::bs()`, "one can specify `df` rather than `knots`;
# `bs()` then chooses `df` - `degree` (minus one if there is an
# intercept) knots at suitable quantiles of `x`".  Thus, `df` = 7 and
# `degree` = 3 produces four internal knots.
disenrol_time_spline_matrix <- bs(disenrol_data$time, df = 7, degree = 3, intercept = FALSE)
attr(disenrol_time_spline_matrix, "knots")
#> [1] 10 21 33 46

# *** Modeling

disenrol_form <- disenrol ~
  bs(age, df = 7) + sex + urban + region +
  bs(time, df = 7) + bs(kim, df = 7) + htn + obese + copd + ulcer + unctrl_dm
disenrol_mod <- glm(disenrol_form, data = disenrol_data, family = binomial)

disenrol_data <- disenrol_data |>
  mutate(
    cond_prob_disenrol = predict(disenrol_mod, type = "response")
  )

set.seed(86051297)

disenrol_data |>
  filter(id %in% sample(unique(disenrol_data$id), size = 1000)) |>
  ggplot(aes(time, cond_prob_disenrol)) +
  geom_point(alpha = 0.1) +
  scale_y_continuous(limits = c(0, NA)) +
  xlab("Time") +
  ylab("Estimated probability of disenrollment")

# *** Visualization

set.seed(93742445)

ggplot() +
  geom_point(
    aes(time, cond_prob_disenrol),
    disenrol_data |> filter(id %in% sample(unique(disenrol_data$id), size = 1000)),
    alpha = 0.1
  ) +
  geom_point(
    aes(time, marg_prob_disenrol),
    disenrol_marg_prob_data,
    colour = "red", size = 2
  ) +
  xlab("Time") +
  ylab("Probability of disenrollment") +
  scale_y_continuous(limits = c(0, NA))

# *** Weighting

disenrol_data <- disenrol_data |>
  mutate(
    wt_disenrol = cumprod(1 / (1 - cond_prob_disenrol)),
    .by = id
  )

summary(disenrol_data$wt_disenrol)


# ** Health status change

# *** Preliminaries

hlthstus_data <- sim_data |>
  filter_out(is.na(hlth_stus))

hlthstus_marg_prob_data <- hlthstus_data |>
  group_by(time) |>
  summarise(
    at_risk = n(),
    hlthstus = sum(hlth_stus),
    marg_prob_hlthstus = hlthstus / at_risk
  ) |>
  ungroup()

hlthstus_marg_prob_data |>
  ggplot(aes(time, marg_prob_hlthstus)) +
  geom_point() +
  geom_smooth() +
  scale_y_continuous(limits = c(0, NA)) +
  xlab("Time") +
  ylab("Proportion experiencing health status change")


# *** Modeling

hlthstus_form <- hlth_stus ~
  bs(age, df = 7) + sex + urban + region +
  bs(time, df = 7) + bs(kim, df = 7) + htn + obese + copd + ulcer + unctrl_dm
hlthstus_mod <- glm(hlthstus_form, data = hlthstus_data, family = binomial)

hlthstus_data <- hlthstus_data |>
  mutate(
    cond_prob_hlthstus = predict(hlthstus_mod, type = "response")
  )

set.seed(44759636)

hlthstus_data |>
  filter(id %in% sample(unique(hlthstus_data$id), size = 1000)) |>
  ggplot(aes(time, cond_prob_hlthstus)) +
  geom_point(alpha = 0.1) +
  scale_y_continuous(limits = c(0, NA)) +
  xlab("Time") +
  ylab("Estimated probability of health status change")

# *** Visualization

set.seed(39479572)

ggplot() +
  geom_point(
    aes(time, marg_prob_hlthstus),
    hlthstus_marg_prob_data,
    colour = "blue", size = 2
  ) +
  geom_point(
    aes(time, cond_prob_hlthstus),
    hlthstus_data |> filter(id %in% sample(unique(hlthstus_data$id), size = 1000)),
    alpha = 0.1
  ) +
  xlab("Time") +
  ylab("Probability of health status change") +
  scale_y_continuous(limits = c(0, NA))

# *** Weighting

hlthstus_data <- hlthstus_data |>
  mutate(
    wt_hlthstus = cumprod(1 / (1 - cond_prob_hlthstus)),
    .by = id
  )

summary(hlthstus_data$wt_hlthstus)


# ** Protocol A (high nonadherence)

# *** Preliminaries

prota_data <- sim_data |>
  filter_out(is.na(nonadher_prota))

prota_marg_prob_data <- prota_data |>
  group_by(time) |>
  summarise(
    at_risk = n(),
    prota = sum(nonadher_prota),
    marg_prob_prota = prota / at_risk
  ) |>
  ungroup()

prota_marg_prob_data |>
  ggplot(aes(time, marg_prob_prota)) +
  geom_point() +
  geom_smooth() +
  scale_y_continuous(limits = c(0, NA)) +
  xlab("Time") +
  ylab("Proportion becoming nonadherent to protocol A")


# *** Modeling

prota_form <- nonadher_prota ~
  bs(age, df = 7) + sex + urban + region +
  bs(time, df = 7) + bs(kim, df = 7) + htn + obese + copd + ulcer + unctrl_dm
prota_mod <- glm(prota_form, data = prota_data, family = binomial)

prota_data <- prota_data |>
  mutate(
    cond_prob_prota = predict(prota_mod, type = "response")
  )

set.seed(97711617)

prota_data |>
  filter(id %in% sample(unique(prota_data$id), size = 1000)) |>
  ggplot(aes(time, cond_prob_prota)) +
  geom_point(alpha = 0.1) +
  scale_y_continuous(limits = c(0, NA)) +
  xlab("Time") +
  ylab("Estimated probability of becoming nonadherent to protocol A")

# *** Visualization

set.seed(12050699)

ggplot() +
  geom_point(
    aes(time, cond_prob_prota),
    prota_data |> filter(id %in% sample(unique(prota_data$id), size = 1000)),
    alpha = 0.1
  ) +
  geom_point(
    aes(time, marg_prob_prota),
    prota_marg_prob_data,
    colour = "yellow", size = 1
  ) +
  xlab("Time") +
  ylab("Probability of becoming nonadherent to protocol A") +
  scale_y_continuous(limits = c(0, NA))

# *** Weighting

prota_data <- prota_data |>
  mutate(
    wt_prota = cumprod(1 / (1 - cond_prob_prota)),
    .by = id
  )

summary(prota_data$wt_prota)


# * Combined IPC weight

combn_data <- sim_data |>
  select(id, time) |>
  left_join(
    disenrol_data |> select(id, time, wt_disenrol),
    by = join_by(id, time)
  ) |>
  left_join(
    hlthstus_data |> select(id, time, wt_hlthstus),
    by = join_by(id, time)
  ) |>
  left_join(
    prota_data |> select(id, time, wt_prota),
    by = join_by(id, time)
  ) |>
  mutate(
    wt_combn = wt_disenrol * wt_hlthstus * wt_prota
  )

summary(combn_data$wt_combn)
