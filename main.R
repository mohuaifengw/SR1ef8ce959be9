rm(list = ls())

library(data.table)

dt_1 <- fread("lactams.csv")
dt_2 <- fread("outcome.csv")
dt_3 <- fread("total.csv")


vars <- c("subject_id", "starttime", "stoptime","suspected_infection_time","antibiotic")
dt_origin <- dt_3[dt_1, on = "subject_id", nomatch = F][, ..vars] 

# Keep the earliest exposure relative to suspected infection time
setkey(dt_origin, "subject_id")
dt_origin[, c("suspected_infection_time", "starttime", "stoptime") := 
            lapply(.SD, function(x) as.POSIXct(x, format="%d/%m/%Y %H:%M:%S", tz="UTC")), 
          .SDcols = c("suspected_infection_time", "starttime", "stoptime")]
dt_origin[, exposure_time := round(as.numeric((starttime - suspected_infection_time)/3600), 2)]#暴露时间的定义
setorder(dt_origin, exposure_time)
dt_origin <- dt_origin[, .SD[1], by = "subject_id"]# For each subject, keep the record with the smallest exposure_time

# Exclude administrations prior to time zero
dt_origin <- dt_origin[exposure_time >= 0,] 


# Outcomes: in-hospital death and LOS-based time windows----------------------------------------------------------------------
vars <- c("subject_id", "hospital_expire_flag", "los_hospital", "death_within7", "death_within14", "death_within28", "death_within60")
dt_outcome <- dt_2[subject_id %in% dt_origin$subject_id, ..vars]
dt_outcome[, c("time_within7", "time_within14", "time_within28", "time_within60") :=
             .(ifelse(los_hospital <= 7, los_hospital, 7),
               ifelse(los_hospital <= 14, los_hospital, 14),
               ifelse(los_hospital <= 28, los_hospital, 28),
               ifelse(los_hospital <= 60, los_hospital, 60))] # Restrict follow-up time for time-window outcomes (days)

# Covariates
vars <- c("subject_id",
          "age", "gender", "weight_admit", 
          "thrombosis", "myocardial_infarct", "congestive_heart_failure", "mild_liver_disease", "severe_liver_disease", "renal_disease", 
          "cerebrovascular_disease", "malignant_cancer", "hypertension", "copd", "cad", "atrial_fibrillation", "renal_failure", "stroke", "aki_stage",
          "cci", "sofa_score", "sapsii", "rrt", "mechanical_ventilation", "septic_shock")
dt_cov1 <- dt_2[subject_id %in% dt_origin$subject_id, ..vars]
dt_cov1 <- dt_cov1[, c("cvd", "liver_disease", "renal_disease") 
                   := .(ifelse(myocardial_infarct == 1 | congestive_heart_failure == 1 | cerebrovascular_disease ==1 |
                                 cad == 1 | atrial_fibrillation == 1 | stroke == 1 | hypertension == 1, 1, 0),
                        ifelse(mild_liver_disease == 1 | severe_liver_disease == 1, 1, 0),
                        ifelse(renal_disease == 1 | renal_failure == 1, 1, 0))] 
dt_cov <- dt_cov1

# Convert selected binary variables to factors
fac <- c("cvd", "liver_disease", "renal_disease", "thrombosis", "malignant_cancer", "copd", "mechanical_ventilation", "septic_shock")
dt_cov[, paste0(fac) := lapply(.SD, function(x) factor(x, levels = c(0, 1), labels = c("No", "Yes"))), .SDcols = fac]


vars <- c("subject_id",
          "age", "gender", "weight_admit", 
          "cvd", "liver_disease", "renal_disease", "thrombosis", "malignant_cancer", "copd", 
          "cci", "sofa_score", "sapsii", "rrt", "mechanical_ventilation", "septic_shock")
vars <- dt_cov[, ..vars]



library(tidyr)
dt_fin <- dt_outcome[dt_origin, on = "subject_id"][dt_cov, on = "subject_id"] %>% 
  drop_na() 


# part 2 ------------------------------------------------------------------



library(data.table)
library(dplyr)
library(survival)

setDT(dt_fin)

# ---------------------------------------------------------------------
# (A) Time scale alignment: use HOURS for both exposure timing and outcome time
# ---------------------------------------------------------------------
# los_hospital is usually in days -> convert to hours for censoring within 48h
dt_fin[, los_hours := as.numeric(los_hospital) * 24]

# Observed initiation hour of the (earliest) antibiotic after time zero
# exposure_time already in hours; allow 0 -> hour 1
dt_fin[, obs_hour := pmax(1L, ceiling(exposure_time))]
# If antibiotic not initiated within 48h, set obs_hour to 49 (i.e., after grace)
dt_fin[is.na(obs_hour) | obs_hour > 48, obs_hour := 49L]

# ---------------------------------------------------------------------
# (B) CLONE: each subject is cloned into 48 strategies: "initiate at hour h"
# ---------------------------------------------------------------------
base_cols <- setdiff(names(dt_fin), c())  # keep all baseline + outcomes + obs_hour/los_hours
clones <- dt_fin[CJ(subject_id = unique(subject_id), assigned_hour = 1:48), on = "subject_id"]
# clones now has one row per (subject_id, assigned_hour)

# ---------------------------------------------------------------------
# (C) CENSOR rule (standard for "initiate exactly at hour h" regime):
#     - If patient initiates earlier than assigned_hour -> censor at obs_hour (too early)
#     - If initiates later than assigned_hour (or after 48) -> censor at assigned_hour (too late)
#     - If initiates exactly at assigned_hour -> no censor within 48 (dev_time = Inf)
# ---------------------------------------------------------------------
clones[, dev_time_hour := fifelse(obs_hour < assigned_hour, obs_hour,
                                  fifelse(obs_hour > assigned_hour, assigned_hour,
                                          Inf))]

# Convert dev_time to hours since time zero (1 hour increments)
clones[, dev_time := dev_time_hour * 1.0]   # in hours; keep numeric

# Define observed follow-up time in hours and event indicator (in-hospital death)
# Censor at deviation time if deviation occurs before outcome
clones[, fup_time := pmin(los_hours, dev_time, na.rm = TRUE)]
clones[, event := as.integer(hospital_expire_flag == 1 & los_hours <= dev_time)]


# ---------------------------------------------------------------------
# (D) BUILD person-hour dataset (1..48) for IPCW on artificial censoring
#     We only need to model censoring within 48h (grace period).
# ---------------------------------------------------------------------
ph <- clones[, .(hour = 1:48), by = .(subject_id, assigned_hour)]

# Join baseline covariates (time-invariant) + obs_hour + dev_time + outcome times
# Keep your covariates list consistent with earlier
covariates <- c("age", "gender", "weight_admit",
                "cvd", "liver_disease", "renal_disease", "thrombosis", "malignant_cancer", "copd",
                "cci", "sofa_score", "sapsii", "rrt", "mechanical_ventilation", "septic_shock")

keep_cols <- c("subject_id", "assigned_hour", "obs_hour", "dev_time_hour", "los_hours", "hospital_expire_flag",
               covariates)

ph <- ph[clones[, ..keep_cols], on = c("subject_id", "assigned_hour")]

# At-risk indicator: still uncensored and alive (or not yet had event) up to this hour
# Artificial censoring happens exactly at dev_time_hour when dev_time_hour is finite.
ph[, at_risk := as.integer(hour <= pmin(48, los_hours, dev_time_hour, na.rm = TRUE))]

# Censor indicator at hour t: 1 if deviation occurs at this hour before outcome
ph[, censor := as.integer(is.finite(dev_time_hour) & hour == dev_time_hour & dev_time_hour < los_hours)]

# Drop rows not at risk (standard in pooled models)
ph <- ph[at_risk == 1]

# ---------------------------------------------------------------------
# (E) IPCW (stabilized):
#     - Denominator model: P(not censored at hour t | history)
#     - Numerator model:   P(not censored at hour t | limited history) for stabilization
#     Here we use pooled logistic for censoring hazard each hour.
# ---------------------------------------------------------------------

# Denominator model for censoring hazard (include baseline + time + assigned_hour)
den_fml <- as.formula(paste0(
  "censor ~ factor(hour) + factor(assigned_hour) + ",
  paste(covariates, collapse = " + ")
))

den_fit <- glm(den_fml, data = ph, family = binomial())

# Numerator model (stabilization): only time + assigned strategy
num_fml <- as.formula("censor ~ factor(hour) + factor(assigned_hour)")
num_fit <- glm(num_fml, data = ph, family = binomial())

ph[, p_den := pmin(pmax(predict(den_fit, type = "response"), 1e-6), 1 - 1e-6)]
ph[, p_num := pmin(pmax(predict(num_fit, type = "response"), 1e-6), 1 - 1e-6)]

# Convert censor hazard to survival prob per hour: P(survive censoring this hour) = 1 - p
ph[, w_step := (1 - p_num) / (1 - p_den)]

# Cumulative stabilized weight per clone up to observed fup within 48h
ph <- ph[order(subject_id, assigned_hour, hour)]
ph[, sw := cumprod(w_step), by = .(subject_id, assigned_hour)]

# Extract final weight at end of grace period or just before censor/event within 48h:
# use the last row per clone
w_last <- ph[, .SD[.N], by = .(subject_id, assigned_hour)]
w_last <- w_last[, .(subject_id, assigned_hour, sw)]

# Merge weights back to clone-level dataset
clones <- clones[w_last, on = c("subject_id", "assigned_hour")]
clones[is.na(sw), sw := 1]  # if never at risk within 48 (rare), default 1

# Optional truncation (e.g., 1st-99th percentile)
q_lo <- quantile(clones$sw, 0.01, na.rm = TRUE)
q_hi <- quantile(clones$sw, 0.99, na.rm = TRUE)
clones[, sw_trunc := pmin(pmax(sw, q_lo), q_hi)]

# ---------------------------------------------------------------------
# (F) Outcome model: weighted Cox comparing initiation hour regimes
#       - piecewise bands (e.g., 1-3,4-6,7-12,13-24,25-48) -> interpretable
# ---------------------------------------------------------------------

clones[, hour_band := cut(assigned_hour,
                          breaks = c(0, 3, 6, 12, 24, 48),
                          labels = c("1-3h", "4-6h", "7-12h", "13-24h", "25-48h"),
                          right = TRUE)]

# Weighted Cox (time in hours)
cox_band <- coxph(Surv(fup_time, event) ~ hour_band,
                  data = clones,
                  weights = sw_trunc,
                  robust = TRUE,
                  cluster = subject_id)

summary(cox_band)

