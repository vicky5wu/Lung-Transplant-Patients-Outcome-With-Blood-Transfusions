
# BTC1877H - Data Science in Health II
# Raiyan Raza
# Team project: blood transfusion and outcomes in lung transplantation

# Q2: Is the amount of RBC transfused in the first 24 hours associated with
#     (a) death within 1 year and (b) ICU length of stay?

# Run data_preprocessing.R first (it creates tx_clean.RData). Section numbers continue
# from q1_analysis.R, and the same 180 complete-case patients and helper functions are used.

rm(list = ls())

library(survival)
library(knitr)
library(kableExtra)

if (!file.exists("tx_clean.RData")) stop("Run data_preprocessing.R first to create tx_clean.RData")
load("tx_clean.RData")

# helpers to format numbers (same as q1_analysis.R)
fmt <- function(est, lo, hi){
  sprintf("%.2f (%.2f, %.2f)", est, lo, hi)
}
p.fmt <- function(p){
  ifelse(p < 0.001, "<0.001", format(round(p, 3), nsmall = 3))
}


# save.figs <- FALSE draws the plots in the RStudio Plots pane
# TRUE saves them as png files (fig_q2_*.png) in the working directory instead
save.figs <- FALSE
fig.open <- function(file, width, height){
  if (save.figs) png(file, width = width, height = height, res = 300)
}
fig.close <- function(){
  if (save.figs) dev.off()
}


####################
#### 9. Q2 DATA ####
####################

# 9.1 Complete-case data

q2.vars <- c("id", "time", "status", "rbc.24h", "icu.los", "intraop.ecls", "las", "bmi",
             "bilateral", "sex", "pre.hb", "age")
q2 <- na.omit(tx[, q2.vars])
dim(q2) # 180 patients

table(q2$status) # 159 alive, 21 died within 1 year
table(q2$rbc.24h > 0) # 73 not transfused, 107 transfused

# 9.2 RBC groups (for Kaplan-Meier curves and descriptive tables only)

q2$rbc.grp <- factor(ifelse(q2$rbc.24h == 0, "0 units",
                     ifelse(q2$rbc.24h <= 4, "1-4 units", "5+ units")),
                     levels = c("0 units", "1-4 units", "5+ units"))
table(q2$rbc.grp) # 73, 80, 27

# the 5+ group has only 2 deaths, so a 0 vs 1+ units grouping is also used
q2$rbc.any <- factor(ifelse(q2$rbc.24h == 0, "0 units", "1+ units"),
                     levels = c("0 units", "1+ units"))
table(q2$rbc.any) # 73, 107

# 9.3 Exposure in the models

# The models use RBC units as a continuous variable, log(rbc.24h + 1) (natural log). The
# + 1 is needed because 41% of patients received 0 units. Effects are per 1-unit increase
# of log(units + 1), i.e. when (units + 1) is multiplied by e (about 2.7).
summary(log(q2$rbc.24h + 1))


# 9.4 Choice of covariates, following Q1

# A confounder has to be related to the transfusion (exposure) and to the outcome (assume plausible relation)
# numeric versions of the variables for correlations (ECLS and bilateral coded 0/1)
cov.num <- data.frame(rbc = log(q2$rbc.24h + 1), hb = q2$pre.hb, bmi = q2$bmi, las = q2$las,
                      age = q2$age, male = as.numeric(q2$sex == "male"),
                      ecls = as.numeric(q2$intraop.ecls == "yes"),
                      bilateral = as.numeric(q2$bilateral == "bilateral"))

# correlation with the exposure log(units + 1): ECLS 0.46, Hb -0.59, LAS 0.30, bilateral 0.27,
# age -0.28, male sex -0.28, BMI -0.19.
round(cor(cov.num), 2)

# collinearity check: variance inflation factor 1 / (1 - R2) of each variable regressed on
# the others (values above 5 would be a concern)
vif <- function(r2) round(1 / (1 - r2), 2)
vif.hb <- c(RBC = vif(summary(lm(rbc ~ hb + ecls + bilateral, data = cov.num))$r.squared),
            Hb = vif(summary(lm(hb ~ rbc + ecls + bilateral, data = cov.num))$r.squared),
            ECLS = vif(summary(lm(ecls ~ rbc + hb + bilateral, data = cov.num))$r.squared),
            Bilateral = vif(summary(lm(bilateral ~ rbc + hb + ecls, data = cov.num))$r.squared))
vif.hb # RBC + ECLS + bilateral + Hb: RBC 2.13, Hb 1.63, ECLS 1.34, bilateral 1.09

vif.main <- c(RBC = vif(summary(lm(rbc ~ ecls + bilateral, data = cov.num))$r.squared),
              ECLS = vif(summary(lm(ecls ~ rbc + bilateral, data = cov.num))$r.squared),
              Bilateral = vif(summary(lm(bilateral ~ rbc + ecls, data = cov.num))$r.squared))
vif.main # RBC + ECLS + bilateral: RBC 1.33, ECLS 1.27, bilateral 1.08
# all values are below 5, so collinearity is not a problem in either
# model and does not decide the choice of covariates

# number of deaths per model parameter (rule of thumb: about 10) for the mortality model
deaths <- sum(q2$status) # 21
data.frame(Model = c("RBC + ECLS + bilateral", "+ Hb", "all six Q1 predictors + RBC"),
           Parameters = c(3, 4, 7), Deaths.per.parameter = round(deaths / c(3, 4, 7), 1))
# 7.0, 5.3 and 3.0 deaths per parameter

# Decision: the main models adjust for ECLS and bilateral transplant. Both are strong
# predictors of transfusion and describe how sick the patient was and how much intervention
# was needed: ECLS means the patient needed intraoperative circulatory or respiratory support,
# and a bilateral transplant is a larger operation. These are the main reasons for more
# bleeding, more blood and a harder recovery, so they are the confounders that matter most
# for both outcomes. Two covariates also keep 7 deaths per parameter in the mortality model. 
# Preoperative Hb is a laboratory value on the path to transfusion rather
# than a measure of severity or intervention, so it is added in the sensitivity analysis
# (section 13) together with LAS, BMI, sex and age.

#####################################
#### 10. Q2a: 1-YEAR MORTALITY ######
#####################################

# 10.1 Kaplan-Meier curves by RBC group

table(q2$rbc.grp, q2$status) # deaths: 8 (0 units), 11 (1-4 units), 2 (5+ units)

sf <- survfit(Surv(time, status) ~ rbc.grp, data = q2)
summary(sf, time = 365) # survival at 1 year: 89.0%, 86.3%, 92.6%

fig.open("fig_q2_km_groups.png", 1800, 1200)
plot(sf, col = c("#1f77b4", "#d95f02", "#2ca02c"), lwd = 2, xlab = "Days from transplant",
     ylab = "Survival probability", ylim = c(0.5, 1), xlim = c(0, 365))
legend("bottomleft", lty = 1, lwd = 2, col = c("#1f77b4", "#d95f02", "#2ca02c"), bty = "n",
       legend = paste0(levels(q2$rbc.grp), " (n = ", table(q2$rbc.grp),
                       ", deaths = ", tapply(q2$status, q2$rbc.grp, sum), ")"))
fig.close()

survdiff(Surv(time, status) ~ rbc.grp, data = q2)
# the three curves overlap and the log-rank test is not significant (p = 0.7); the 5+ group
# crosses the others because it has only 2 deaths, both early (days 30 and 36)

# 0 vs 1+ units: survival at 1 year is 89.0% vs 87.9%
sf2 <- survfit(Surv(time, status) ~ rbc.any, data = q2)
summary(sf2, time = 365)
survdiff(Surv(time, status) ~ rbc.any, data = q2) # p = 0.8

fig.open("fig_q2_km_any.png", 1800, 1200)
plot(sf2, col = c("#1f77b4", "#c0392b"), lwd = 2, xlab = "Days from transplant",
     ylab = "Survival probability", ylim = c(0.5, 1), xlim = c(0, 365))
legend("bottomleft", lty = 1, lwd = 2, col = c("#1f77b4", "#c0392b"), bty = "n",
       legend = paste0(levels(q2$rbc.any), " (n = ", table(q2$rbc.any),
                       ", deaths = ", tapply(q2$status, q2$rbc.any, sum), ")"))
fig.close()

# 10.2 Cox models (continuous exposure)

# unadjusted
cox1 <- coxph(Surv(time, status) ~ log(rbc.24h + 1), data = q2)
summary(cox1)

# adjusted
cox2 <- coxph(Surv(time, status) ~ log(rbc.24h + 1) + intraop.ecls + bilateral, data = q2)
summary(cox2)

# hazard ratios with 95% CI (first row = RBC, per 1-unit increase of log(units + 1))
hr1 <- round(exp(cbind(HR = coef(cox1), confint(cox1))), 2)
hr2 <- round(exp(cbind(HR = coef(cox2), confint(cox2))), 2)
hr1 # unadjusted: RBC has no association (HR 0.98, p = 0.93)
hr2 # adjusted for ECLS and bilateral transplant RBC still has no association (HR 0.92, p = 0.77)

# check against section 9.4: 21 deaths / 3 parameters = 7 deaths per parameter
sum(q2$status) / length(coef(cox2))

# 10.3 Model checks

# proportional hazards: no evidence against it (RBC p = 0.44, global p = 0.48), but the
# test has low power with 21 deaths
cox.zph(cox2)

# the smoothed effect over time fluctuates; the constant effect assumed by the model (red
# line) is mostly within the 95% band, and the test does not reject
fig.open("fig_q2_schoenfeld.png", 1800, 1300)
plot(cox.zph(cox2), var = 1, ylim = c(-3.5, 3.3), xlab = "Time (days, at death times)",
     ylab = "Beta(t) for log(RBC units + 1)")
abline(h = coef(cox2)[1], col = "red", lwd = 2)
legend("bottom", lty = 1, col = c("black", "red"), bty = "n",
       legend = c("Smoothed effect over time, with 95% band", "Constant effect assumed by the model"))
fig.close()



####################################
#### 11. Q2b: ICU LENGTH OF STAY ####
####################################

# 11.1 Distribution of ICU stay

# strongly right-skewed, so log(icu.los) is modelled
summary(q2$icu.los)
tapply(q2$icu.los, q2$rbc.grp, median) # median stay rises with RBC group: 2.9, 3.9, 8.7 days

fig.open("fig_q2_icu.png", 2200, 1100)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2, 1))
hist(log(q2$icu.los), main = "Distribution of log(ICU stay)", xlab = "log(days)",
     col = "#9ecae1", border = "white")
boxplot(log(icu.los) ~ rbc.grp, data = q2, xlab = "RBC units in first 24 h",
        ylab = "log(ICU stay in days)", main = "ICU stay by RBC group",
        col = c("#9ecae1", "#fdae6b", "#a1d99b"))
fig.close()
par(mfrow = c(1, 1))

# 11.2 Linear models for log(ICU stay)

# unadjusted
lm1 <- lm(log(icu.los) ~ log(rbc.24h + 1), data = q2)
summary(lm1)

# adjusted
lm2 <- lm(log(icu.los) ~ log(rbc.24h + 1) + intraop.ecls + bilateral, data = q2)
summary(lm2)

ratio1 <- round(exp(cbind(ratio = coef(lm1), confint(lm1))), 2)
ratio2 <- round(exp(cbind(ratio = coef(lm2), confint(lm2))), 2)
ratio1 # unadjusted: ratio 1.45, p < 0.001
ratio2 # adjusted: ratio 1.27, p = 0.009

# 11.3 Model checks

fig.open("fig_q2_icu_diagnostics.png", 2400, 2400)
par(mfrow = c(2, 2))
plot(lm2)
fig.close()
par(mfrow = c(1, 1)) 

shapiro.test(resid(lm2))  # residuals are not normal (p < 0.001), right-skewed
max(cooks.distance(lm2))  # 0.10, so no influential point (> 1)



##############################################
#### 12. MASSIVE TRANSFUSION AND DEATH ########
##############################################

# massive transfusion = more than 10 units (all 192 patients)
table(tx$massive, tx$status) # 8 patients, none died; 23 deaths among the other 184

# 95% CI for 1-year mortality in the massive transfusion group. The warning is expected
# with 8 patients; the interval is wide, so this is descriptive only
prop.test(x = sum(tx$status[tx$massive == 1]), n = sum(tx$massive == 1))$conf.int


#########################################################
#### 13. SENSITIVITY TO THE COVARIATES (ADD / REMOVE) ####
#########################################################

# Each model adds covariates to the main model (cox2 for mortality, lm2 for ICU stay) to show
# how much the RBC estimate depends on the covariates.

# unadjusted = RBC only; adjusted = with the other listed predictors in the model.
# RBC estimate (coefficient k) with 95% CI and p-value from one fitted model
rbc.row <- function(label, fit, k){
  est <- exp(c(coef(fit)[k], confint(fit)[k, ]))
  p <- summary(fit)$coefficients[k, ncol(summary(fit)$coefficients)]
  data.frame(Model = label, Estimate = fmt(est[1], est[2], est[3]), p = p.fmt(p))
}

# 13.1 Mortality (Cox): add one covariate to RBC + ECLS + bilateral
cox.add.las <- coxph(Surv(time, status) ~ log(rbc.24h + 1) + intraop.ecls + bilateral + las, data = q2)
cox.add.bmi <- coxph(Surv(time, status) ~ log(rbc.24h + 1) + intraop.ecls + bilateral + bmi, data = q2)
cox.add.hb  <- coxph(Surv(time, status) ~ log(rbc.24h + 1) + intraop.ecls + bilateral + I(pre.hb/10), data = q2)
# all six Q1 predictors (only 3 deaths per parameter, so this is only a check)
cox.all <- coxph(Surv(time, status) ~ log(rbc.24h + 1) + intraop.ecls + bilateral + las + bmi + sex + I(pre.hb/10), data = q2)

sens.cox <- rbind(
  rbc.row("RBC + ECLS + bilateral (main)", cox2, 1),
  rbc.row("RBC + ECLS + bilateral + LAS", cox.add.las, 1),
  rbc.row("RBC + ECLS + bilateral + BMI", cox.add.bmi, 1),
  rbc.row("RBC + ECLS + bilateral + Hb", cox.add.hb, 1),
  rbc.row("RBC + all six Q1 predictors", cox.all, 1),
  rbc.row("RBC only (unadjusted)", cox1, 1))
sens.cox
# the HR stays between 0.88 and 1.06 in every model: the result does not depend on the covariates

# 13.2 ICU stay (linear): add covariates to RBC + ECLS + bilateral
lm.add.las <- lm(log(icu.los) ~ log(rbc.24h + 1) + intraop.ecls + bilateral + las, data = q2)
lm.add.bmi <- lm(log(icu.los) ~ log(rbc.24h + 1) + intraop.ecls + bilateral + bmi, data = q2)
lm.add.hb  <- lm(log(icu.los) ~ log(rbc.24h + 1) + intraop.ecls + bilateral + I(pre.hb/10), data = q2)
# fuller set without Hb: LAS, BMI and sex added together
lm.full <- lm(log(icu.los) ~ log(rbc.24h + 1) + intraop.ecls + bilateral + las + bmi + sex, data = q2)
# all six Q1 predictors
lm.all  <- lm(log(icu.los) ~ log(rbc.24h + 1) + intraop.ecls + bilateral + las + bmi + sex + I(pre.hb/10), data = q2)

sens.lm <- rbind(
  rbc.row("RBC + ECLS + bilateral (main)", lm2, 2),
  rbc.row("RBC + ECLS + bilateral + LAS", lm.add.las, 2),
  rbc.row("RBC + ECLS + bilateral + BMI", lm.add.bmi, 2),
  rbc.row("RBC + ECLS + bilateral + Hb", lm.add.hb, 2),
  rbc.row("RBC + all six Q1 predictors", lm.all, 2),
  rbc.row("RBC only (unadjusted)", lm1, 2))
sens.lm
# the ratio is 1.27 to 1.34 and stays significant with LAS, BMI, sex or age added. Adding
# preoperative Hb lowers it to 1.18 (0.94, 1.48), and the interval then includes 1

# 13.2b Holm correction for multiple testing across the sensitivity models
# Each outcome's sensitivity models are treated as one family of tests of the same
# question (6 for mortality, 8 for ICU stay). Estimates and CIs are not adjusted.
rbc.p <- function(fit, k) {
  s <- summary(fit)$coefficients
  s[k, ncol(s)]
}
# same model order as the rows of sens.cox and sens.lm above
p.cox <- sapply(list(cox2, cox.add.las, cox.add.bmi, cox.add.hb, cox.all, cox1), rbc.p, k = 1)
p.lm  <- sapply(list(lm2, lm.add.las, lm.add.bmi, lm.add.age, lm.full, lm.add.hb, lm.all, lm1), rbc.p, k = 2)
sens.cox$p.holm <- p.fmt(p.adjust(p.cox, method = "holm"))
sens.lm$p.holm  <- p.fmt(p.adjust(p.lm,  method = "holm"))
sens.cox
sens.lm
# mortality: all Holm p = 1. ICU stay: main model 0.036, + LAS 0.036, + BMI 0.012,
# + age 0.032, + LAS + BMI + sex 0.019, unadjusted < 0.001; + Hb 0.15 and all six 0.13
# stay non-significant

# 13.3 Outcome-side check of preoperative Hb (added in the sensitivity analysis, not the main models)
# Once RBC and ECLS are in the model, Hb has no clear link to either outcome
summary(lm.add.hb)$coefficients["I(pre.hb/10)", ] # ratio exp(-0.048) = 0.95 per 10 g/L, p = 0.30
summary(cox.add.hb)$coefficients["I(pre.hb/10)", ] # HR 0.97, p = 0.84

# adding Hb to the ICU model (F test)
anova(lm2, lm.add.hb) # p = 0.30: Hb does not significantly improve the ICU model


#######################################
#### 14. Q2 RESULTS TABLE (MAIN) ######
#######################################

# main adjusted models for both outcomes side by side, same style as Table 3
table.q2 <- data.frame(
  Predictor = c("RBC, log(units + 1) (per 1-unit increase)", "Intraoperative ECLS", "Bilateral transplant"),
  Cox.HR = fmt(hr2[, 1], hr2[, 2], hr2[, 3]),
  Cox.p = p.fmt(summary(cox2)$coefficients[, "Pr(>|z|)"]),
  Lm.ratio = fmt(ratio2[-1, 1], ratio2[-1, 2], ratio2[-1, 3]),
  Lm.p = p.fmt(summary(lm2)$coefficients[-1, 4]))

table.q2

tab4 <- kbl(table.q2, row.names = FALSE, escape = FALSE,
            col.names = c("Predictor", "HR (95% CI)", "p-value", "Ratio (95% CI)", "p-value"),
            align = c("l", "c", "c", "c", "c"),
            caption = "Table 4. RBC transfusion in the first 24 hours, 1-year mortality and ICU length of stay")
tab4 <- kable_classic(tab4, full_width = FALSE, html_font = "Arial")
tab4 <- add_header_above(tab4, c(" " = 1,
                                 "1-year mortality (n = 180, 21 deaths)" = 2,
                                 "ICU length of stay (n = 180)" = 2))
tab4 <- footnote(tab4, general = c("Mortality: Cox model; HR = hazard ratio of death within 1 year.",
                                   "ICU stay: linear regression of log(ICU stay in days); ratio = multiplicative change in ICU stay.",
                                   "Both models are adjusted: RBC, ECLS and bilateral transplant are in the model together (the unadjusted RBC-only estimates are below).",
                                   "RBC effects are per 1-unit increase of log(units + 1), i.e. when (units + 1) is multiplied by 2.7.",
                                   paste0("Unadjusted RBC estimates: HR ", fmt(hr1[1, 1], hr1[1, 2], hr1[1, 3]),
                                          "; ratio ", fmt(ratio1[2, 1], ratio1[2, 2], ratio1[2, 3]), "."),
                                   "Reference groups: no ECLS, unilateral transplant."),
                 general_title = "Note.", footnote_as_chunk = FALSE)
tab4
save_kable(tab4, "table4_q2_models.html")

