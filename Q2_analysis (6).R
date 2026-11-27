
# BTC1877H - Data Science in Health II
# DHT 5: Raiyan Raza
# Team project: blood transfusion and outcomes in lung transplantation

# Q2: Is the amount of RBC transfused in the first 24 hours associated with
#     (a) death within 1 year and (b) ICU length of stay?

# Run data_preprocessing.R first (it creates tx_clean.RData). Section numbers continue
# from q1_analysis.R, and the same 180 complete-case patients and helper functions are used.

# Methods (all from the tutorials): Kaplan-Meier curves, log-rank test, Cox model and
# cox.zph (Tutorial 1); exp(cbind(coef, confint)) for ratios with CIs and anova for
# nested models (Tutorial 3); lm (Tutorial 7); prop.test (Tutorial 2)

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


# figures: save.figs <- FALSE draws the plots in the RStudio Plots pane;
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

# Same 180 patients as tx.cc and tx.cc2 (only LAS is missing, in 12 patients).
# Covariates: the three predictors that were significant for receiving a transfusion in
# Q1 Model A (preoperative Hb, intraoperative ECLS, bilateral transplant). They are chosen
# from the transfusion model, not from the outcomes. LAS, BMI and sex are used in the
# sensitivity analysis (section 13). To change the covariates, edit the models in
# sections 10, 11 and 13 and add the column name to q2.vars.
q2.vars <- c("id", "time", "status", "rbc.24h", "icu.los", "pre.hb", "intraop.ecls",
             "bilateral", "las", "bmi", "sex")
q2 <- na.omit(tx[, q2.vars])
dim(q2) # 180 patients
setequal(q2$id, tx.cc2$id) # TRUE: same patients as tx.cc2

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
# From 0 to 4 units the effect is raised to the power log(5) = 1.61.
summary(log(q2$rbc.24h + 1))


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

# crude: no association (HR 0.98, p = 0.93)
cox1 <- coxph(Surv(time, status) ~ log(rbc.24h + 1), data = q2)
summary(cox1)

# adjusted: HR 0.88 (0.44, 1.77), p = 0.72
cox2 <- coxph(Surv(time, status) ~ log(rbc.24h + 1) + I(pre.hb/10) + intraop.ecls + bilateral, data = q2)
summary(cox2)

# hazard ratios with 95% CI (first row = RBC, per 1-unit increase of log(units + 1))
hr1 <- round(exp(cbind(HR = coef(cox1), confint(cox1))), 2)
hr2 <- round(exp(cbind(HR = coef(cox2), confint(cox2))), 2)
hr1
hr2

# 21 deaths / 4 parameters = 5.25 deaths per parameter (rule of thumb: 10), so the model
# is limited to a few covariates
sum(q2$status) / length(coef(cox2))

# 10.3 Model checks

# proportional hazards: no evidence against it (RBC p = 0.44, global p = 0.38), but the
# test has low power with 21 deaths
cox.zph(cox2)

# the smoothed effect over time fluctuates but the constant effect assumed by the model
# (red line) stays within the 95% band throughout
fig.open("fig_q2_schoenfeld.png", 1800, 1300)
plot(cox.zph(cox2), var = 1, ylim = c(-3.5, 3.3), xlab = "Time (days, at death times)",
     ylab = "Beta(t) for log(RBC units + 1)")
abline(h = coef(cox2)[1], col = "red", lwd = 2)
legend("top", lty = 1, col = c("black", "red"), bty = "n",
       legend = c("Smoothed effect over time, with 95% band", "Constant effect assumed by the model"))
fig.close()

# linearity on the log scale: a squared term does not improve the model (p = 0.14)
anova(cox2, update(cox2, . ~ . + I(log(rbc.24h + 1)^2)), test = "Chisq")

# 10.4 Any transfusion and amount among transfused patients (as in Q1 Model A and B)

# any transfusion (1+ vs 0 units): adjusted HR 1.18 (0.39, 3.56)
cox.any <- coxph(Surv(time, status) ~ rbc.any + I(pre.hb/10) + intraop.ecls + bilateral, data = q2)
round(exp(cbind(HR = coef(cox.any), confint(cox.any))), 2)

# amount among the 107 transfused patients (13 deaths): HR 0.69 (0.30, 1.60) per 1-unit
# increase of log(units); few deaths, so this is imprecise
q2.tr <- subset(q2, rbc.24h > 0)
cox.tr <- coxph(Surv(time, status) ~ log(rbc.24h) + I(pre.hb/10) + intraop.ecls + bilateral, data = q2.tr)
round(exp(cbind(HR = coef(cox.tr), confint(cox.tr))), 2)


####################################
#### 11. Q2b: ICU LENGTH OF STAY ####
####################################

# 11.1 Distribution of ICU stay

# strongly right-skewed (median 3.7 days, maximum 381), so log(icu.los) is modelled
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

# exp(coefficient) = ratio of typical (geometric mean) ICU stay; 1.18 = 18% longer stay

# crude: ratio 1.45 (1.24, 1.70), p < 0.001
lm1 <- lm(log(icu.los) ~ log(rbc.24h + 1), data = q2)
summary(lm1)

# adjusted: ratio 1.18 (0.94, 1.48), p = 0.15. Most of the crude association is explained
# by intraoperative ECLS
lm2 <- lm(log(icu.los) ~ log(rbc.24h + 1) + I(pre.hb/10) + intraop.ecls + bilateral, data = q2)
summary(lm2)

ratio1 <- round(exp(cbind(ratio = coef(lm1), confint(lm1))), 2)
ratio2 <- round(exp(cbind(ratio = coef(lm2), confint(lm2))), 2)
ratio1
ratio2

# 11.3 Model checks

fig.open("fig_q2_icu_diagnostics.png", 2400, 2400)
par(mfrow = c(2, 2))
plot(lm2)
fig.close()
par(mfrow = c(1, 1)) # a few very long stays lie above the line in the Q-Q plot

shapiro.test(resid(lm2))  # residuals are not normal (p < 0.001), right-skewed
max(cooks.distance(lm2))  # 0.14, so no influential point (> 1)

# linearity on the log scale: a squared term does not improve the model (p = 0.13)
anova(lm2, update(lm2, . ~ . + I(log(rbc.24h + 1)^2)))

# 11.4 Sensitivity analyses

# patients alive at 1 year (159): ratio 1.13 (0.89, 1.44)
lm2.alive <- lm(log(icu.los) ~ log(rbc.24h + 1) + I(pre.hb/10) + intraop.ecls + bilateral, data = q2, subset = status == 0)
round(exp(cbind(ratio = coef(lm2.alive), confint(lm2.alive))), 2)

# longest stay (381 days) removed (179): ratio 1.17 (0.95, 1.44)
lm2.nomax <- lm(log(icu.los) ~ log(rbc.24h + 1) + I(pre.hb/10) + intraop.ecls + bilateral, data = q2, subset = icu.los < max(icu.los))
round(exp(cbind(ratio = coef(lm2.nomax), confint(lm2.nomax))), 2)

# 11.5 Any transfusion and amount among transfused patients (as in Q1 Model A and B)

# any transfusion (1+ vs 0 units): ratio 1.05 (0.75, 1.49)
lm.any <- lm(log(icu.los) ~ rbc.any + I(pre.hb/10) + intraop.ecls + bilateral, data = q2)
round(exp(cbind(ratio = coef(lm.any)[2], confint(lm.any)[2, , drop = FALSE])), 2)

# amount among the 107 transfused patients: ratio 1.25 (0.94, 1.67) per 1-unit increase of log(units)
lm.tr <- lm(log(icu.los) ~ log(rbc.24h) + I(pre.hb/10) + intraop.ecls + bilateral, data = q2.tr)
round(exp(cbind(ratio = coef(lm.tr)[2], confint(lm.tr)[2, , drop = FALSE])), 2)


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

# Each model changes one covariate of the main models (cox2, lm2) so that the change in
# the RBC estimate shows which covariates matter.

# removing one covariate
cox.no.hb   <- coxph(Surv(time, status) ~ log(rbc.24h + 1) + intraop.ecls + bilateral, data = q2)
cox.no.ecls <- coxph(Surv(time, status) ~ log(rbc.24h + 1) + I(pre.hb/10) + bilateral, data = q2)
cox.no.bil  <- coxph(Surv(time, status) ~ log(rbc.24h + 1) + I(pre.hb/10) + intraop.ecls, data = q2)
lm.no.hb    <- lm(log(icu.los) ~ log(rbc.24h + 1) + intraop.ecls + bilateral, data = q2)
lm.no.ecls  <- lm(log(icu.los) ~ log(rbc.24h + 1) + I(pre.hb/10) + bilateral, data = q2)
lm.no.bil   <- lm(log(icu.los) ~ log(rbc.24h + 1) + I(pre.hb/10) + intraop.ecls, data = q2)

# adding one covariate
cox.add.las <- coxph(Surv(time, status) ~ log(rbc.24h + 1) + I(pre.hb/10) + intraop.ecls + bilateral + las, data = q2)
cox.add.bmi <- coxph(Surv(time, status) ~ log(rbc.24h + 1) + I(pre.hb/10) + intraop.ecls + bilateral + bmi, data = q2)
cox.add.sex <- coxph(Surv(time, status) ~ log(rbc.24h + 1) + I(pre.hb/10) + intraop.ecls + bilateral + sex, data = q2)
lm.add.las  <- lm(log(icu.los) ~ log(rbc.24h + 1) + I(pre.hb/10) + intraop.ecls + bilateral + las, data = q2)
lm.add.bmi  <- lm(log(icu.los) ~ log(rbc.24h + 1) + I(pre.hb/10) + intraop.ecls + bilateral + bmi, data = q2)
lm.add.sex  <- lm(log(icu.los) ~ log(rbc.24h + 1) + I(pre.hb/10) + intraop.ecls + bilateral + sex, data = q2)

# all six Q1 predictors (only 3 deaths per parameter in the Cox model)
cox.all <- coxph(Surv(time, status) ~ log(rbc.24h + 1) + I(pre.hb/10) + intraop.ecls + bilateral + las + bmi + sex, data = q2)
lm.all  <- lm(log(icu.los) ~ log(rbc.24h + 1) + I(pre.hb/10) + intraop.ecls + bilateral + las + bmi + sex, data = q2)

# RBC estimate (first coefficient) with 95% CI and p-value from each pair of models
rbc.row <- function(label, cox.fit, lm.fit){
  hr <- exp(c(coef(cox.fit)[1], confint(cox.fit)[1, ]))
  rt <- exp(c(coef(lm.fit)[2], confint(lm.fit)[2, ]))
  data.frame(Covariates = label,
             Cox.HR = fmt(hr[1], hr[2], hr[3]), Cox.p = p.fmt(summary(cox.fit)$coefficients[1, "Pr(>|z|)"]),
             Lm.ratio = fmt(rt[1], rt[2], rt[3]), Lm.p = p.fmt(summary(lm.fit)$coefficients[2, 4]))
}

sens <- rbind(
  rbc.row("Main: Hb + ECLS + bilateral", cox2, lm2),
  rbc.row("Remove Hb", cox.no.hb, lm.no.hb),
  rbc.row("Remove ECLS", cox.no.ecls, lm.no.ecls),
  rbc.row("Remove bilateral", cox.no.bil, lm.no.bil),
  rbc.row("Add LAS", cox.add.las, lm.add.las),
  rbc.row("Add BMI", cox.add.bmi, lm.add.bmi),
  rbc.row("Add sex", cox.add.sex, lm.add.sex),
  rbc.row("All six Q1 predictors", cox.all, lm.all),
  rbc.row("None (crude)", cox1, lm1))
sens
# Mortality: the HR stays between 0.83 and 1.04 in every model.
# ICU stay: removing ECLS (1.38) or Hb (1.27) makes the RBC ratio significant; adding LAS,
# BMI or sex changes it little (1.18 to 1.23). ECLS and Hb matter most.

# Hb is strongly (negatively) correlated with RBC units, which is why adjusting for it
# reduces the RBC estimate
cor(log(q2$rbc.24h + 1), q2$pre.hb) # -0.59

# BMI is the only other predictor that improves the models (LAS and sex do not)
anova(cox2, cox.add.bmi, test = "Chisq") # p = 0.018
anova(lm2, lm.add.bmi)                   # p = 0.011


#######################################
#### 14. Q2 RESULTS TABLE (MAIN) ######
#######################################

# main adjusted models for both outcomes side by side, same style as Table 3
table.q2 <- data.frame(
  Predictor = c("RBC, log(units + 1) (per 1-unit increase)", "Preoperative Hb (per 10 g/L)",
                "Intraoperative ECLS", "Bilateral transplant"),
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
                                   "ICU stay: linear regression of log(ICU stay in days); ratio = multiplicative change in ICU stay (1.18 = 18% longer).",
                                   "Both models are adjusted for preoperative Hb, intraoperative ECLS and bilateral transplant (the predictors significant for transfusion in Q1).",
                                   "RBC effects are per 1-unit increase of log(units + 1), i.e. when (units + 1) is multiplied by 2.7.",
                                   paste0("Crude RBC estimates: HR ", fmt(hr1[1, 1], hr1[1, 2], hr1[1, 3]),
                                          "; ratio ", fmt(ratio1[2, 1], ratio1[2, 2], ratio1[2, 3]), "."),
                                   "Reference groups: no ECLS, unilateral transplant."),
                 general_title = "Note.", footnote_as_chunk = FALSE)
tab4
save_kable(tab4, "table4_q2_models.html")
