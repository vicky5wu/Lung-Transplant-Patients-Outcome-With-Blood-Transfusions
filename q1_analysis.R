# Q1: Which patient and surgical characteristics are associated with
#     (a) receiving any RBC transfusion and (b) the number of RBC units
#     received in the first 24 hours? Massive transfusion (> 10 units)
#     is described separately.

rm(list = ls())

library(pROC)         
library(glmnet)        
library(randomForest)  
library(knitr)         
library(kableExtra)    

load("tx_clean.RData")
##################################
#### 4. DESCRIPTIVE ANALYSIS #####
##################################
grp0 <- tx$any.rbc == 0   # not transfused
grp1 <- tx$any.rbc == 1   # transfused
n0 <- sum(grp0)           # 78
n1 <- sum(grp1)           # 114

# column headings with group sizes, used by Tables 1a and 1b
col.names.t1 <- c("Characteristic", paste0("Overall (n = ", nrow(tx), ")"),
                  paste0("Not transfused (n = ", n0, ")"),
                  paste0("Transfused (n = ", n1, ")"), "p-value")

# helpers to format numbers the same way in every table

# "median [Q1, Q3]" with the same number of decimals (1 by default)
med.iqr <- function(x, digits = 1){
  q <- quantile(x, probs = c(0.25, 0.5, 0.75), na.rm = TRUE)
  q <- format(round(q, digits), nsmall = digits, trim = TRUE)
  paste0(q[2], " [", q[1], ", ", q[3], "]")
}

# "n (%)", where x is TRUE/FALSE; the % always has 1 decimal
n.pct <- function(x){
  sprintf("%d (%.1f)", sum(x), 100 * mean(x))
}

# p-values below 0.001 are written as "<0.001"
p.fmt <- function(p){
  ifelse(p < 0.001, "<0.001", format(round(p, 3), nsmall = 3))
}

# 4.1 Table 1a: continuous characteristics
cont.vars <- c("age", "bmi", "las", "pre.hb", "pre.plt", "pre.inr", "pre.creat")
cont.labels <- c("Age (years)", "BMI (kg/m<sup>2</sup>)", "LAS score", "Hemoglobin (g/L)",
                 "Platelets (&times;10<sup>9</sup>/L)", "INR", "Creatinine (&micro;mol/L)")

table1a <- data.frame()
for (i in 1:length(cont.vars)){
  x <- tx[, cont.vars[i]]
  p <- wilcox.test(x[grp0], x[grp1])$p.value
  table1a <- rbind(table1a, data.frame(Characteristic = cont.labels[i],
                                       Overall = med.iqr(x),
                                       Not.transfused = med.iqr(x[grp0]),
                                       Transfused = med.iqr(x[grp1]),
                                       p.value = p.fmt(p)))
}
table1a

tab1a <- kbl(table1a, row.names = FALSE, escape = FALSE, col.names = col.names.t1, align = c("l", "c", "c", "c", "c"),
             caption = "Table 1a. Continuous characteristics by transfusion status in the first 24 hours")
tab1a <- kable_classic(tab1a, full_width = FALSE, html_font = "Arial")
tab1a <- pack_rows(tab1a, "Demographics and severity", 1, 3)
tab1a <- pack_rows(tab1a, "Preoperative bloodwork", 4, 7)
tab1a <- footnote(tab1a, general = c("Values are median [interquartile range]; p-values from the Wilcoxon rank-sum test."),
                  general_title = "Note.", footnote_as_chunk = FALSE)
tab1a
save_kable(tab1a, "table1a_continuous.html")

# 4.2 Table 1b: categorical characteristics
cat.vars <- list(tx$sex == "male",
                 tx$dx == "COPD", tx$dx == "CF", tx$dx == "ILD", tx$dx == "Other",
                 tx$bilateral == "bilateral", tx$redo, tx$evlp,
                 tx$preop.ecls, tx$intraop.ecls == "yes")
cat.labels <- c("Male sex",
                "COPD / alpha-1 antitrypsin deficiency", "Cystic fibrosis",
                "Interstitial lung disease", "Other (incl. pulmonary hypertension)",
                "Bilateral transplant", "Redo transplant", "Ex vivo lung perfusion",
                "Preoperative ECLS", "Intraoperative ECLS")

table1b <- data.frame()
for (i in 1:length(cat.vars)){
  x <- cat.vars[[i]]
  t <- table(x, tx$any.rbc)
  # expected counts under no association = row total x column total / n
  expected <- outer(rowSums(t), colSums(t)) / sum(t)
  if (any(expected < 5)){
    p <- fisher.test(t)$p.value
    test <- "Fisher"
  } else {
    p <- chisq.test(t)$p.value
    test <- "Chi-square"
  }
  table1b <- rbind(table1b, data.frame(Characteristic = cat.labels[i],
                                       Overall = n.pct(x),
                                       Not.transfused = n.pct(x[grp0]),
                                       Transfused = n.pct(x[grp1]),
                                       p.value = p.fmt(p),
                                       Test = test))
}
table1b

# diagnosis is one variable with 4 groups, so we test it once (4 x 2 table)
# and report that single p-value on the diagnosis rows
t.dx <- table(tx$dx, tx$any.rbc)
p.dx <- chisq.test(t.dx)$p.value
p.dx
table1b$p.value[2:5] <- c(p.fmt(p.dx), "", "", "")
table1b$Test[2:5] <- c("Chi-square", "", "", "")

tab1b <- kbl(table1b, row.names = FALSE, col.names = c(col.names.t1, "Test"),
             align = c("l", "c", "c", "c", "c", "c"),
             caption = "Table 1b. Categorical characteristics by transfusion status in the first 24 hours")
tab1b <- kable_classic(tab1b, full_width = FALSE, html_font = "Arial")
tab1b <- pack_rows(tab1b, "Demographics", 1, 1)
tab1b <- pack_rows(tab1b, "Underlying diagnosis", 2, 5)
tab1b <- pack_rows(tab1b, "Transplant and support", 6, 10)
tab1b <- footnote(tab1b, general = c("Values are n (%).",
                                     "Diagnosis was tested as one 4-level variable.",
                                     "Fisher's exact test was used when any expected count was below 5."),
                  general_title = "Note.", footnote_as_chunk = FALSE)
tab1b
save_kable(tab1b, "table1b_categorical.html")

# 4.3 Table 1c: transfusion outcomes
tr <- tx[grp1, ]   # transfused patients

# unit counts are whole numbers
med.iqr.range <- function(x){
  paste0(med.iqr(x, digits = 0), "; ", min(x), " to ", max(x))
}

table1c <- data.frame(
  Outcome = c("Any RBC transfusion",
              "RBC units, total",
              "RBC units, during surgery",
              "RBC units, ICU (first 24 hours)",
              "Massive transfusion (> 10 units)",
              "Any plasma",
              "Any platelets"),
  All = c(n.pct(tx$rbc.24h > 0),
          med.iqr.range(tx$rbc.24h),
          med.iqr.range(tx$intra.rbc),
          med.iqr.range(tx$rbc.24h - tx$intra.rbc),
          n.pct(tx$massive == 1),
          n.pct(tx$ffp.24h > 0),
          n.pct(tx$plt.24h > 0)),
  Transfused = c(n.pct(tr$rbc.24h > 0),
                 med.iqr.range(tr$rbc.24h),
                 med.iqr.range(tr$intra.rbc),
                 med.iqr.range(tr$rbc.24h - tr$intra.rbc),
                 n.pct(tr$massive == 1),
                 n.pct(tr$ffp.24h > 0),
                 n.pct(tr$plt.24h > 0)))
table1c

tab1c <- kbl(table1c, row.names = FALSE, col.names = c("Outcome (first 24 hours)",
                                    paste0("All patients (n = ", nrow(tx), ")"),
                                    paste0("Transfused patients (n = ", n1, ")")),
             align = c("l", "c", "c"),
             caption = "Table 1c. Blood product transfusion in the first 24 hours")
tab1c <- kable_classic(tab1c, full_width = FALSE, html_font = "Arial")
tab1c <- footnote(tab1c, general = c("Values are n (%) or median [interquartile range]; minimum to maximum.",
                                     "ICU units are total minus surgery units; a blank ICU entry is counted as 0."),
                  general_title = "Note.", footnote_as_chunk = FALSE)
tab1c
save_kable(tab1c, "table1c_outcomes.html")

# 4.4 Table 2: massive transfusion (> 10 units)
# Only 8 patients, so each one is listed instead of giving percentages
massive <- tx[tx$massive == 1, c("rbc.24h", "pre.hb", "bmi", "sex", "dx",
                                 "bilateral", "redo", "intraop.ecls", "ffp.24h", "plt.24h")]
massive <- massive[order(massive$rbc.24h, decreasing = TRUE), ]
massive$bmi <- round(massive$bmi, 1)
massive$redo <- ifelse(massive$redo, "yes", "no")
massive

tab2 <- kbl(massive, row.names = FALSE,
            col.names = c("RBC units", "Hb (g/L)", "BMI", "Sex", "Diagnosis",
                          "Transplant", "Redo", "Intraop. ECLS", "Plasma units", "Platelet units"),
            align = "c",
            caption = "Table 2. Patients with massive transfusion (more than 10 RBC units in 24 hours)")
tab2 <- kable_classic(tab2, full_width = FALSE, html_font = "Arial")
tab2 <- footnote(tab2, general = "One row per patient, ordered by RBC units. Blood products are totals for the first 24 hours.",
                 general_title = "Note.", footnote_as_chunk = TRUE)
tab2
save_kable(tab2, "table2_massive.html")

# 4.5 Distribution of RBC units, with the massive threshold
png("fig_rbc_hist.png", width = 1800, height = 1200, res = 300)
hist(tx$rbc.24h, breaks = 40, xlab = "RBC units in the first 24 hours",
     ylab = "Number of patients", main = "", col = "grey80")
abline(v = 10.5, lty = 2)
text(11, 60, "Massive (> 10 units)", pos = 4, cex = 0.8)
dev.off()


##################################################
#### 5. Q1 MODEL A: NEED (LOGISTIC REGRESSION) ####
##################################################

# Outcome: any RBC in the first 24 h (1 = yes), 180 complete cases
# Predictors chosen from the literature: preoperative Hb, BMI, sex, LAS,
# intraoperative ECLS and bilateral transplant.
# Hb is entered per 10 g/L so that its odds ratio is easier to read.

table(tx.cc$any.rbc) # 73 no, 107 yes

modA <- glm(any.rbc ~ I(pre.hb/10) + bmi + sex + las + intraop.ecls + bilateral,
            family = binomial, data = tx.cc)
summary(modA)

# odds ratios with 95% confidence intervals
orA <- round(exp(cbind(OR = coef(modA), confint(modA))), 2)
orA

# 5.1 Model checks

# clear separation: no standard error should be far larger than the others
round(summary(modA)$coefficients[, "Std. Error"], 2)

# no collinearity among the continuous predictors
round(cor(tx.cc[, c("pre.hb", "bmi", "las")]), 2)

# linearity on the log-odds scale: add a squared term for each continuous
# predictor and compare with the likelihood ratio test (LRT)
anova(modA, update(modA, . ~ . + I(pre.hb^2)), test = "Chisq")
anova(modA, update(modA, . ~ . + I(bmi^2)), test = "Chisq")
anova(modA, update(modA, . ~ . + I(las^2)), test = "Chisq")

# check if diagnosis add information beyond the six predictors
tx.cc$dx <- tx$dx[match(tx.cc$id, tx$id)]
modA.dx <- update(modA, . ~ . + dx)
anova(modA, modA.dx, test = "Chisq") # diagnosis doesn't improve the model

# 5.2 Discrimination: how well the model separates transfused from not transfused
# (apparent AUC, calculated on the same data used to fit the model, so it is optimistic)
predA <- predict(modA, type = "response")
rocA <- roc(tx.cc$any.rbc ~ predA)
auc(rocA)
ci.auc(rocA)

png("fig_roc_modA.png", width = 1500, height = 1500, res = 300)
plot(rocA, legacy.axes = TRUE, xlab = "1 - Specificity", ylab = "Sensitivity",
     main = "ROC curve for Model A", cex.main = 0.9)
text(0.4, 0.2, paste0("AUC = ", round(auc(rocA), 2)), cex = 0.9)
dev.off()

###########################################################
#### 6. Q1 MODEL B: AMOUNT (LINEAR REGRESSION, LOG UNITS) ####
###########################################################

# Outcome: log(RBC units), among the 107 transfused complete cases
# The log is used because units are right-skewed

tx.tr <- subset(tx.cc, rbc.24h > 0)
dim(tx.tr)

modB <- lm(log(rbc.24h) ~ I(pre.hb/10) + bmi + sex + las + intraop.ecls + bilateral,
           data = tx.tr)
summary(modB)

# ratios with 95% confidence intervals
ratioB <- round(exp(cbind(ratio = coef(modB), confint(modB))), 2)
ratioB

# 6.1 Model checks

# residual plots: linearity, equal variance, normality, influential points
png("fig_modB_diagnostics.png", width = 2400, height = 2400, res = 300)
par(mfrow = c(2, 2))
plot(modB)
dev.off()
par(mfrow = c(1, 1)) # Q-Q residual plot upper tail has slight curve but overall no violation

shapiro.test(resid(modB))          # normality of residuals
max(cooks.distance(modB))          # influential if close to 1

##############################################
#### 7. Q1 RESULTS TABLE (MODELS A AND B) ####
##############################################

# One table with both models side by side
fmt <- function(est, lo, hi){
  sprintf("%.2f (%.2f, %.2f)", est, lo, hi)
}

table.models <- data.frame(
  Predictor = c("Preoperative Hb (per 10 g/L)", "BMI (per kg/m<sup>2</sup>)", "Male sex",
                "LAS (per point)", "Intraoperative ECLS", "Bilateral transplant"),
  ModelA.OR = fmt(orA[-1, 1], orA[-1, 2], orA[-1, 3]),
  ModelA.p = p.fmt(summary(modA)$coefficients[-1, 4]),
  ModelB.ratio = fmt(ratioB[-1, 1], ratioB[-1, 2], ratioB[-1, 3]),
  ModelB.p = p.fmt(summary(modB)$coefficients[-1, 4]))

table.models

tab3 <- kbl(table.models, row.names = FALSE, escape = FALSE,
            col.names = c("Predictor", "OR (95% CI)", "p-value", "Ratio (95% CI)", "p-value"),
            align = c("l", "c", "c", "c", "c"),
            caption = "Table 3. Factors associated with the need for and amount of RBC transfusion in the first 24 hours")
tab3 <- kable_classic(tab3, full_width = FALSE, html_font = "Arial")
tab3 <- add_header_above(tab3, c(" " = 1,
                                 "Model A: any transfusion (n = 180)" = 2,
                                 "Model B: number of units (n = 107)" = 2))
tab3 <- footnote(tab3, general = c("Model A: logistic regression; OR = odds ratio of receiving any RBC transfusion.",
                                   "Model B: linear regression of log(units) among transfused patients.",
                                   "Ratio = multiplicative change in the number of units (0.81 = 19% fewer).",
                                   "Both models include all six predictors.",
                                   "Reference groups: female, no ECLS, single-lung transplant."),
                 general_title = "Note.", footnote_as_chunk = FALSE)
tab3
save_kable(tab3, "table3_models.html")


#####################################################
#### APPENDIX: DATA-DRIVEN CHECKS OF PREDICTORS ####
#####################################################

# We check whether data-driven methods pick predictors similar to our
# literature-based set. 

cand <- c("any.rbc", "rbc.24h", "pre.hb", "bmi", "sex", "las", "intraop.ecls",
          "bilateral", "age", "dx", "pre.plt", "pre.inr", "pre.creat", "evlp")
tx.cand <- na.omit(tx[, cand])
dim(tx.cand) # 180

tx.cand.tr <- subset(tx.cand, rbc.24h > 0, select = -any.rbc)
dim(tx.cand.tr) # 107

# 8.1 AIC backward stepwise selection, starting from all 12 candidates

full.A <- glm(any.rbc ~ . - rbc.24h, family = binomial, data = tx.cand)
step.A <- step(full.A, direction = "backward", trace = 0)
formula(step.A) # any.rbc ~ pre.hb + bmi + intraop.ecls + bilateral + age + dx + pre.plt

full.B <- lm(log(rbc.24h) ~ ., data = tx.cand.tr)
step.B <- step(full.B, direction = "backward", trace = 0)
formula(step.B) # log(rbc.24h) ~ pre.hb + intraop.ecls + pre.plt + pre.creat + evlp

# 8.2 Lasso with cross-validation

x <- model.matrix(any.rbc ~ . - rbc.24h, tx.cand)[, -1]
y <- tx.cand$any.rbc

xB <- model.matrix(log(rbc.24h) ~ ., tx.cand.tr)[, -1]
yB <- log(tx.cand.tr$rbc.24h)

# one run of each, to show the cross-validation curves
set.seed(123)
cv.lasso.A <- cv.glmnet(x, y, alpha = 1, family = "binomial", type.measure = "auc")
coef(cv.lasso.A, s = "lambda.min")

set.seed(123)
cv.lasso.B <- cv.glmnet(xB, yB, alpha = 1, nfolds = 5)
coef(cv.lasso.B, s = "lambda.min")

png("fig_lasso_cv.png", width = 2400, height = 1200, res = 300)
par(mfrow = c(1, 2), mar = c(5, 4, 6, 2))   # extra top margin for the titles
plot(cv.lasso.A)
title("Model A (need)", line = 3.5)   # numbers on top = predictors kept
plot(cv.lasso.B)
title("Model B (amount)", line = 3.5)
dev.off()
par(mfrow = c(1, 1))

keep.A <- c()
keep.B <- c()
for (s in 1:20){
  set.seed(s)
  cA <- coef(cv.glmnet(x, y, alpha = 1, family = "binomial", type.measure = "auc"), s = "lambda.min")
  keep.A <- c(keep.A, rownames(cA)[cA[, 1] != 0][-1])
  cB <- coef(cv.glmnet(xB, yB, alpha = 1, nfolds = 5), s = "lambda.min")
  keep.B <- c(keep.B, rownames(cB)[cB[, 1] != 0][-1])
}
lasso.A <- table(factor(keep.A, levels = colnames(x)))   # out of 20
lasso.B <- table(factor(keep.B, levels = colnames(xB)))
lasso.A # pre.hb, intraop.eclyes, type appeared in both 20 runs
lasso.B # pre.hb, intraop.eclsyes, las, dxCF, pre.plt, pre.creat, evlpTRUE appeared in both 20 runs