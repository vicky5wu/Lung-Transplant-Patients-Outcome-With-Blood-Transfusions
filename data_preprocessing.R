
# BTC1877H - Data Science in Health II
# DHT 5: Vicky Wu, Raiyan Raza
# Team project: blood transfusion and outcomes in lung transplantation

# Q1: factors associated with the need for and amount of RBC transfusion
# Q2: association of RBC transfusion with 1-year mortality and ICU length of stay

# Before running: put transfusion_data.xlsx in your working directory
# (rename the Excel file to this name if needed).


######################
#### 0. SETUP ########
######################

rm(list = ls())

library(readxl)   # to read the Excel file


######################
#### 1. IMPORT #######
######################

raw <- read_excel("transfusion_data.xlsx")
dim(raw) # 192 patients x 117 columns

# Keep only the columns used in Q1 and Q2 (33 of the 117)

keep <- c("STUDY ID #", "OR Date", "Type", "Gender (male)", "Age", "BMI",
          "COPD", "alpha1-Antitrypsin Deficiency", "Cystic Fibrosis",
          "Interstitial Lung Disease", "Idiopathic Pulmonary Hypertension", "Pulm_Other",
          "Redo Lung Transplant", "ExVIVO Lung Perfusion", "Preoperative ECLS",
          "LAS score", "Pre_Hb", "Pre_Platelets", "Pre_INR", "Pre_Creatinine",
          "Intraoperative ECLS", "ECLS_ECMO", "ECLS_CPB",
          "Intra_Packed Cells", "RBC 0-24hrs", "Total 24hr RBC",
          "Intra_Fresh Frozen Plasma", "FFP 0-24hrs", "Intra_Platelets", "Plt 0-24hrs",
          "ALIVE_12MTHS_YN", "DEATH_DATE", "ICU_LOS")

tx <- as.data.frame(raw[, keep])
dim(tx) # 192 x 33

# Rename the variables so it's easier to code 

names(tx) <- c("id",           # STUDY ID #
               "or.date",      # OR Date (date of transplant)
               "type",         # Type (bilateral, single left, single right)
               "gender",       # Gender (male): TRUE = male
               "age",          # Age (years)
               "bmi",          # BMI (kg/m2)
               "copd",         # COPD
               "a1at",         # alpha1-Antitrypsin Deficiency
               "cf",           # Cystic Fibrosis
               "ild",          # Interstitial Lung Disease
               "iph",          # Idiopathic Pulmonary Hypertension
               "pulm.other",   # Pulm_Other (other diagnosis)
               "redo",         # Redo Lung Transplant
               "evlp",         # ExVIVO Lung Perfusion
               "preop.ecls",   # Preoperative ECLS (bridge to transplant)
               "las",          # LAS score (disease severity, 0 to 100)
               "pre.hb",       # Pre_Hb (g/L)
               "pre.plt",      # Pre_Platelets (x10^9/L)
               "pre.inr",      # Pre_INR
               "pre.creat",    # Pre_Creatinine (umol/L)
               "intraop.ecls", # Intraoperative ECLS (ECMO or CPB during surgery)
               "ecls.ecmo",    # ECLS_ECMO
               "ecls.cpb",     # ECLS_CPB (cardiopulmonary bypass)
               "intra.rbc",    # Intra_Packed Cells (RBC units during surgery)
               "icu.rbc.24",   # RBC 0-24hrs (RBC units in ICU, first 24 h)
               "rbc.24h",      # Total 24hr RBC (surgery + ICU first 24 h)
               "intra.ffp",    # Intra_Fresh Frozen Plasma (units)
               "icu.ffp.24",   # FFP 0-24hrs (ICU, first 24 h)
               "intra.plt",    # Intra_Platelets (units)
               "icu.plt.24",   # Plt 0-24hrs (ICU, first 24 h)
               "alive.12m",    # ALIVE_12MTHS_YN ("Y" or "N")
               "death.date",   # DEATH_DATE (text, e.g. "08-MAY-2019")
               "icu.los")      # ICU_LOS (days in ICU)

str(tx)


######################
#### 2. CLEANING #####
######################

# Each row should be a different patient
anyDuplicated(tx$id) # 0 means no duplicate IDs

# 2.1 Store the yes/no columns as logical variables

for (v in names(tx)){
  if (is.character(tx[, v]) & all(tx[, v] %in% c("TRUE", "FALSE"))){
    tx[, v] <- as.logical(tx[, v])
  }
}

str(tx) 
table(tx$gender) # FALSE = female (88), TRUE = male (104)

# 2.2 Range checks

# Looking for impossible values (e.g. negative ages, Hb of 0).
summary(tx[, c("age", "bmi", "las", "pre.hb", "pre.plt", "pre.inr",
               "pre.creat", "rbc.24h", "icu.los")])

# 2.3 Check how the total RBC column was built

# rbc.24h should be RBC units during surgery plus RBC units in the ICU in the
# first 24 h. The ICU column is blank for 132 patients. If blanks are counted
# as 0, the two sides match for every patient, so rbc.24h assumes that a blank
# means no ICU transfusion. 
sum(is.na(tx$icu.rbc.24)) # 132 blanks
all(tx$rbc.24h == tx$intra.rbc + ifelse(is.na(tx$icu.rbc.24), 0, tx$icu.rbc.24)) 

# 2.4 Missing values 

# Only LAS has missing values (12 patients)
colSums(is.na(tx))

# 2.5 Dates (used in Q2)

# or.date is read as date-time and death.date as text, so both are
# converted to Date. %d-%b-%Y matches the "08-MAY-2019" format.
tx$or.date <- as.Date(tx$or.date)
tx$death.date <- as.Date(tx$death.date, format = "%d-%b-%Y")
sum(!is.na(tx$death.date)) # 32 patients with a death date


###############################
#### 3. DERIVED VARIABLES #####
###############################

# 3.1 Predictors (Q1, and confounders for Q2)

# sex: female is the reference
tx$sex <- factor(ifelse(tx$gender, "male", "female"), levels = c("female", "male"))
table(tx$sex)

# transplant type: single lung (left or right) is the reference
tx$bilateral <- factor(ifelse(tx$type == "Bilateral", "bilateral", "single"),
                       levels = c("single", "bilateral"))
table(tx$type, tx$bilateral)

# intraoperative ECLS as a factor: no is the reference
tx$intraop.ecls <- factor(ifelse(tx$intraop.ecls, "yes", "no"), levels = c("no", "yes"))
table(tx$intraop.ecls) 

# diagnosis in 4 groups (for Table 1 and the appendix checks)
# COPD and alpha-1 antitrypsin deficiency are both emphysema, so they are combined;
# pulmonary hypertension (6 patients) goes into Other because it is too small alone
tx$dx <- factor(ifelse(tx$copd | tx$a1at, "COPD",
                ifelse(tx$cf, "CF",
                ifelse(tx$ild, "ILD", "Other"))),
                levels = c("COPD", "CF", "ILD", "Other"))
table(tx$dx) 

# 3.2 Transfusion outcomes (Q1) / exposure (Q2)

# any RBC in the first 24 h (Model A outcome): 1 = yes
tx$any.rbc <- factor(ifelse(tx$rbc.24h > 0, 1, 0), levels = c(0, 1))
table(tx$any.rbc) 

# massive transfusion = more than 10 RBC units
# We do not use the dataset's own "Massive Transfusion" column because it codes
# 10 or more (9 patients); one patient received exactly 10 units.
tx$massive <- factor(ifelse(tx$rbc.24h > 10, 1, 0), levels = c(0, 1))
table(tx$massive) # 184 no, 8 yes

# other blood products in the first 24 h (descriptive only), blank ICU = 0
tx$ffp.24h <- tx$intra.ffp + ifelse(is.na(tx$icu.ffp.24), 0, tx$icu.ffp.24)
tx$plt.24h <- tx$intra.plt + ifelse(is.na(tx$icu.plt.24), 0, tx$icu.plt.24)

# 3.3 Survival variables (Q2)

# days from transplant to death (NA for patients with no death date)
tx$days <- as.numeric(tx$death.date - tx$or.date)

# status = 1 if the patient died within 1 year, 0 otherwise
tx$status <- ifelse(!is.na(tx$days) & tx$days <= 365, 1, 0)

# time = days to death for those who died within 1 year;
# everyone else is censored at 365 days (followed for a full year)
tx$time <- ifelse(tx$status == 1, tx$days, 365)

# check against the dataset's own 1-year column: 23 deaths should match the N's
table(tx$status, tx$alive.12m)

# 3.4 Complete-case data for the models, both questions should only use the 180 patients 

# Q1 (Models A and B)
q1.vars <- c("id", "any.rbc", "rbc.24h", "pre.hb", "bmi", "sex", "las", "intraop.ecls", "bilateral")
tx.cc <- na.omit(tx[, q1.vars])
dim(tx.cc) # 180 patients
table(tx.cc$any.rbc) # 73 no, 107 yes

# Q2 (my claude suggested using las and intraoperative ecls as the confounders and maybe include bmi too, however feel free to use whichever variables raiyan, you can modify here)
q2.vars <- c("id", "time", "status", "rbc.24h", "las", "intraop.ecls", "bmi", "icu.los")
tx.cc2 <- na.omit(tx[, q2.vars])
dim(tx.cc2) # 180 patients
table(tx.cc2$status) # 159 alive, 21 died within 1 year

# Are the 12 patients missing LAS different on the outcome?
# 58% of them were transfused vs 59% of the others, so there is no sign that
# missing LAS is linked to transfusion (supports complete-case analysis).
tx$las.missing <- is.na(tx$las)
round(prop.table(table(tx$las.missing, tx$any.rbc), 1), 2)


###############################
#### SAVE THE CLEANED DATA ####
###############################

# The Q1 and Q2 code start with: load("tx_clean.RData")
save(tx, tx.cc, tx.cc2, file = "tx_clean.RData")
