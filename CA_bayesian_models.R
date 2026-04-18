rm(list=ls())

# Load libraries
library(brms)
library(tidyverse)
setwd("/Users/valentinapacella/Documents/apraxia_eli_outofD/AAA_constructional_apraxia/bayesian_models/")
load("apraxia.Rdata")
load("model_projRonly_salvaged.Rdata")
load("hierarchical_models_final.RDataTmp")

# Load your data
df <- read.csv("datamatrix_bayes.csv")

# Make sure patient ID is treated as a factor
df$ID <- factor(1:nrow(df))  # or use df$ID <- as.factor(df$ID) if column exists

df$Age <- i.(df$Age)
df$Education <- i.(df$Education)
df$Interval <- i.(df$Interval)
df$Lesion_Size <- i.(df$Lesion_Size)
df$Lat_index <- i.(df$Lat_index)
df$AC <- i.(df$AC)
df$CC <- i.(df$CC)
df$Frontal_CC <- i.(df$Frontal_CC)
df$Anterior_Th_L <- i.(df$Anterior_Th_L)
df$Anterior_Th_R <- i.(df$Anterior_Th_R)
df$CST_L <- i.(df$CST_L)
df$CST_R <- i.(df$CST_R)
df$FST_L <- i.(df$FST_L)
df$FST_R <- i.(df$FST_R)
df$Pons_L <- i.(df$Pons_L)
df$Pons_R <- i.(df$Pons_R)
df$IFOF_L <- i.(df$IFOF_L)
df$IFOF_R <- i.(df$IFOF_R)
df$ILF_R <- i.(df$ILF_R)

####### UN TRATTO ALLA VOLTA tract <- "FST_L"  # example tract

clinical_model <- brm(
  Figure_copy ~ z_age + z_edu + z_lesion + z_time + z_latind + Barthel +
    MCQ + Picture_Naming + Neglect + EF +
    Gesture_Imitation + Gesture_Repetition + 
    Gesture_Production + Multi_Object_Use,
  data = df,
  family = gaussian(),
  save_pars = save_pars(all = TRUE),
  iter = 5000,
  warmup = 1000,
  chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 15),
  seed = 666, cores = 4
)


ILF_L_model <- brm(
  Figure_copy ~ z_age + z_edu + z_lesion + z_time + z_latind + Barthel +
    MCQ + Picture_Naming + Neglect + EF +
    Gesture_Imitation + Gesture_Repetition + 
    Gesture_Production + Multi_Object_Use +
    z_ILF_L,
  data = df,
  family = gaussian(),
  #prior = commissural_priors,
  save_pars = save_pars(all = TRUE),
  iter = 1000,
  warmup = 500,
  chains = 4,
  cores = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 15),
  seed = 666
)


bayes_factor(IFOF_R_model,clinical_model)#1.48505
bayes_factor(IFOF_L_model,clinical_model)#1.38863
bayes_factor(ILF_R_model,clinical_model)#1.68199
bayes_factor(ILF_L_model,clinical_model)#0.40155
bayes_factor(AC_model,clinical_model)#4.97881
bayes_factor(CC_model,clinical_model)#0.60080
bayes_factor(Frontal_CC_model,clinical_model)#3.20367
bayes_factor(Anterior_Th_R_model,clinical_model)#7.20806
bayes_factor(Anterior_Th_L_model,clinical_model)#16.91339
bayes_factor(CST_R_model,clinical_model)#9.51832
bayes_factor(CST_L_model,clinical_model)#0.64730
bayes_factor(FST_R_model,clinical_model)#7.63784
bayes_factor(FST_L_model,clinical_model)#24.04988
bayes_factor(Pons_R_model,clinical_model)#7.82523
bayes_factor(Pons_L_model,clinical_model)#0.52008


# Commissural Models with Hierarchical Comparison

library(brms)
library(tibble)
library(purrr)
library(posterior)
library(dplyr)
library(gtools)

# Create output folder if not present
if (!dir.exists("models")) dir.create("models")

df$Age <- i.(df$Age)
df$Education <- i.(df$Education)
df$Interval <- i.(df$Interval)
df$Lesion_Size <- i.(df$Lesion_Size)

# Define variable groups
df <- df %>%
  mutate(
    z_age          = scale(Age)[,1],
    z_edu          = scale(Education)[,1],
    z_lesion       = scale(Lesion_Size)[,1],
    z_time         = scale(Interval)[,1],
    z_latind       = scale(Lat_index)[,1],
    z_AC        = scale(AC)[,1],
    z_Frontal_CC       = scale(Frontal_CC)[,1],
  )

clinical_vars <- "z_age + z_edu + z_lesion + z_time + z_latind + Barthel +
                   MCQ + Picture_Naming + Neglect + EF +
                   Gesture_Imitation + Gesture_Repetition + 
                   Gesture_Production + Multi_Object_Use"

#############  COMMISSURAL ############

commissural_vars <- c("z_AC", "z_Frontal_CC")

# Initialize list of models
bayes.mdl.comms <- list()

# Helper to build and run model
run_model <- function(formula_str, name) {
  formula_obj <- as.formula(formula_str)
  fit <- brm(
    formula = formula_obj,
    data = df,
    family = gaussian(),
    save_pars = save_pars(all = TRUE),
    iter = 5000,
    warmup = 1000,
    control = list(adapt_delta = 0.99, max_treedepth = 15),
    seed = 666,
    file = paste0("models/", name)
  )
  bayes.mdl.comms[[name]] <<- fit
}

# Build base formula part
clinical_formula_part <- paste(clinical_vars, collapse = " + ")

# --- Clinical only model ---
run_model(
  paste("Figure_copy ~", clinical_formula_part),
  "clinical_only"
)

# --- Additive models ---
run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ AC"),
  "clinical_AC"
)

run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ Frontal_CC"),
  "clinical_Frontal_CC"
)

run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ AC + Frontal_CC"),
  "clinical_AC_Frontal_CC"
)

# --- Interaction models ---
base_plus_main <- paste("Figure_copy ~", clinical_formula_part, "+ AC + CC + Frontal_CC")
run_model(paste(base_plus_main, "+ AC:Frontal_CC"), "inter_AC_Frontal_CC")

save(bayes.mdl.comms, file = "model_assonlyCORRECT.RData")

# --- Hierarchical Comparison ---
model_names <- names(bayes.mdl.comms)
bf.res <- list()

for (i in 1:(length(model_names) - 1)) {
  m1 <- bayes.mdl.comms[[model_names[i]]]
  m2 <- bayes.mdl.comms[[model_names[i + 1]]]
  bf <- bayes_factor(m2, m1)
  bf.res[[i]] <- data.frame(
    model_1 = model_names[i],
    model_2 = model_names[i + 1],
    BF_21 = bf$bf
  )
}

bf_table <- do.call(rbind, bf.res)
write.csv2(bf_table, file = "comms_bf_hierarchical_comparison_commsEF_latCORRECT.csv", row.names = FALSE)

# Save posterior model probabilities
post_probs_comms <- post_prob(bayes.mdl.comms[[1]], bayes.mdl.comms[[2]], bayes.mdl.comms[[3]],
                              bayes.mdl.comms[[4]], bayes.mdl.comms[[5]], bayes.mdl.comms[[6]],
                              bayes.mdl.comms[[7]], bayes.mdl.comms[[8]], bayes.mdl.comms[[9]],
                              bayes.mdl.comms[[10]], bayes.mdl.comms[[11]], bayes.mdl.comms[[12]],
                              bayes.mdl.comms[[13]], bayes.mdl.comms[[14]], bayes.mdl.comms[[15]],
                              bayes.mdl.comms[[16]])

write.csv2(round(post_probs, 3), file = "comms_posterior_model_probs_ef_lat.csv")
save(post_probs_comms, file = "posteriorprob_commsonly.RData")

#!!!!!!!!DIAGNOSTICS (GOOD YAY)
library(bridgesampling)

fit16 <- bayes.mdl.comms[[16]]
fit15 <- bayes.mdl.comms[[15]]

# Re-run bridge sampling several times
bs16_list <- replicate(
  5,
  bridge_sampler(fit16, method = "warp3", silent = TRUE),
  simplify = FALSE
)
bs15_list <- replicate(
  5,
  bridge_sampler(fit15, method = "warp3", silent = TRUE),
  simplify = FALSE
)

logml16 <- sapply(bs16_list, function(x) x$logml)
logml15 <- sapply(bs15_list, function(x) x$logml)

cbind(logml16, logml15)
sd(logml16); sd(logml15)
range(logml16); range(logml15)
summary(fit16) 
np <- nuts_params(fit16)

# How many divergences?
sum(np$Parameter == "divergent__" & np$Value == 1)

# Any treedepth saturations?
max(np[np$Parameter == "treedepth__", "Value"])
table(np[np$Parameter == "treedepth__", "Value"])

######## ASSOCIATION

df <- df %>%
  mutate(
    z_age          = scale(Age)[,1],
    z_edu          = scale(Education)[,1],
    z_lesion       = scale(Lesion_Size)[,1],
    z_time         = scale(Interval)[,1],
    z_latind       = scale(Lat_index)[,1]
  )

clinical_vars <- "z_age + z_edu + z_lesion + z_time + z_latind + Barthel +
                   MCQ + Picture_Naming + Neglect + EF +
                   Gesture_Imitation + Gesture_Repetition + 
                   Gesture_Production + Multi_Object_Use"

association_vars <- c("IFOF_R", "IFOF_L", "ILF_R")

# Initialize list of models
bayes.mdl.ass <- list()

# Helper to build and run model
run_model <- function(formula_str, name) {
  formula_obj <- as.formula(formula_str)
  fit <- brm(
    formula = formula_obj,
    data = df,
    family = gaussian(),
    save_pars = save_pars(all = TRUE),
    iter = 5000,
    warmup = 1000,
    control = list(adapt_delta = 0.99, max_treedepth = 15),
    seed = 666,
    file = paste0("models/", name)
  )
  bayes.mdl.ass[[name]] <<- fit
}

# Build base formula part
clinical_formula_part <- paste(clinical_vars, collapse = " + ")

# --- Additive models ---
run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ IFOF_R"),
  "clinical_IFOF_R"
)
run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ IFOF_L"),
  "clinical_IFOF_L"
)
run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ ILF_R"),
  "clinical_ILF_R"
)
run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ IFOF_R + IFOF_L"),
  "clinical_IFOF_R_IFOF_L"
)
run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ IFOF_R + ILF_R"),
  "clinical_IFOF_R_ILF"
)
run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ IFOF_L + ILF_R"),
  "clinical_IFOF_L_ILF"
)
run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ IFOF_R + IFOF_L + ILF_R"),
  "clinical_IFOF_R_IFOF_L_ILF"
)

# --- Interaction models ---
base_plus_main <- paste("Figure_copy ~", clinical_formula_part, "+ IFOF_R + IFOF_L + ILF_R")
run_model(paste(base_plus_main, "+ IFOF_R:IFOF_L"), "inter_IFOF_R_IFOF_L")
run_model(paste(base_plus_main, "+ IFOF_R:ILF_R"), "inter_IFOF_R_ILF_R")
run_model(paste(base_plus_main, "+ IFOF_L:ILF_R"), "inter_IFOF_L_ILF_R")
run_model(paste(base_plus_main, "+ IFOF_R:IFOF_L + IFOF_R:ILF_R"), "inter_IFOF_R_IFOF_L_IFOF_R_ILF_R")
run_model(paste(base_plus_main, "+ IFOF_R:IFOF_L + IFOF_L:ILF_R"), "inter_IFOF_R_IFOF_L_IFOF_L_ILF_R")
run_model(paste(base_plus_main, "+ IFOF_R:ILF_R + IFOF_L:ILF_R"), "inter_IFOF_R_ILF_R_IFOF_L_ILF_R")
run_model(paste(base_plus_main, "+ IFOF_R:IFOF_L + IFOF_R:ILF_R + IFOF_L:ILF_R"), "inter_all_2way")
run_model(paste(base_plus_main, "+ IFOF_R:IFOF_L + IFOF_R:ILF_R + IFOF_L:ILF_R + IFOF_R:IFOF_L:ILF_R"), "inter_3way")

save(bayes.mdl.ass, file = "model_assonly.RData")
# --- Hierarchical Comparison ---
model_names <- names(bayes.mdl.ass)
bf.res <- list()

for (i in 1:(length(model_names) - 1)) {
  m1 <- bayes.mdl.ass[[model_names[i]]]
  m2 <- bayes.mdl.ass[[model_names[i + 1]]]
  bf <- bayes_factor(m2, m1)
  bf.res[[i]] <- data.frame(
    model_1 = model_names[i],
    model_2 = model_names[i + 1],
    BF_21 = bf$bf
  )
}

bf_table <- do.call(rbind, bf.res)
write.csv2(bf_table, file = "ass_bf_hierarchical_comparison_assEF_lat.csv", row.names = FALSE)

# Save posterior model probabilities
post_probs_ass <- post_prob(bayes.mdl.ass[[1]], bayes.mdl.ass[[2]], bayes.mdl.ass[[3]],
                            bayes.mdl.ass[[4]], bayes.mdl.ass[[5]], bayes.mdl.ass[[6]],
                            bayes.mdl.ass[[7]], bayes.mdl.ass[[8]], bayes.mdl.ass[[9]],
                            bayes.mdl.ass[[10]], bayes.mdl.ass[[11]], bayes.mdl.ass[[12]],
                            bayes.mdl.ass[[13]], bayes.mdl.ass[[14]], bayes.mdl.ass[[15]])

write.csv2(round(post_probs_ass, 3), file = "ass_posterior_model_probs_ef_lat.csv")
save(post_probs_ass, file = "posteriorprob_assonly.RData")

#!!!!!!!!DIAGNOSTICS (ALSO GOOD YAY)
library(bridgesampling)

fit15 <- bayes.mdl.ass[[15]]
fit14 <- bayes.mdl.ass[[14]]

# Re-run bridge sampling several times
bs15_list <- replicate(
  5,
  bridge_sampler(fit15, method = "warp3", silent = TRUE),
  simplify = FALSE
)
bs14_list <- replicate(
  5,
  bridge_sampler(fit14, method = "warp3", silent = TRUE),
  simplify = FALSE
)

logml15 <- sapply(bs15_list, function(x) x$logml)
logml14 <- sapply(bs14_list, function(x) x$logml)

cbind(logml15, logml14)
sd(logml15); sd(logml14)
range(logml15); range(logml14)
summary(fit15) 
np <- nuts_params(fit15)

# How many divergences?
sum(np$Parameter == "divergent__" & np$Value == 1)

# Any treedepth saturations?
max(np[np$Parameter == "treedepth__", "Value"])
table(np[np$Parameter == "treedepth__", "Value"])

####### PROJECTION L

df <- df %>%
  mutate(
    z_age          = scale(Age)[,1],
    z_edu          = scale(Education)[,1],
    z_lesion       = scale(Lesion_Size)[,1],
    z_time         = scale(Interval)[,1],
    z_latind       = scale(Lat_index)[,1],
    z_Anterior_Th_L = scale(Anterior_Th_L)[,1],
    z_FST_L        = scale(FST_L)[,1],
  )

clinical_vars <- "z_age + z_edu + z_lesion + z_time + z_latind + Barthel +
                   MCQ + Picture_Naming + Neglect + EF +
                   Gesture_Imitation + Gesture_Repetition + 
                   Gesture_Production + Multi_Object_Use"

projectionl_vars <- c("z_Anterior_Th_L", "z_FST_L")

# Initialize list of models
bayes.mdl.projl <- list()

# Helper to build and run model
run_model <- function(formula_str, name) {
  formula_obj <- as.formula(formula_str)
  fit <- brm(
    formula = formula_obj,
    data = df,
    family = gaussian(),
    save_pars = save_pars(all = TRUE),
    iter = 5000,
    warmup = 1000,
    control = list(adapt_delta = 0.99, max_treedepth = 15),
    seed = 666,
    file = paste0("models/", name)
  )
  bayes.mdl.projl[[name]] <<- fit
}

# Build base formula part
clinical_formula_part <- paste(clinical_vars, collapse = " + ")

# --- Additive models ---
run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ z_Anterior_Th_L"),
  "clinical_Anterior_Th_L")

run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ z_FST_L"),
  "clinical_FST_L")

run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ z_Anterior_Th_L + z_FST_L"),
  "clinical_Anterior_Th_L_FST_L"
)


# --- Interaction models ---
base_plus_main <- paste("Figure_copy ~", clinical_formula_part, "+ z_Anterior_Th_L + z_CST_L")

run_model(paste(base_plus_main, "+ z_Anterior_Th_L:z_FST_L"), "inter_Anterior_Th_L_FST_L")

save(bayes.mdl.projl, file = "model_projLonlyCORRECT.RData")

# --- Hierarchical Comparison ---
model_names <- names(bayes.mdl.projl)
bf.res <- list()

for (i in 1:(length(model_names) - 1)) {
  m1 <- bayes.mdl.projl[[model_names[i]]]
  m2 <- bayes.mdl.projl[[model_names[i + 1]]]
  bf <- bayes_factor(m2, m1)
  bf.res[[i]] <- data.frame(
    model_1 = model_names[i],
    model_2 = model_names[i + 1],
    BF_21 = bf$bf
  )
}

bf_table <- do.call(rbind, bf.res)
write.csv2(bf_table, file = "projleft_bf_hierarchical_comparison_assEF_latCORRECT.csv", row.names = FALSE)

# Save posterior model probabilities
post_probs_projl <- post_prob(bayes.mdl.projl[[1]], bayes.mdl.projl[[2]], bayes.mdl.projl[[3]],
                              bayes.mdl.projl[[4]], bayes.mdl.projl[[5]], bayes.mdl.projl[[6]],
                              bayes.mdl.projl[[7]], bayes.mdl.projl[[8]], bayes.mdl.projl[[9]],
                              bayes.mdl.projl[[10]], bayes.mdl.projl[[11]], bayes.mdl.projl[[12]],
                              bayes.mdl.projl[[13]], bayes.mdl.projl[[14]], bayes.mdl.projl[[15]], bayes.mdl.projl[[16]], bayes.mdl.projl[[17]],
                              bayes.mdl.projl[[18]], bayes.mdl.projl[[19]], bayes.mdl.projl[[20]],
                              bayes.mdl.projl[[21]], bayes.mdl.projl[[22]], bayes.mdl.projl[[23]],
                              bayes.mdl.projl[[24]], bayes.mdl.projl[[25]], bayes.mdl.projl[[26]],
                              bayes.mdl.projl[[27]], bayes.mdl.projl[[28]], bayes.mdl.projl[[29]], bayes.mdl.projl[[30]], bayes.mdl.projl[[31]],
                              bayes.mdl.projl[[32]], bayes.mdl.projl[[33]], bayes.mdl.projl[[34]],
                              bayes.mdl.projl[[35]], bayes.mdl.projl[[36]], bayes.mdl.projl[[37]],
                              bayes.mdl.projl[[38]], bayes.mdl.projl[[39]], bayes.mdl.projl[[40]],
                              bayes.mdl.projl[[41]], bayes.mdl.projl[[42]], bayes.mdl.projl[[43]], bayes.mdl.projl[[44]], bayes.mdl.projl[[45]],
                              bayes.mdl.projl[[46]], bayes.mdl.projl[[47]], bayes.mdl.projl[[48]],
                              bayes.mdl.projl[[49]], bayes.mdl.projl[[50]], bayes.mdl.projl[[51]],
                              bayes.mdl.projl[[52]], bayes.mdl.projl[[53]], bayes.mdl.projl[[54]],
                              bayes.mdl.projl[[55]], bayes.mdl.projl[[56]], bayes.mdl.projl[[57]], bayes.mdl.projl[[58]], bayes.mdl.projl[[59]],
                              bayes.mdl.projl[[60]], bayes.mdl.projl[[61]], bayes.mdl.projl[[62]],
                              bayes.mdl.projl[[63]], bayes.mdl.projl[[64]], bayes.mdl.projl[[65]],
                              bayes.mdl.projl[[66]], bayes.mdl.projl[[67]], bayes.mdl.projl[[68]],
                              bayes.mdl.projl[[69]], bayes.mdl.projl[[70]], bayes.mdl.projl[[71]], bayes.mdl.projl[[72]], bayes.mdl.projl[[73]],
                              bayes.mdl.projl[[74]], bayes.mdl.projl[[75]], bayes.mdl.projl[[76]],
                              bayes.mdl.projl[[77]], bayes.mdl.projl[[78]], bayes.mdl.projl[[79]],
                              bayes.mdl.projl[[80]], bayes.mdl.projl[[81]], bayes.mdl.projl[[82]],
                              bayes.mdl.projl[[83]], bayes.mdl.projl[[84]], bayes.mdl.projl[[85]], bayes.mdl.projl[[86]], bayes.mdl.projl[[87]],
                              bayes.mdl.projl[[88]], bayes.mdl.projl[[89]], bayes.mdl.projl[[90]],
                              bayes.mdl.projl[[91]], bayes.mdl.projl[[92]], bayes.mdl.projl[[93]],
                              bayes.mdl.projl[[94]], bayes.mdl.projl[[95]], bayes.mdl.projl[[96]],
                              bayes.mdl.projl[[97]], bayes.mdl.projl[[98]], bayes.mdl.projl[[99]], bayes.mdl.projl[[100]], bayes.mdl.projl[[101]],
                              bayes.mdl.projl[[102]], bayes.mdl.projl[[103]], bayes.mdl.projl[[104]],
                              bayes.mdl.projl[[105]], bayes.mdl.projl[[106]], bayes.mdl.projl[[107]],
                              bayes.mdl.projl[[108]], bayes.mdl.projl[[109]], bayes.mdl.projl[[110]])

write.csv2(round(post_probs_projl, 3), file = "projL_posterior_model_probs_ef_lat.csv")
save(post_probs_projl, file = "posteriorprob_projLonly.RData")

#!!!!!!!!DIAGNOSTICS (LOOKING GOOD YAY)
library(bridgesampling)

fit110 <- bayes.mdl.projl[[110]]
fit109 <- bayes.mdl.projl[[109]]


# Re-run bridge sampling several times
bs109_list <- replicate(
  5,
  bridge_sampler(fit109, method = "warp3", silent = TRUE),
  simplify = FALSE
)
bs110_list <- replicate(
  5,
  bridge_sampler(fit110, method = "warp3", silent = TRUE),
  simplify = FALSE
)

logml109 <- sapply(bs109_list, function(x) x$logml)
logml110 <- sapply(bs110_list, function(x) x$logml)

cbind(logml109, logml110)
sd(logml109); sd(logml110)
range(logml109); range(logml110)
summary(fit110) 
np <- nuts_params(fit110)

# How many divergences?
sum(np$Parameter == "divergent__" & np$Value == 1)

# Any treedepth saturations?
max(np[np$Parameter == "treedepth__", "Value"])
table(np[np$Parameter == "treedepth__", "Value"])

#################### PROJ RIGHT 

df <- df %>%
  mutate(
    z_age          = scale(Age)[,1],
    z_edu          = scale(Education)[,1],
    z_lesion       = scale(Lesion_Size)[,1],
    z_time         = scale(Interval)[,1],
    z_latind       = scale(Lat_index)[,1],
    z_Anterior_Th_R = scale(Anterior_Th_R)[,1],
    z_CST_R        = scale(CST_R)[,1],
    z_FST_R        = scale(FST_R)[,1],
    z_Pons_R       = scale(Pons_R)[,1]
  )

clinical_vars <- "z_age + z_edu + z_lesion + z_time + z_latind + Barthel +
                   MCQ + Picture_Naming + Neglect + EF +
                   Gesture_Imitation + Gesture_Repetition + 
                   Gesture_Production + Multi_Object_Use"

projectionl_vars <- c("z_Anterior_Th_R", "z_CST_R", "z_FST_R", "z_Pons_R")

# Initialize list of models
bayes.mdl.projr <- list()

# Helper to build and run model
run_model <- function(formula_str, name) {
  formula_obj <- as.formula(formula_str)
  fit <- brm(
    formula = formula_obj,
    data = df,
    family = gaussian(),
    save_pars = save_pars(all = TRUE),
    iter = 5000,
    warmup = 1000,
    control = list(adapt_delta = 0.99, max_treedepth = 15),
    seed = 666,
    file = paste0("models/", name)
  )
  bayes.mdl.projr[[name]] <<- fit
}

# Build base formula part
clinical_formula_part <- paste(clinical_vars, collapse = " + ")

# --- Additive models ---
run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ z_Anterior_Th_R"),
  "clinical_z_Anterior_Th_R"
)
#run_model(
# paste("Figure_copy ~", clinical_formula_part, "+ z_Anterior_Th_R"),
#"clinical_z_Anterior_Th_R"
#)
run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ z_CST_R"),
  "clinical_z_CST_R"
)
#run_model(
# paste("Figure_copy ~", clinical_formula_part, "+ z_CST_R"),
#"clinical_z_CST_R"
#)
run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ z_FST_R"),
  "clinical_z_FST_R"
)
#run_model(
# paste("Figure_copy ~", clinical_formula_part, "+ z_FST_R"),
#"clinical_z_FST_R"
#)
run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ z_Pons_R"),
  "clinical_z_Pons_R"
)
#run_model(
# paste("Figure_copy ~", clinical_formula_part, "+ z_Pons_R"),
#"clinical_z_Pons_R"
#)
run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ z_Anterior_Th_R + z_CST_R"),
  "clinical_z_Anterior_Th_R_z_CST_R"
)
run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ z_Anterior_Th_R + z_FST_R"),
  "clinical_z_Anterior_Th_R_z_FST_R"
)
run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ z_Anterior_Th_R + z_Pons_R"),
  "clinical_z_Anterior_Th_R_z_Pons_R"
)

run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ z_CST_R + z_FST_R"),
  "clinical_z_CST_R_z_FST_R"
)

run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ z_CST_R + z_Pons_R"),
  "clinical_z_CST_R_z_Pons_R"
)

run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ z_FST_R + z_Pons_R"),
  "clinical_z_FST_R_z_Pons_R"
)

run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ z_Anterior_Th_R + z_CST_R + z_FST_R"),
  "clinical_z_Anterior_Th_R_z_CST_R_z_FST_R"
)

run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ z_Anterior_Th_R + z_CST_R + z_Pons_R"),
  "clinical_z_Anterior_Th_R_z_CST_R_z_Pons_R"
)

run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ z_Anterior_Th_R + z_FST_R + z_Pons_R"),
  "clinical_z_Anterior_Th_R_z_FST_R_z_Pons_R"
)

run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ z_CST_R + z_FST_R + z_Pons_R"),
  "clinical_CST_z_FST_R_z_Pons_R"
)

run_model(
  paste("Figure_copy ~", clinical_formula_part, "+ z_Anterior_Th_R + z_CST_R + z_FST_R + z_Pons_R"),
  "clinical_all4"
)


# --- Interaction models ---
base_plus_main <- paste("Figure_copy ~", clinical_formula_part, "+ z_Anterior_Th_R + z_CST_R + z_FST_R + z_Pons_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R"), "inter_z_Anterior_Th_R_z_CST_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_FST_R"), "inter_z_Anterior_Th_R_z_FST_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_Pons_R"), "inter_z_Anterior_Th_R_z_Pons_R")
run_model(paste(base_plus_main, "+ z_CST_R:z_FST_R"), "inter_z_CST_R_z_FST_R")
run_model(paste(base_plus_main, "+ z_CST_R:z_Pons_R"), "inter_z_CST_R_z_Pons_R")
run_model(paste(base_plus_main, "+ z_FST_R:z_Pons_R"), "inter_clinical_z_FST_R_z_Pons_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R + z_Anterior_Th_R:z_FST_R"), "inter_z_Anterior_Th_R_z_CST_R_z_Anterior_Th_R_z_FST_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R + z_Anterior_Th_R:z_Pons_R"), "inter_z_Anterior_Th_R_z_CST_R_z_Anterior_Th_R_z_Pons_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R + z_CST_R:z_FST_R"), "inter_z_Anterior_Th_R_z_CST_R_z_CST_R_z_FST_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R + z_CST_R:z_Pons_R"), "inter_z_Anterior_Th_R_z_CST_R_z_CST_R_z_Pons_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R + z_FST_R:z_Pons_R"), "inter_z_Anterior_Th_R_z_CST_R_z_FST_R_z_Pons_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_FST_R + z_Anterior_Th_R:z_Pons_R"), "inter_z_Anterior_Th_R_z_FST_R_z_Anterior_Th_R_z_Pons_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_FST_R + z_CST_R:z_FST_R"), "inter_z_Anterior_Th_R_z_FST_R_z_CST_R_z_FST_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_FST_R + z_CST_R:z_Pons_R"), "inter_z_Anterior_Th_R_z_FST_R_z_CST_R_z_Pons_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_FST_R + z_FST_R:z_Pons_R"), "inter_z_Anterior_Th_R_z_FST_R_z_FST_R_z_Pons_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_Pons_R + z_CST_R:z_FST_R"), "inter_z_Anterior_Th_R_z_Pons_R_z_CST_R_z_FST_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_Pons_R + z_CST_R:z_Pons_R"), "inter_z_Anterior_Th_R_z_Pons_R_z_CST_R_z_Pons_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_Pons_R + z_FST_R:z_Pons_R"), "inter_z_Anterior_Th_R_z_Pons_R_z_FST_R_Pons_")
run_model(paste(base_plus_main, "+ z_CST_R:z_FST_R + z_CST_R:z_Pons_R"), "inter_z_CST_R_z_FST_R_z_CST_R_z_Pons_R")
run_model(paste(base_plus_main, "+ z_CST_R:z_FST_R + z_FST_R:z_Pons_R"), "inter_z_CST_R_z_FST_R_z_FST_R_Pons_")
run_model(paste(base_plus_main, "+ z_CST_R:z_Pons_R + z_FST_R:z_Pons_R"), "inter_z_CST_R_z_Pons_R_z_FST_R_z_Pons_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R + z_Anterior_Th_R:z_FST_R + z_Anterior_Th_R:z_Pons_R"), "inter_2way_3_1")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R + z_Anterior_Th_R:z_FST_R + z_CST_R:z_FST_R"), "inter_2way_3_2")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R + z_Anterior_Th_R:z_FST_R + z_CST_R:z_Pons_R"), "inter_2way_3_3")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R + z_Anterior_Th_R:z_FST_R + z_FST_R:z_Pons_R"), "inter_2way_3_4")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R + z_Anterior_Th_R:z_Pons_R + z_CST_R:z_FST_R"), "inter_2way_3_5")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R + z_Anterior_Th_R:z_Pons_R + z_CST_R:z_Pons_R"), "inter_2way_3_6")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R + z_Anterior_Th_R:z_Pons_R + z_FST_R:z_Pons_R"), "inter_2way_3_7")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R + z_CST_R:z_FST_R + z_CST_R:z_Pons_R"), "inter_2way_3_8")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R + z_CST_R:z_FST_R + z_FST_R:z_Pons_R"), "inter_2way_3_9")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R + z_CST_R:z_Pons_R + z_FST_R:z_Pons_R"), "inter_2way_3_10")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_FST_R + z_Anterior_Th_R:z_Pons_R + z_CST_R:z_FST_R"), "inter_2way_3_11")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_FST_R + z_Anterior_Th_R:z_Pons_R + z_CST_R:z_Pons_R"), "inter_2way_3_12")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_FST_R + z_Anterior_Th_R:z_Pons_R + z_FST_R:z_Pons_R"), "inter_2way_3_13")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_FST_R + z_CST_R:z_FST_R + z_CST_R:z_Pons_R"), "inter_2way_3_14")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_FST_R + z_CST_R:z_FST_R + z_FST_R:z_Pons_R"), "inter_2way_3_15")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_FST_R + z_CST_R:z_Pons_R + z_FST_R:z_Pons_R"), "inter_2way_3_16")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_Pons_R + z_CST_R:z_FST_R + z_CST_R:z_Pons_R"), "inter_2way_3_17")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_Pons_R + z_CST_R:z_FST_R + z_FST_R:z_Pons_R"), "inter_2way_3_18")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_Pons_R + z_CST_R:z_Pons_R + z_FST_R:z_Pons_R"), "inter_2way_3_19")
run_model(paste(base_plus_main, "+ z_CST_R:z_FST_R + z_CST_R:z_Pons_R + z_FST_R:z_Pons_R"), "inter_2way_3_20")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R + z_Anterior_Th_R:z_FST_R + z_Anterior_Th_R:z_Pons_R + z_CST_R:z_FST_R"), "inter_all_2way_comb1")
run_model(paste(base_plus_main,"+ z_Anterior_Th_R:z_CST_R + z_Anterior_Th_R:z_FST_R + z_Anterior_Th_R:z_Pons_R + z_CST_R:z_Pons_R"),"inter_all_2way_comb2")
run_model(paste(base_plus_main,"+ z_Anterior_Th_R:z_CST_R + z_Anterior_Th_R:z_FST_R + z_Anterior_Th_R:z_Pons_R + z_FST_R:z_Pons_R"),"inter_all_2way_comb3")
run_model(paste(base_plus_main,"+ z_Anterior_Th_R:z_CST_R + z_Anterior_Th_R:z_FST_R + z_CST_R:z_FST_R + z_CST_R:z_Pons_R"),"inter_all_2way_comb4")
run_model(paste(base_plus_main,"+ z_Anterior_Th_R:z_CST_R + z_Anterior_Th_R:z_FST_R + z_CST_R:z_FST_R + z_FST_R:z_Pons_R"),"inter_all_2way_comb5")
run_model(paste(base_plus_main,"+ z_Anterior_Th_R:z_CST_R + z_Anterior_Th_R:z_Pons_R + z_CST_R:z_FST_R + z_CST_R:z_Pons_R"),"inter_all_2way_comb6")
run_model(paste(base_plus_main,"+ z_Anterior_Th_R:z_CST_R + z_Anterior_Th_R:z_Pons_R + z_CST_R:z_FST_R + z_FST_R:z_Pons_R"),"inter_all_2way_comb7")
run_model(paste(base_plus_main,"+ z_Anterior_Th_R:z_CST_R + z_CST_R:z_FST_R + z_CST_R:z_Pons_R + z_FST_R:z_Pons_R"),"inter_all_2way_comb8")
run_model(paste(base_plus_main,"+ z_Anterior_Th_R:z_FST_R + z_Anterior_Th_R:z_Pons_R + z_CST_R:z_FST_R + z_CST_R:z_Pons_R"),"inter_all_2way_comb9")
run_model(paste(base_plus_main,"+ z_Anterior_Th_R:z_FST_R + z_Anterior_Th_R:z_Pons_R + z_CST_R:z_FST_R + z_FST_R:z_Pons_R"),"inter_all_2way_comb10")
run_model(paste(base_plus_main,"+ z_Anterior_Th_R:z_Pons_R + z_CST_R:z_FST_R + z_CST_R:z_Pons_R + z_FST_R:z_Pons_R"),"inter_all_2way_comb11")
run_model(paste(base_plus_main,"+ z_Anterior_Th_R:z_CST_R + z_Anterior_Th_R:z_FST_R + z_Anterior_Th_R:z_Pons_R + z_CST_R:z_Pons_R"),"inter_all_2way_comb12")
run_model(paste(base_plus_main,"+ z_Anterior_Th_R:z_CST_R + z_Anterior_Th_R:z_Pons_R + z_CST_R:z_Pons_R + z_FST_R:z_Pons_R"), "inter_all_2way_comb13")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_FST_R + z_Anterior_Th_R:z_Pons_R + z_CST_R:z_Pons_R + z_FST_R:z_Pons_R"), "inter_all_2way_comb14")
run_model(paste(base_plus_main,"+ z_Anterior_Th_R:z_CST_R + z_CST_R:z_FST_R + z_CST_R:z_Pons_R + z_FST_R:z_Pons_R"), "inter_all_2way_comb15")

# --- Interaction models --- 3-way

base_plus_main <- paste("Figure_copy ~", clinical_formula_part,
                        "+ z_Anterior_Th_R + z_CST_R + z_FST_R + z_Pons_R",
                        "+ z_Anterior_Th_R:z_CST_R + z_Anterior_Th_R:z_FST_R + z_Anterior_Th_R:z_Pons_R +",
                        "z_CST_R:z_FST_R + z_CST_R:z_Pons_R + z_FST_R:z_Pons_R")

run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R:z_FST_R"), "inter_3way_z_Anterior_Th_R_z_CST_R_z_FST_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R:z_Pons_R"), "inter_3way_z_Anterior_Th_R_z_CST_R_z_Pons_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_FST_R:z_Pons_R"), "inter_3way_z_Anterior_Th_R_z_FST_R_z_Pons_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R:z_Pons_R"), "inter_3way_z_Anterior_Th_R_z_CST_R_z_Pons_R")
run_model(paste(base_plus_main, "+ z_CST_R:z_FST_R:z_Pons_R"), "inter_3way_z_CST_R_z_FST_R_z_Pons_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R:z_Anterior_Th_R"), "inter_3way_z_Anterior_Th_R_z_CST_R_z_Anterior_Th_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_FST_R:z_Anterior_Th_R"), "inter_3way_z_Anterior_Th_R_z_FST_R_z_Anterior_Th_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_Pons_R:z_Anterior_Th_R"), "inter_3way_z_Anterior_Th_R_z_Pons_R_z_Anterior_Th_R")
run_model(paste(base_plus_main, "+ z_CST_R:z_FST_R:z_CST_R"), "inter_3way_z_CST_R_z_FST_R_z_CST_R")
run_model(paste(base_plus_main, "+ z_CST_R:z_Pons_R:z_CST_R"), "inter_3way_z_CST_R_z_Pons_R_z_CST_R")
run_model(paste(base_plus_main, "+ z_FST_R:z_Pons_R:z_FST_R"), "inter_3way_z_FST_R_z_Pons_R_z_FST_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_FST_R:z_CST_R"), "inter_3way_z_Anterior_Th_R_z_FST_R_z_CST_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_Pons_R:z_CST_R"), "inter_3way_z_Anterior_Th_R_z_Pons_R_z_CST_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_Pons_R:z_FST_R"), "inter_3way_z_Anterior_Th_R_z_Pons_R_z_FST_R")
run_model(paste(base_plus_main, "+ z_CST_R:z_Pons_R:z_FST_R"), "inter_3way_z_CST_R_z_Pons_R_z_FST_R")
run_model(paste(base_plus_main, "+ z_CST_R:z_Anterior_Th_R:z_Pons_R"), "inter_3way_z_CST_R_z_Anterior_Th_R_z_Pons_R")
run_model(paste(base_plus_main, "+ z_CST_R:z_Anterior_Th_R:z_FST_R"), "inter_3way_z_CST_R_z_Anterior_Th_R_z_FST_R")
run_model(paste(base_plus_main, "+ z_FST_R:z_Anterior_Th_R:z_Pons_R"), "inter_3way_z_FST_R_z_Anterior_Th_R_z_Pons_R")
run_model(paste(base_plus_main, "+ z_FST_R:z_Anterior_Th_R:z_CST_R"), "inter_3way_z_FST_R_z_Anterior_Th_R_z_CST_R")
run_model(paste(base_plus_main, "+ z_Pons_R:z_Anterior_Th_R:z_CST_R"), "inter_3way_z_Pons_R_z_Anterior_Th_R_z_CST_R")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R:z_FST_R + z_Anterior_Th_R:z_CST_R:z_Pons_R"), "inter_2_3way_comb1")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R:z_FST_R + z_Anterior_Th_R:z_FST_R:z_Pons_R"), "inter_2_3way_comb2")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R:z_FST_R + z_Anterior_Th_R:z_Pons_R:z_FST_R"), "inter_2_3way_comb3")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R:z_FST_R + z_CST_R:z_FST_R:z_Pons_R"), "inter_2_3way_comb4")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R:z_Pons_R + z_Anterior_Th_R:z_FST_R:z_Pons_R"), "inter_2_3way_comb5")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R:z_Pons_R + z_CST_R:z_FST_R:z_Pons_R"), "inter_2_3way_comb6")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_FST_R:z_Pons_R + z_CST_R:z_FST_R:z_Pons_R"), "inter_2_3way_comb7")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R:z_Pons_R + z_Anterior_Th_R:z_CST_R:z_FST_R"), "inter_2_3way_comb8")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_FST_R:z_Pons_R + z_Anterior_Th_R:z_CST_R:z_FST_R"), "inter_2_3way_comb9")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_Pons_R:z_FST_R + z_Anterior_Th_R:z_CST_R:z_FST_R"), "inter_2_3way_comb10")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R:z_Pons_R + z_Anterior_Th_R:z_Pons_R:z_FST_R"), "inter_2_3way_comb11")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R:z_Pons_R + z_Anterior_Th_R:z_FST_R:z_Pons_R"), "inter_2_3way_comb12")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_FST_R:z_Pons_R + z_Anterior_Th_R:z_Pons_R:z_FST_R"), "inter_2_3way_comb13")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_Pons_R:z_FST_R + z_CST_R:z_FST_R:z_Pons_R"), "inter_2_3way_comb14")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_Pons_R:z_FST_R + z_Anterior_Th_R:z_CST_R:z_Pons_R"), "inter_2_3way_comb15")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R:z_FST_R + z_Anterior_Th_R:z_CST_R:z_Pons_R + z_Anterior_Th_R:z_FST_R:z_Pons_R"), "inter_all_3way_comb1")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R:z_FST_R + z_Anterior_Th_R:z_CST_R:z_Pons_R + z_CST_R:z_FST_R:z_Pons_R"), "inter_all_3way_comb2")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R:z_FST_R + z_Anterior_Th_R:z_FST_R:z_Pons_R + z_CST_R:z_FST_R:z_Pons_R"), "inter_all_3way_comb3")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R:z_Pons_R + z_Anterior_Th_R:z_FST_R:z_Pons_R + z_CST_R:z_FST_R:z_Pons_R"), "inter_all_3way_comb4")
run_model(paste(base_plus_main, "+ z_Anterior_Th_R:z_CST_R:z_Pons_R + z_Anterior_Th_R:z_FST_R:z_Pons_R + z_CST_R:z_FST_R:z_Pons_R + z_Anterior_Th_R:z_CST_R:z_Pons_R:z_FST_R"), "inter_all_4way")

save(bayes.mdl.projr, file = "model_projRonly.RData")

# --- Hierarchical Comparison ---
model_names <- names(bayes.mdl.projr)
bf.res <- list()

for (i in 1:(length(model_names) - 1)) {
  m1 <- bayes.mdl.projr[[model_names[i]]]
  m2 <- bayes.mdl.projr[[model_names[i + 1]]]
  bf <- bayes_factor(m2, m1)
  bf.res[[i]] <- data.frame(
    model_1 = model_names[i],
    model_2 = model_names[i + 1],
    BF_21 = bf$bf
  )
}

bf_table <- do.call(rbind, bf.res)
write.csv2(bf_table, file = "pright_bf_hierarchical_comparison_assEF_latCORRECT.csv", row.names = FALSE)

# Save posterior model probabilities
post_probs_projr <- post_prob(bayes.mdl.projr[[1]], bayes.mdl.projr[[2]], bayes.mdl.projr[[3]],
                              bayes.mdl.projr[[4]], bayes.mdl.projr[[5]], bayes.mdl.projr[[6]],
                              bayes.mdl.projr[[7]], bayes.mdl.projr[[8]], bayes.mdl.projr[[9]],
                              bayes.mdl.projr[[10]], bayes.mdl.projr[[11]], bayes.mdl.projr[[12]],
                              bayes.mdl.projr[[13]], bayes.mdl.projr[[14]], bayes.mdl.projr[[15]], bayes.mdl.projr[[16]], bayes.mdl.projr[[17]],
                              bayes.mdl.projr[[18]], bayes.mdl.projr[[19]], bayes.mdl.projr[[20]],
                              bayes.mdl.projr[[21]], bayes.mdl.projr[[22]], bayes.mdl.projr[[23]],
                              bayes.mdl.projr[[24]], bayes.mdl.projr[[25]], bayes.mdl.projr[[26]],
                              bayes.mdl.projr[[27]], bayes.mdl.projr[[28]], bayes.mdl.projr[[29]], bayes.mdl.projr[[30]], bayes.mdl.projr[[31]],
                              bayes.mdl.projr[[32]], bayes.mdl.projr[[33]], bayes.mdl.projr[[34]],
                              bayes.mdl.projr[[35]], bayes.mdl.projr[[36]], bayes.mdl.projr[[37]],
                              bayes.mdl.projr[[38]], bayes.mdl.projr[[39]], bayes.mdl.projr[[40]],
                              bayes.mdl.projr[[41]], bayes.mdl.projr[[42]], bayes.mdl.projr[[43]], bayes.mdl.projr[[44]], bayes.mdl.projr[[45]],
                              bayes.mdl.projr[[46]], bayes.mdl.projr[[47]], bayes.mdl.projr[[48]],
                              bayes.mdl.projr[[49]], bayes.mdl.projr[[50]], bayes.mdl.projr[[51]],
                              bayes.mdl.projr[[52]], bayes.mdl.projr[[53]], bayes.mdl.projr[[54]],
                              bayes.mdl.projr[[55]], bayes.mdl.projr[[56]], bayes.mdl.projr[[57]], bayes.mdl.projr[[58]], bayes.mdl.projr[[59]],
                              bayes.mdl.projr[[60]], bayes.mdl.projr[[61]], bayes.mdl.projr[[62]],
                              bayes.mdl.projr[[63]], bayes.mdl.projr[[64]], bayes.mdl.projr[[65]],
                              bayes.mdl.projr[[66]], bayes.mdl.projr[[67]], bayes.mdl.projr[[68]],
                              bayes.mdl.projr[[69]], bayes.mdl.projr[[70]], bayes.mdl.projr[[71]], bayes.mdl.projr[[72]], bayes.mdl.projr[[73]],
                              bayes.mdl.projr[[74]], bayes.mdl.projr[[75]], bayes.mdl.projr[[76]],
                              bayes.mdl.projr[[77]], bayes.mdl.projr[[78]], bayes.mdl.projr[[79]],
                              bayes.mdl.projr[[80]], bayes.mdl.projr[[81]], bayes.mdl.projr[[82]],
                              bayes.mdl.projr[[83]], bayes.mdl.projr[[84]], bayes.mdl.projr[[85]], bayes.mdl.projr[[86]], bayes.mdl.projr[[87]],
                              bayes.mdl.projr[[88]], bayes.mdl.projr[[89]], bayes.mdl.projr[[90]],
                              bayes.mdl.projr[[91]], bayes.mdl.projr[[92]], bayes.mdl.projr[[93]],
                              bayes.mdl.projr[[94]], bayes.mdl.projr[[95]], bayes.mdl.projr[[96]],
                              bayes.mdl.projr[[97]], bayes.mdl.projr[[98]], bayes.mdl.projr[[99]], bayes.mdl.projr[[100]], bayes.mdl.projr[[101]],
                              bayes.mdl.projr[[102]], bayes.mdl.projr[[103]], bayes.mdl.projr[[104]],
                              bayes.mdl.projr[[105]], bayes.mdl.projr[[106]], bayes.mdl.projr[[107]],
                              bayes.mdl.projr[[108]], bayes.mdl.projr[[109]], bayes.mdl.projr[[110]])

write.csv2(round(post_probs_projr, 3), file = "projR_posterior_model_probs_ef_lat.csv")
save(post_probs_projr, file = "posteriorprob_projRonlyCORRECT.RData")

#########  MODELS COMPARISON

# Define variable groups
df <- df %>%
  mutate(
    z_age          = scale(Age)[,1],
    z_edu          = scale(Education)[,1],
    z_lesion       = scale(Lesion_Size)[,1],
    z_time         = scale(Interval)[,1],
    z_latind       = scale(Lat_index)[,1],
    z_Anterior_Th_L = scale(Anterior_Th_L)[,1],
    z_CST_L        = scale(CST_L)[,1],
    z_FST_L        = scale(FST_L)[,1],
    z_Pons_L       = scale(Pons_L)[,1],
    z_Anterior_Th_R = scale(Anterior_Th_R)[,1],
    z_CST_R        = scale(CST_R)[,1],
    z_FST_R        = scale(FST_R)[,1],
    z_Pons_R       = scale(Pons_R)[,1],
    z_CC        = scale(CC)[,1],
    z_AC        = scale(AC)[,1],
    z_Frontal_CC       = scale(Frontal_CC)[,1],
    z_IFOF_R        = scale(IFOF_R)[,1],
    z_IFOF_L        = scale(IFOF_L)[,1],
    z_ILF_R       = scale(ILF_R)[,1],
    z_ILF_L       = scale(ILF_L)[,1],
  )

clinical_vars <- "z_age + z_edu + z_lesion + z_time + z_latind + Barthel +
                   MCQ + Picture_Naming + Neglect + EF +
                   Gesture_Imitation + Gesture_Repetition + 
                   Gesture_Production + Multi_Object_Use"

projectionL_model <- brm(
  Figure_copy ~ z_age + z_edu + z_lesion + z_time + z_latind + Barthel +
    MCQ + Picture_Naming + Neglect + EF +
    Gesture_Imitation + Gesture_Repetition + 
    Gesture_Production + Multi_Object_Use +
    z_Anterior_Th_L + z_FST_L + 
    z_Anterior_Th_L:z_FST_L,
  data = df,
  family = gaussian(),
  save_pars = save_pars(all = TRUE),
  iter = 5000,
  warmup = 1000,
  chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 15),
  seed = 666, cores = 4
)

projection_modelR <- brm(
  Figure_copy ~ z_age + z_edu + z_lesion + z_time + z_latind + Barthel +
    MCQ + Picture_Naming + Neglect + EF +
    Gesture_Imitation + Gesture_Repetition + 
    Gesture_Production + Multi_Object_Use +
    z_Anterior_Th_R + z_CST_R + z_FST_R + z_Pons_R + 
    z_Anterior_Th_R:z_CST_R + z_Anterior_Th_R:z_FST_R + z_CST_R:z_FST_R + z_Anterior_Th_R:z_Pons_R + z_CST_R:z_Pons_R + z_FST_R:z_Pons_R + 
    z_Anterior_Th_R:z_CST_R:z_FST_R + z_Anterior_Th_R:z_CST_R:z_Pons_R + z_Anterior_Th_R:z_FST_R:z_Pons_R +
    z_CST_R:z_FST_R:z_Pons_R + z_Anterior_Th_R:z_CST_R:z_FST_R:z_Pons_R,
  data = df,
  family = gaussian(),
  save_pars = save_pars(all = TRUE),
  iter = 5000,
  warmup = 1000,
  chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 15),
  seed = 666, cores = 4
)


commissural_model <- brm(
  Figure_copy ~ z_age + z_edu + z_lesion + z_time + z_latind + Barthel +
    MCQ + Picture_Naming + Neglect + EF +
    Gesture_Imitation + Gesture_Repetition + 
    Gesture_Production + Multi_Object_Use +
    z_AC + z_Frontal_CC +
    z_AC:z_Frontal_CC,
  data = df,
  family = gaussian(),
  save_pars = save_pars(all = TRUE),
  iter = 5000,
  warmup = 1000,
  chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 15),
  seed = 666, cores = 4
)


ass_model <- brm(
  Figure_copy ~ z_age + z_edu + z_lesion + z_time + z_latind + Barthel +
    MCQ + Picture_Naming + Neglect + EF +
    Gesture_Imitation + Gesture_Repetition + 
    Gesture_Production + Multi_Object_Use +
    z_IFOF_R + z_IFOF_L + z_ILF_R +
    z_IFOF_R:z_IFOF_L + z_IFOF_R:z_ILF_R + z_IFOF_L:z_ILF_R + z_IFOF_R:z_IFOF_L:z_ILF_R,
  data = df,
  family = gaussian(),
  #prior = commissural_priors,
  save_pars = save_pars(all = TRUE),
  iter = 1000,
  warmup = 500,
  chains = 4,
  cores = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 15),
  seed = 666
)

bayes_factor(projectionL_model,clinical_model)# 6.72469
bayes_factor(projection_modelR,clinical_model)#3.89569
bayes_factor(commissural_model, clinical_model)#0.55332
bayes_factor(ass_model, clinical_model)#0.01538
