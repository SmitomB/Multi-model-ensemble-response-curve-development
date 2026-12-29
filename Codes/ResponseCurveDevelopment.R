# ==============================================================================
# Title: Multimodel ensemble development for response curves
# Author: Smitom Borah
# ==============================================================================



# ------------------------------------------------------------------------------
# Setup
# ------------------------------------------------------------------------------
# Clean the working environment
cat("\014"); rm(list = ls(all = TRUE)); graphics.off()

# Load packages
my_packages <- c("tidyverse", "zoo", "psych", "readxl", "loo", "reshape2",
                 "gridExtra", "truncnorm", "rstan", "matrixStats", "bayesplot",
                 "knitr", "kableExtra")

## If any package was not installed
missing <- my_packages[!(my_packages %in% rownames(installed.packages()))]
if (length(missing)) install.packages(missing)

## load the packages
invisible(lapply(my_packages, library, character.only = TRUE))

# Create custom functions
## Coefficient of determination
R2 <- function(y, yhat, na.rm = TRUE) {
  if (na.rm) {
    keep <- complete.cases(y, yhat)
    y <- y[keep]; yhat <- yhat[keep]
  }
  1 - sum((y - yhat)^2) / sum((y - mean(y))^2)
}

## Box-Cox transformation
BC_trans <- function(val, lambda1, lambda2) {
  if (lambda1 == 0) {
    log(val + lambda2)
  } else {
    ((val + lambda2)^lambda1 - 1) / lambda1
  }
}

## Box-Cox back-transformation
Back_BC_trans <- function(trans.val, lambda1, lambda2) {
  if (lambda1 == 0) {
    exp(trans.val) - lambda2
  } else {
    (1 + lambda1 * trans.val)^(1 / lambda1) - lambda2
  }
}


# Global parameters
lambda1  <- 0.50   # Box-Cox power parameter
lambda2  <- 0.50   # Box-Cox shift parameter
pert_min <- 0.05   # lower prediction interval quantile (5th)
pert_max <- 0.95   # upper prediction interval quantile (95th)
tol      <- 1e-9   # tolerance for lambda1 ≈ 0
# ------------------------------------------------------------------------------



# ------------------------------------------------------------------------------
# Load observed and predicted data
# ------------------------------------------------------------------------------
Pred_data <- read_excel("Data/AllModel_HABPredictions.xlsx",
                        sheet = "Sheet1", range = "A1:D91") 
# ------------------------------------------------------------------------------


# ------------------------------------------------------------------------------
# Bias correction for 3D models
# ------------------------------------------------------------------------------
# Extract 3D model predictions
Pred_data_lim <- Pred_data[Pred_data$Model == 4, ] # LimnoTech model
Pred_data_uw  <- Pred_data[Pred_data$Model == 5, ] # Waterloo model

# Correction factor (slope)
lim_lm_Slp_slope <- mean(Pred_data_lim$obs) / mean(Pred_data_lim$pred_val) # LimnoTech model
uw_lm_Slp_slope  <- mean(Pred_data_uw$obs)  / mean(Pred_data_uw$pred_val) # Waterloo model

# Apply correction
Pred_data_BiasCor <- Pred_data
Pred_data_BiasCor$pred_val[Pred_data_BiasCor$Model == 4] <-
  Pred_data_BiasCor$pred_val[Pred_data_BiasCor$Model == 4] * lim_lm_Slp_slope
Pred_data_BiasCor$pred_val[Pred_data_BiasCor$Model == 5] <-
  Pred_data_BiasCor$pred_val[Pred_data_BiasCor$Model == 5] * uw_lm_Slp_slope



# ------------------------------------------------------------------------------
# Box-Cox transformation
# ------------------------------------------------------------------------------
# Create a separate data frame
Pred_data_BCBC <- Pred_data_BiasCor

# Box-Cox transformation of observed and predicted values
Pred_data_BCBC$obs      <- BC_trans(Pred_data_BCBC$obs,      lambda1, lambda2)
Pred_data_BCBC$pred_val <- BC_trans(Pred_data_BCBC$pred_val, lambda1, lambda2)
# ------------------------------------------------------------------------------


# ------------------------------------------------------------------------------
# Hierarchical Bayesian Model (STAN code)
# ------------------------------------------------------------------------------
stan.code = '
// Data for the model
data {
  int N;                                      // Number of total observations
  int N_mod;                                  // Number of models
  real t_y_obs [N];                           // vector of NOAA observations (transformed scale)
  real t_y_pred [N];                          // vector of prediction from seclected models (transformed scale)
  int <lower = 1, upper = N_mod> mod [N];     // model for each obs-pred pair 
}

// parameters of the model
parameters {
  real alpha0_raw [N_mod]; 
  
  real <lower = 0> mu_alpha0;
  real <lower = 0> sigma_alpha0;
}

 transformed parameters{
  real alpha0 [N_mod];
  
  for (i in 1:N_mod){
    // calculate alpha0
    alpha0[i] = mu_alpha0 + alpha0_raw[i]*sigma_alpha0;
  }
}

// model
model{
  for (i in 1:N){
    // Model number
    int aMod = mod[i];
    
    // Calculate the err. std. dev.
    real sd = alpha0[aMod]; 

    // Final model
    t_y_obs[i] ~ normal(t_y_pred[i], sd);
  }
  
  // priors
  alpha0_raw ~ normal(0,1);
  
  // alpha0 ~ normal(mu_alpha0, sigma_alpha0);
  
  // hyper-priors
  mu_alpha0 ~ normal(2,2);
  sigma_alpha0 ~ normal(2,2);
}

// Generated quantities
generated quantities {
  real alpha0_overall;
  
  // Hyperparameter
  alpha0_overall = normal_rng(mu_alpha0, sigma_alpha0);
  while (alpha0_overall <= 0)
    alpha0_overall = normal_rng(mu_alpha0, sigma_alpha0);
}
'
# ------------------------------------------------------------------------------



# ------------------------------------------------------------------------------
# HBM run
# ------------------------------------------------------------------------------

# Number of iterations
N_itr <- 10000

## Uncomment and run the codes, if HBM needs to be developed again. 
## Note: results might be slightly different from the author's results 
## presented in the associated journal article.

# # UW (Model 5) excluded: only 3 obs-pred pairs
# input_df <- Pred_data_BCBC[Pred_data_BCBC$Model %in% 1:4, ]
# data_inp <- list(
#   N        = nrow(input_df),
#   N_mod    = length(unique(input_df$Model)),
#   t_y_obs  = input_df$obs,
#   t_y_pred = input_df$pred_val,
#   mod      = input_df$Model
#  )

# # Start time for model run
# start.time <- Sys.time()
# 
# #run the model (data is the list of data sets. For other parameters, return to the function description)
# model_fit = stan(model_code = stan.code, data = data_inp, iter = N_itr, 
#              warmup=N_itr/2, thin= 1, chains=3,cores=3,
#              seed = 01032026,
#              control = list(adapt_delta =0.99,max_treedepth = 25)) 
# 
# # End time for model run
# End.time <- Sys.time()
# 
# # Time taken for model run
# Run_time <- End.time - start.time
# Run_time


## To reproduce author's work, continue with following codes
fit_file <- "Data/model_fit_HBM0402_STAN.rds"

# Load already run STAN model for reproducibility
model_fit <- readRDS(fit_file) # last saved on 5 May 2026

# Extract all posterior draws directly — avoids any row-name ambiguity
list_of_draws <- rstan::extract(model_fit)

# list_of_draws contains: alpha0 (matrix S×4), alpha0_overall (vector S)
# Build named draw list matching downstream expectations
S <- length(list_of_draws$alpha0_overall)

set.seed(123)
idx <- sample.int(S, 10000, replace = S < 10000)

dr <- list(
  `alpha0[1]`     = list_of_draws$alpha0[idx, 1],
  `alpha0[2]`     = list_of_draws$alpha0[idx, 2],
  `alpha0[3]`     = list_of_draws$alpha0[idx, 3],
  `alpha0[4]`     = list_of_draws$alpha0[idx, 4],
  `alpha0_overall`= list_of_draws$alpha0_overall[idx]
)

# Compute Rhat from the full Stan summary (row-name safe: search by pattern)
stan_sum  <- as.data.frame(summary(model_fit)$summary)
rhat_vals <- sapply(1:4, function(i) {
  rn <- grep(paste0("alpha0.*", i), rownames(stan_sum), value = TRUE)
  if (length(rn) == 0) NA else stan_sum[rn[1], "Rhat"]
})
rhat_overall <- {
  rn <- grep("alpha0_overall", rownames(stan_sum), value = TRUE)
  if (length(rn) == 0) NA else stan_sum[rn[1], "Rhat"]
}

# Summarize in a single data frame
sumfun <- function(v) c(mean(v), sd(v), quantile(v, 0.05), quantile(v, 0.95))
draw_mat <- sapply(dr, sumfun)   # 4 × 5 matrix
model_labels <- c("UM/NCSU", "Stanford", "NOAA", "LimnoTech", "Overall (hyper)")
post_summary <- data.frame(
  Model = model_labels,
  Mean  = draw_mat[1, ],
  SD    = draw_mat[2, ],
  p5    = draw_mat[3, ],
  p95   = draw_mat[4, ],
  Rhat  = c(rhat_vals, rhat_overall),
  row.names = NULL
)

# Scalars used downstream
alpha0   <- post_summary$Mean
alpha_mu <- post_summary$Mean
alpha_sd <- post_summary$SD
# ------------------------------------------------------------------------------



# ------------------------------------------------------------------------------
# Hydrologic uncertainty (HU)
# ------------------------------------------------------------------------------
# Exctract hydrologic uncertaity variance
um_var_hyd <- read_excel("Data/HydrologicUncertainty.xlsx", sheet = "UM_NCSU",
                         range = "C45", col_names = FALSE)[[1]]
sfd_var_hyd  <- read_excel("Data/HydrologicUncertainty.xlsx", sheet = "Stanford",
                           range = "C47", col_names = FALSE)[[1]]
noaa_var_hyd <- read_excel("Data/HydrologicUncertainty.xlsx", sheet = "NOAA",
                           range = "C45", col_names = FALSE)[[1]]
# ------------------------------------------------------------------------------



# ------------------------------------------------------------------------------
# Individual response curves development
# ------------------------------------------------------------------------------
# Predictive-error uncertainty (PEU) generator function
generate_PEU <- function(model.df, pred_col_t, sd_draws,
                         lambda1, lambda2, pert_min = 0.05, pert_max = 0.95,
                         tol = 1e-9, seed = 1592025) {
  n_pred  <- nrow(model.df)
  n_draws <- length(sd_draws)
  
  BxCx_PEU_sd_mat <- matrix(sd_draws, nrow = n_pred, ncol = n_draws, byrow = TRUE)
  BxCx_PEU_sd_mean <- rowMeans(BxCx_PEU_sd_mat, na.rm = TRUE)
  
  set.seed(seed)
  BxCx_PEU_err_mat <- matrix(
    rnorm(n_draws, mean = 0, sd = BxCx_PEU_sd_mat[1, ]),
    nrow = n_pred, ncol = n_draws, byrow = TRUE
  )
  
  t_pred_mean      <- model.df[[pred_col_t]]
  BxCx_PEU_pred_mat <- sweep(BxCx_PEU_err_mat, 1, t_pred_mean, FUN = "+")
  
  model.out <- model.df %>%
    mutate(
      BxCx_PEU_sd_mean = BxCx_PEU_sd_mean,
      t_Epred_p5     = matrixStats::rowQuantiles(BxCx_PEU_pred_mat, probs = pert_min, na.rm = TRUE, drop = TRUE),
      t_Epred_mean   = rowMeans(BxCx_PEU_pred_mat, na.rm = TRUE),
      t_Epred_median = matrixStats::rowMedians(BxCx_PEU_pred_mat, na.rm = TRUE),
      t_Epred_p95    = matrixStats::rowQuantiles(BxCx_PEU_pred_mat, probs = pert_max, na.rm = TRUE, drop = TRUE)
    )
  
  if (abs(lambda1) < tol) {
    PEU_pred_mat <- exp(BxCx_PEU_pred_mat) - lambda2
  } else {
    PEU_pred_mat <- (lambda1 * BxCx_PEU_pred_mat + 1)^(1 / lambda1) - lambda2
  }
  
  model.out <- model.out %>%
    mutate(
      Epred_p5     = matrixStats::rowQuantiles(PEU_pred_mat, probs = pert_min, na.rm = TRUE, drop = TRUE),
      Epred_mean   = rowMeans(PEU_pred_mat, na.rm = TRUE),
      Epred_median = matrixStats::rowMedians(PEU_pred_mat, na.rm = TRUE),
      Epred_p95    = matrixStats::rowQuantiles(PEU_pred_mat, probs = pert_max, na.rm = TRUE, drop = TRUE)
    )
  
  list(df = model.out,
       BxCx_PEU_sd_mat   = BxCx_PEU_sd_mat,
       BxCx_PEU_err_mat  = BxCx_PEU_err_mat,
       BxCx_PEU_pred_mat = BxCx_PEU_pred_mat,
       PEU_pred_mat      = PEU_pred_mat)
}


# Combined Predictive-error and hydrologic uncertianty (PEU + HU) generator function
generate_HU_PEU <- function(model.df, pred_col_t, sd_draws, hyd_var,
                            lambda1, lambda2, pert_min = 0.05, pert_max = 0.95,
                            tol = 1e-9, seed = 1592025) {
  n_pred  <- nrow(model.df)
  n_draws <- length(sd_draws)
  
  hyd_sd          <- sqrt(hyd_var)
  HU_PEU_sd_draws <- sqrt(sd_draws^2 + hyd_sd^2)
  
  BxCx_HU_PEU_sd_mat  <- matrix(HU_PEU_sd_draws, nrow = n_pred, ncol = n_draws, byrow = TRUE)
  BxCx_HU_PEU_sd_mean <- rowMeans(BxCx_HU_PEU_sd_mat, na.rm = TRUE)
  
  set.seed(seed)
  BxCx_HU_PEU_err_mat <- matrix(
    rnorm(n_draws, mean = 0, sd = BxCx_HU_PEU_sd_mat[1, ]),
    nrow = n_pred, ncol = n_draws, byrow = TRUE
  )
  
  t_pred_mean          <- model.df[[pred_col_t]]
  BxCx_HU_PEU_pred_mat <- sweep(BxCx_HU_PEU_err_mat, 1, t_pred_mean, FUN = "+")
  
  model.out <- model.df %>%
    mutate(
      BxCx_HU_PEU_sd_mean = BxCx_HU_PEU_sd_mean,
      t_Epred_p5     = matrixStats::rowQuantiles(BxCx_HU_PEU_pred_mat, probs = pert_min, na.rm = TRUE, drop = TRUE),
      t_Epred_mean   = rowMeans(BxCx_HU_PEU_pred_mat, na.rm = TRUE),
      t_Epred_median = matrixStats::rowMedians(BxCx_HU_PEU_pred_mat, na.rm = TRUE),
      t_Epred_p95    = matrixStats::rowQuantiles(BxCx_HU_PEU_pred_mat, probs = pert_max, na.rm = TRUE, drop = TRUE)
    )
  
  if (abs(lambda1) < tol) {
    HU_PEU_pred_mat <- exp(BxCx_HU_PEU_pred_mat) - lambda2
  } else {
    HU_PEU_pred_mat <- (lambda1 * BxCx_HU_PEU_pred_mat + 1)^(1 / lambda1) - lambda2
  }
  
  model.out <- model.out %>%
    mutate(
      Epred_p5     = matrixStats::rowQuantiles(HU_PEU_pred_mat, probs = pert_min, na.rm = TRUE, drop = TRUE),
      Epred_mean   = rowMeans(HU_PEU_pred_mat, na.rm = TRUE),
      Epred_median = matrixStats::rowMedians(HU_PEU_pred_mat, na.rm = TRUE),
      Epred_p95    = matrixStats::rowQuantiles(HU_PEU_pred_mat, probs = pert_max, na.rm = TRUE, drop = TRUE)
    )
  
  list(df = model.out, hyd_sd = hyd_sd,
       BxCx_HU_PEU_sd_mat   = BxCx_HU_PEU_sd_mat,
       BxCx_HU_PEU_err_mat  = BxCx_HU_PEU_err_mat,
       BxCx_HU_PEU_pred_mat = BxCx_HU_PEU_pred_mat,
       HU_PEU_pred_mat      = HU_PEU_pred_mat)
}

# Generate individual response curves
## UM/NCSU model
um.raw.df <- read_excel(
  "Data/UM_NCSU_RC.xlsx",
  sheet = "HAB_LongTerm_RC", range = "A2:G17")

um.df <- um.raw.df %>%
  rename(P_mult = "P load multiplier", mayDRP = "May DRP load",
         um_SprLd = "Model-specific spring P load*", um_LongLd = "Model-specific long P load*",
         um_mean = "mean", um_cyaI5 = "5th perc.", um_cyaI95 = "95th perc.") %>%
  select(P_mult, mayDRP, um_SprLd, um_LongLd, um_cyaI5, um_mean, um_cyaI95) %>%
  mutate(t_um_mean   = ((um_mean   + lambda2)^lambda1 - 1) / lambda1,
         t_um_cyaI5  = ((um_cyaI5  + lambda2)^lambda1 - 1) / lambda1,
         t_um_cyaI95 = ((um_cyaI95 + lambda2)^lambda1 - 1) / lambda1)

um_PEU    <- generate_PEU(um.df, "t_um_mean", dr$`alpha0[1]`,
                          lambda1, lambda2, pert_min, pert_max, tol)
um_HU_PEU <- generate_HU_PEU(um.df, "t_um_mean", dr$`alpha0[1]`, um_var_hyd,
                             lambda1, lambda2, pert_min, pert_max, tol)

PEU_um.df      <- um_PEU$df
HU_PEU_um.df   <- um_HU_PEU$df
BxCx_um.PEU.Vmat    <- um_PEU$BxCx_PEU_pred_mat
BxCx_um.HU_PEU.Vmat <- um_HU_PEU$BxCx_HU_PEU_pred_mat

## Stanford model
sfd.raw.df <- read_excel(
  "Data/Stanford_RC.xlsx",
  sheet = "HAB_LongTerm_RC", range = "A2:G17")

sfd.df <- sfd.raw.df %>%
  rename(P_mult = "P load multiplier", mayDRP = "May DRP load",
         sfd_SprLd = "Model-specific spring P load*", sfd_LongLd = "Model-specific long P load*",
         sfd_mean = "mean", sfd_cyaI5 = "5th perc.", sfd_cyaI95 = "95th perc.") %>%
  select(P_mult, mayDRP, sfd_SprLd, sfd_LongLd, sfd_cyaI5, sfd_mean, sfd_cyaI95) %>%
  mutate(t_sfd_mean   = ((sfd_mean   + lambda2)^lambda1 - 1) / lambda1,
         t_sfd_cyaI5  = ((sfd_cyaI5  + lambda2)^lambda1 - 1) / lambda1,
         t_sfd_cyaI95 = ((sfd_cyaI95 + lambda2)^lambda1 - 1) / lambda1)

sfd_PEU    <- generate_PEU(sfd.df, "t_sfd_mean", dr$`alpha0[2]`,
                           lambda1, lambda2, pert_min, pert_max, tol)
sfd_HU_PEU <- generate_HU_PEU(sfd.df, "t_sfd_mean", dr$`alpha0[2]`, sfd_var_hyd,
                              lambda1, lambda2, pert_min, pert_max, tol)

PEU_sfd.df      <- sfd_PEU$df
HU_PEU_sfd.df   <- sfd_HU_PEU$df
BxCx_sfd.PEU.Vmat    <- sfd_PEU$BxCx_PEU_pred_mat
BxCx_sfd.HU_PEU.Vmat <- sfd_HU_PEU$BxCx_HU_PEU_pred_mat

## NOAA model
noaa.raw.df <- read_excel(
  "Data/NOAA_RC.xlsx",
  sheet = "HAB_LongTerm_RC", range = "A2:G17")

noaa.df <- noaa.raw.df %>%
  rename(P_mult = "P load multiplier", marjulTBP = "Mar-Jul TBP load",
         noaa_SprLd = "Model-specific spring P load*", noaa_LongLd = "Model-specific long P load*",
         noaa_mean = "mean", noaa_cyaI5 = "5th perc.", noaa_cyaI95 = "95th perc.") %>%
  mutate(noaa_SprLd = noaa_SprLd / 5) %>%
  select(P_mult, marjulTBP, noaa_SprLd, noaa_LongLd, noaa_cyaI5, noaa_mean, noaa_cyaI95) %>%
  mutate(t_noaa_mean   = ((noaa_mean   + lambda2)^lambda1 - 1) / lambda1,
         t_noaa_cyaI5  = ((noaa_cyaI5  + lambda2)^lambda1 - 1) / lambda1,
         t_noaa_cyaI95 = ((noaa_cyaI95 + lambda2)^lambda1 - 1) / lambda1)

noaa_PEU    <- generate_PEU(noaa.df, "t_noaa_mean", dr$`alpha0[3]`,
                            lambda1, lambda2, pert_min, pert_max, tol)
noaa_HU_PEU <- generate_HU_PEU(noaa.df, "t_noaa_mean", dr$`alpha0[3]`, noaa_var_hyd,
                               lambda1, lambda2, pert_min, pert_max, tol)

PEU_noaa.df      <- noaa_PEU$df
HU_PEU_noaa.df   <- noaa_HU_PEU$df
BxCx_noaa.PEU.Vmat    <- noaa_PEU$BxCx_PEU_pred_mat
BxCx_noaa.HU_PEU.Vmat <- noaa_HU_PEU$BxCx_HU_PEU_pred_mat

## LimnoTech model
lim.raw.df <- read_excel(
  "Data/LimnoTech_RC.xlsx",
  sheet = "HAB_LongTerm_RC", range = "A2:G7")

lim.df <- lim.raw.df %>%
  rename(P_mult = "2019 P load multiplier", MayDRP = "May DRP load",
         lim_SprTPLd = "Model-specific Spring TP load*",
         lim_SprSRPLd = "Model-specific Spring SRP load*",
         lim_2019 = "2019", lim_2017 = "2017", lim_2016 = "2016") %>%
  mutate(lim_2016 = lim_2016 / 4800,
         lim_2017 = lim_2017 / 4800,
         lim_2019 = lim_2019 / 4800,
         lim_SprTBPLd = lim_SprSRPLd + 0.1 * (lim_SprTPLd - lim_SprSRPLd)) %>%
  select(P_mult, MayDRP, lim_SprTPLd, lim_SprSRPLd, lim_SprTBPLd,
         lim_2016, lim_2017, lim_2019) %>%
  mutate(lim_repRC = rowMeans(pick(lim_2016, lim_2017, lim_2019), na.rm = TRUE),
         lim_repRC_BiasCor = lim_repRC * lim_lm_Slp_slope) %>%
  mutate(t_lim_repRC = BC_trans(lim_repRC_BiasCor, lambda1, lambda2))

lim_PEU    <- generate_PEU(lim.df, "t_lim_repRC", dr$`alpha0[4]`,
                           lambda1, lambda2, pert_min, pert_max, tol)
lim_HU_PEU <- generate_HU_PEU(lim.df, "t_lim_repRC", dr$`alpha0[4]`, 0,
                              lambda1, lambda2, pert_min, pert_max, tol)

PEU_lim.df      <- lim_PEU$df
HU_PEU_lim.df   <- lim_HU_PEU$df
BxCx_lim.PEU.Vmat    <- lim_PEU$BxCx_PEU_pred_mat
BxCx_lim.HU_PEU.Vmat <- lim_HU_PEU$BxCx_HU_PEU_pred_mat

## Waterloo model
uw.raw.df <- read_excel(
  "Data/Waterloo_RC.xlsx",
  sheet = "HAB_LongTerm_RC", range = "A2:G8")

uw.df <- uw.raw.df %>%
  rename(P_mult = "2019 P load multiplier", MayDRP = "May SRP load",
         uw_SprTPLd = "Model-specific Spring TP load*",
         uw_SprSRPLd = "Model-specific Spring SRP load*",
         uw_2019 = "2019", uw_2017 = "2017", uw_2016 = "2016") %>%
  mutate(uw_SprTPLd  = uw_SprTPLd  / 5,
         uw_SprSRPLd = uw_SprSRPLd / 5,
         uw_SprTBPLd = uw_SprSRPLd + 0.1 * (uw_SprTPLd - uw_SprSRPLd)) %>%
  select(P_mult, MayDRP, uw_SprTPLd, uw_SprSRPLd, uw_SprTBPLd,
         uw_2016, uw_2017, uw_2019) %>%
  mutate(uw_repRC = rowMeans(pick(uw_2016, uw_2017, uw_2019), na.rm = TRUE),
         uw_repRC_BiasCor = uw_repRC * uw_lm_Slp_slope) %>%
  mutate(t_uw_repRC = BC_trans(uw_repRC_BiasCor, lambda1, lambda2))

uw_PEU    <- generate_PEU(uw.df, "t_uw_repRC", dr$alpha0_overall,
                          lambda1, lambda2, pert_min, pert_max, tol)
uw_HU_PEU <- generate_HU_PEU(uw.df, "t_uw_repRC", dr$alpha0_overall, 0,
                             lambda1, lambda2, pert_min, pert_max, tol)

PEU_uw.df      <- uw_PEU$df
HU_PEU_uw.df   <- uw_HU_PEU$df
BxCx_uw.PEU.Vmat    <- uw_PEU$BxCx_PEU_pred_mat
BxCx_uw.HU_PEU.Vmat <- uw_HU_PEU$BxCx_HU_PEU_pred_mat

# Add baseline loads for each model
## Model-specific baseline spring P loads (MT/mo), 2008-2024 averages
um.baseload   <- 82.45
sfd.baseload  <- 48.77
noaa.baseload <- 72.03
lim.baseload  <- 76.83
uw.baseload   <- 76.83

## Function to add baseline load
add_baseline_to_RC <- function(PEU_df, HU_PEU_df, load_col, base_load) {
  lin_interp <- function(y, x, xout)
    approx(x = x, y = y, xout = xout, rule = 2, ties = "ordered")$y
  
  add_baseline_one <- function(df) {
    interp_cols <- setdiff(names(df), load_col)
    interp_vals <- purrr::map_dbl(interp_cols,
                                  ~ lin_interp(df[[.x]], df[[load_col]], base_load))
    names(interp_vals) <- interp_cols
    new_row <- tibble::as_tibble(as.list(interp_vals)) %>%
      mutate(!!load_col := base_load, .before = 1) %>%
      dplyr::select(all_of(names(df)))
    bind_rows(df, new_row) %>%
      arrange(.data[[load_col]]) %>%
      mutate(Pct_change = (.data[[load_col]] / base_load - 1) * 100)
  }
  
  list(PEU_df_RC     = add_baseline_one(PEU_df),
       HU_PEU_df_RC  = add_baseline_one(HU_PEU_df))
}

um_RC   <- add_baseline_to_RC(PEU_um.df,   HU_PEU_um.df,   "um_SprLd",    um.baseload)
sfd_RC  <- add_baseline_to_RC(PEU_sfd.df,  HU_PEU_sfd.df,  "sfd_SprLd",   sfd.baseload)
# Drop noaa_LongLd before add_baseline_to_RC — it contains non-numeric values
# that cause approx() to fail on the interpolation loop
PEU_noaa.df    <- PEU_noaa.df    %>% dplyr::select(-any_of("noaa_LongLd"))
HU_PEU_noaa.df <- HU_PEU_noaa.df %>% dplyr::select(-any_of("noaa_LongLd"))
noaa_RC <- add_baseline_to_RC(PEU_noaa.df, HU_PEU_noaa.df, "noaa_SprLd",  noaa.baseload)
lim_RC  <- add_baseline_to_RC(PEU_lim.df,  HU_PEU_lim.df,  "lim_SprTBPLd", lim.baseload)
uw_RC   <- add_baseline_to_RC(PEU_uw.df,   HU_PEU_uw.df,   "uw_SprTBPLd",  uw.baseload)

PEU_um.df_RC   <- um_RC$PEU_df_RC;  HU_PEU_um.df_RC   <- um_RC$HU_PEU_df_RC
PEU_sfd.df_RC  <- sfd_RC$PEU_df_RC; HU_PEU_sfd.df_RC  <- sfd_RC$HU_PEU_df_RC
PEU_noaa.df_RC <- noaa_RC$PEU_df_RC; HU_PEU_noaa.df_RC <- noaa_RC$HU_PEU_df_RC
PEU_lim.df_RC  <- lim_RC$PEU_df_RC; HU_PEU_lim.df_RC  <- lim_RC$HU_PEU_df_RC
PEU_uw.df_RC   <- uw_RC$PEU_df_RC;  HU_PEU_uw.df_RC   <- uw_RC$HU_PEU_df_RC


# Scaling 3D models
## Calculate the scaling factors
t_um_baseCI   <- PEU_um.df_RC$t_Epred_median[abs(PEU_um.df_RC$Pct_change)   < 1e-6]
t_sfd_baseCI  <- PEU_sfd.df_RC$t_Epred_median[abs(PEU_sfd.df_RC$Pct_change)  < 1e-6]
t_noaa_baseCI <- PEU_noaa.df_RC$t_Epred_median[abs(PEU_noaa.df_RC$Pct_change) < 1e-6]
t_lim_baseCI  <- PEU_lim.df_RC$t_Epred_median[abs(PEU_lim.df_RC$Pct_change)  < 1e-6]
t_uw_baseCI   <- PEU_uw.df_RC$t_Epred_median[abs(PEU_uw.df_RC$Pct_change)   < 1e-6]

stat_mean_base   <- mean(c(t_um_baseCI, t_sfd_baseCI, t_noaa_baseCI))
t_scaling_fac_lim <- stat_mean_base / t_lim_baseCI
t_scaling_fac_uw  <- stat_mean_base / t_uw_baseCI

scaling_tbl <- data.frame(
  Model             = c("UM/NCSU", "Stanford", "NOAA", "LimnoTech", "UW"),
  BxCx_median_base  = round(c(t_um_baseCI, t_sfd_baseCI, t_noaa_baseCI,
                              t_lim_baseCI, t_uw_baseCI), 4),
  Scaling_factor    = round(c(1, 1, 1, t_scaling_fac_lim, t_scaling_fac_uw), 4),
  BxCx_median_after = round(c(t_um_baseCI, t_sfd_baseCI, t_noaa_baseCI,
                              t_lim_baseCI * t_scaling_fac_lim,
                              t_uw_baseCI  * t_scaling_fac_uw), 4)
)

## Apply scaling to 3D model
### Function to apply scaling
scale_row_means <- function(x, M, check = FALSE) {
  row_mu  <- rowMeans(x, na.rm = TRUE)
  shift   <- (M - 1) * row_mu
  x_new   <- sweep(x, 1, shift, FUN = "+")
  x_new
}

### Common percent-change axis and model info table
Pct_comm    <- seq(-60, 30, 5)
tot_samples <- 25000
include_models <- c("um", "sfd", "noaa", "lim", "uw")

model_info <- tibble::tibble(
  model      = c("um", "sfd", "noaa", "lim", "uw"),
  label      = c("UM/NCSU", "Stanford", "NOAA", "LimnoTech", "UW"),
  df_RC      = list(
    PEU_um.df_RC   %>% dplyr::filter(abs(Pct_change) > 1e-8),
    PEU_sfd.df_RC  %>% dplyr::filter(abs(Pct_change) > 1e-8),
    PEU_noaa.df_RC %>% dplyr::filter(abs(Pct_change) > 1e-8),
    PEU_lim.df_RC  %>% dplyr::filter(abs(Pct_change) > 1e-8),
    PEU_uw.df_RC   %>% dplyr::filter(abs(Pct_change) > 1e-8)
  ),
  BxCx_Vmat = list(
    BxCx_um.PEU.Vmat, BxCx_sfd.PEU.Vmat,
    BxCx_noaa.PEU.Vmat, BxCx_lim.PEU.Vmat, BxCx_uw.PEU.Vmat
  ),
  scaling_fac = c(1, 1, 1, t_scaling_fac_lim, t_scaling_fac_uw)
) %>% dplyr::filter(model %in% include_models)

### Function to interpolate draw matrices to common axis
interp_draw_mat <- function(df_RC, BxCx_Vmat, xout, model_tag) {
  if (nrow(df_RC) != nrow(BxCx_Vmat))
    stop(paste0("Row mismatch for ", model_tag))
  tmp_df <- cbind(Pct_change = df_RC$Pct_change, as.data.frame(BxCx_Vmat))
  tmp_df <- tmp_df[order(tmp_df$Pct_change), ]
  interp_vals <- sapply(names(tmp_df)[-1], function(col)
    approx(x = tmp_df$Pct_change, y = tmp_df[[col]], xout = xout, rule = 1)$y)
  colnames(interp_vals) <- paste0("V", seq_len(ncol(interp_vals)), "_", model_tag)
  interp_vals
}

model_info <- model_info %>%
  dplyr::mutate(
    Vmat_comm = purrr::pmap(list(df_RC, BxCx_Vmat, model),
                            ~ interp_draw_mat(..1, ..2, Pct_comm, ..3))
  )

### Inverse-variance weights
sd_mat <- do.call(cbind,
                  purrr::map(model_info$Vmat_comm,
                             ~ matrixStats::rowSds(.x, na.rm = TRUE)))
colnames(sd_mat) <- model_info$model

var_mat     <- sd_mat^2
inv_var_mat <- 1 / var_mat
wts_mat     <- inv_var_mat / rowSums(inv_var_mat, na.rm = TRUE)

N_raw <- wts_mat * tot_samples
N_int <- floor(N_raw)
rem   <- N_raw - N_int
def   <- tot_samples - rowSums(N_int)
N_samples_mat <- N_int
for (i in seq_len(nrow(N_samples_mat))) {
  if (def[i] > 0) {
    idx <- order(rem[i, ], decreasing = TRUE)[seq_len(def[i])]
    N_samples_mat[i, idx] <- N_samples_mat[i, idx] + 1
  }
}

wts_tbl <- data.frame(
  Model      = c("UM/NCSU", "Stanford", "NOAA", "LimnoTech", "UW"),
  Avg_weight = round(colMeans(wts_mat) * 100, 2),
  Avg_N      = round(colMeans(N_samples_mat))
)

### Scale 3D draws means
model_info <- model_info %>%
  dplyr::mutate(
    Vmat_sampling = purrr::map2(Vmat_comm, scaling_fac,
                                ~ scale_row_means(.x, M = .y))
  )
# ------------------------------------------------------------------------------



# ------------------------------------------------------------------------------
# Ensemble response curve development
# ------------------------------------------------------------------------------

# Ensemble PEU draws (weighted sampling)
set.seed(1592025)
mods <- model_info$Vmat_sampling
names(mods) <- model_info$model
R <- length(Pct_comm)

BxCx_ens.PEU.Vmat <- matrix(NA_real_, nrow = R, ncol = tot_samples)

for (i in seq_len(R)) {
  row_draws <- numeric(0)
  for (nm in names(mods)) {
    mat  <- mods[[nm]]
    n_i  <- N_samples_mat[i, nm]
    if (n_i > 0) {
      nc  <- ncol(mat)
      idx <- sample.int(nc, size = n_i, replace = n_i > nc)
      row_draws <- c(row_draws, mat[i, idx])
    }
  }
  BxCx_ens.PEU.Vmat[i, ] <- row_draws
}

# Add HU
hyd_sd_ens <- sqrt(mean(c(um_var_hyd, sfd_var_hyd, noaa_var_hyd)))

set.seed(1592025)
HU_err_mat <- matrix(
  rnorm(length(BxCx_ens.PEU.Vmat), mean = 0, sd = hyd_sd_ens),
  nrow = nrow(BxCx_ens.PEU.Vmat), ncol = ncol(BxCx_ens.PEU.Vmat)
)
BxCx_ens.HU_PEU.Vmat <- BxCx_ens.PEU.Vmat + HU_err_mat

# HU vs PEU variance summary
peu_row_sd_mean <- mean(matrixStats::rowSds(BxCx_ens.PEU.Vmat, na.rm = TRUE))
hu_peu_row_sd_mean <- mean(matrixStats::rowSds(BxCx_ens.HU_PEU.Vmat, na.rm = TRUE))

unc_tbl <- data.frame(
  Source    = c("Hydrologic uncertainty (HU)", "PEU only (avg. across models)",
                "Combined HU + PEU (ensemble)"),
  Variance  = round(c(hyd_sd_ens^2, peu_row_sd_mean^2, hu_peu_row_sd_mean^2), 4),
  SD        = round(c(hyd_sd_ens,   peu_row_sd_mean,   hu_peu_row_sd_mean),   4)
)

# Back-transform ensemble draws
min_valid_t <- -1 / lambda1 + tol

BxCx_ens.PEU.Vmat_valid    <- pmax(BxCx_ens.PEU.Vmat,    min_valid_t)
BxCx_ens.HU_PEU.Vmat_valid <- pmax(BxCx_ens.HU_PEU.Vmat, min_valid_t)

ens.PEU.Vmat    <- Back_BC_trans(BxCx_ens.PEU.Vmat_valid,    lambda1, lambda2)
ens.HU_PEU.Vmat <- Back_BC_trans(BxCx_ens.HU_PEU.Vmat_valid, lambda1, lambda2)

## Ensure min value is 0
ens.PEU.Vmat    <- pmax(ens.PEU.Vmat,    0)
ens.HU_PEU.Vmat <- pmax(ens.HU_PEU.Vmat, 0)

# Summarize ensemble response curve 
PEU_ens.df_RC <- tibble::tibble(Pct_change = Pct_comm) %>%
  dplyr::mutate(
    t_Epred_median = matrixStats::rowMedians(BxCx_ens.PEU.Vmat, na.rm = TRUE),
    t_Epred_p5     = matrixStats::rowQuantiles(BxCx_ens.PEU.Vmat, probs = pert_min, na.rm = TRUE),
    t_Epred_p95    = matrixStats::rowQuantiles(BxCx_ens.PEU.Vmat, probs = pert_max, na.rm = TRUE),
    Epred_mean     = rowMeans(ens.PEU.Vmat, na.rm = TRUE),
    Epred_median   = matrixStats::rowMedians(ens.PEU.Vmat, na.rm = TRUE),
    Epred_p5       = matrixStats::rowQuantiles(ens.PEU.Vmat, probs = pert_min, na.rm = TRUE),
    Epred_p95      = matrixStats::rowQuantiles(ens.PEU.Vmat, probs = pert_max, na.rm = TRUE)
  )

HU_PEU_ens.df_RC <- tibble::tibble(Pct_change = Pct_comm) %>%
  dplyr::mutate(
    Epred_mean   = rowMeans(ens.HU_PEU.Vmat, na.rm = TRUE),
    Epred_median = matrixStats::rowMedians(ens.HU_PEU.Vmat, na.rm = TRUE),
    Epred_p5     = matrixStats::rowQuantiles(ens.HU_PEU.Vmat, probs = pert_min, na.rm = TRUE),
    Epred_p95    = matrixStats::rowQuantiles(ens.HU_PEU.Vmat, probs = pert_max, na.rm = TRUE)
  )

# ------------------------------------------------------------------------------



# ------------------------------------------------------------------------------
# Target load to achieve mild HABs
# ------------------------------------------------------------------------------
# Interpolate to fine grid
HAB_target <- 2.9
xgrid <- seq(-60, 30, by = 1)

interp_df <- function(df, x = "Pct_change", xout = xgrid, rule = 1) {
  okx     <- is.finite(df[[x]])
  df      <- df[okx, , drop = FALSE]
  num_cols <- setdiff(names(df)[sapply(df, is.numeric)], x)
  out     <- data.frame(Pct_change = xout)
  for (nm in num_cols) {
    ok <- is.finite(df[[nm]]) & is.finite(df[[x]])
    out[[nm]] <- approx(x = df[[x]][ok], y = df[[nm]][ok], xout = xout, rule = rule)$y
  }
  out
}

PEU_ens.df_RC_interp    <- interp_df(PEU_ens.df_RC)
HU_PEU_ens.df_RC_interp <- interp_df(HU_PEU_ens.df_RC)

# Percent load change where ensemble median = HAB target
target_pct <- approx(
  x    = PEU_ens.df_RC_interp$Epred_median,
  y    = PEU_ens.df_RC_interp$Pct_change,
  xout = HAB_target, rule = 1
)$y

# Ensemble plot
ggplot(PEU_ens.df_RC_interp, aes(x = Pct_change)) +
  # Outer (wider) ribbon: HU + PEU — light blue
  geom_ribbon(data = HU_PEU_ens.df_RC_interp,
              aes(ymin = pmax(Epred_p5, 0), ymax = Epred_p95),
              fill = "#A8C8E8", alpha = 0.6) +
  # Inner (narrower) ribbon: PEU only — medium blue
  geom_ribbon(aes(ymin = pmax(Epred_p5, 0), ymax = Epred_p95),
              fill = "#4A90C4", alpha = 0.5) +
  geom_line(aes(y = Epred_median), color = "black", linewidth = 1) +
  geom_hline(yintercept = HAB_target, color = "#D55E00", linetype = "dashed", linewidth = 0.8) +
  geom_vline(xintercept = target_pct,    color = "#D55E00", linetype = "dashed", linewidth = 0.8) +
  annotate("text", x = target_pct + 1.5, y = 0.5,
           label = paste0(round(target_pct, 1), "%"), hjust = 0, size = 3.5, color = "#D55E00") +
  annotate("text", x = -58, y = HAB_target + 0.5,
           label = paste0("Target CyI = ", HAB_target), hjust = 0, size = 3.5, color = "#D55E00") +
  scale_x_continuous(limits = c(-60, 30), breaks = seq(-60, 30, 15),
                     labels = function(x) paste0(x, "%")) +
  coord_cartesian(ylim = c(0, 30)) +
  labs(x = "% change relative to 2008–2024 avg. spring P load",
       y = "Predicted CyI",
       title = "Diagnostic: Ensemble RC with HAB management target",
       subtitle = "Light blue = HU + PEU (outer); medium blue = PEU only (inner)") +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank())
# ------------------------------------------------------------------------------
