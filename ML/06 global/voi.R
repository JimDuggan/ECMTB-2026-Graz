library(tidyverse)
library(tidymodels)
library(vip)
library(ggplot2)
library(ranger)
library(DALEXtra)
library(ggpubr)



# Read the simulation data and generate subset
sim_data <- read_csv("ML/datasets/SM_Sensitivity_Input.csv") %>%
  select(-c(Run))


sim_split <- initial_split(sim_data)
sim_train <- training(sim_split)
sim_test  <- testing(sim_split)

tune_info <- readRDS("ML/03 model/tuned_sm.rds")


rf_fit <- tune_info$FIT
rf_wkfl <- tune_info$WORK

collect_metrics(rf_fit)
show_best(rf_fit,metric="rmse")
select_best(rf_fit,metric="rmse")
autoplot(rf_fit,metric="rmse")

# Fit according the the best hyperparams
rf_tuned <- rf_wkfl %>%
  finalize_workflow(select_best(rf_fit,metric="rmse")) %>%
  fit(data=sim_train)


explainer_rf <- explain_tidymodels(rf_tuned,
                                   data=sim_test[,-1],
                                   y=sim_test$HAttackRate,
                                   label="random forest",
                                   verbose = FALSE)

vip_rf <- model_parts(explainer_rf,loss_function = loss_root_mean_square)

plot(vip_rf)



