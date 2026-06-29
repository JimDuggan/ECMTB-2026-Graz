library(tidyverse)
library(tidymodels)
library(vip)
library(ggplot2)
library(glue)
library(ranger)
library(DALEXtra)


# Read the simulation data and generate subset
sim_data <- read_csv("EMA/SIR/datasets/SIR_Sensitivity_Input.csv") %>%
  select(-c(Run))

sim_split <- initial_split(sim_data)
sim_train <- training(sim_split)
sim_test  <- testing(sim_split)

tune_info <- readRDS("EMA/SIR/03 model/tuned_sir.rds")


rf_fit <- tune_info$FIT
rf_wkfl <- tune_info$WORK

collect_metrics(rf_fit)
show_best(rf_fit,metric="rmse")


# Fit according the the best hyperparams
rf_tuned <- rf_wkfl %>%
  finalize_workflow(select_best(rf_fit,metric="rmse")) %>%
  fit(data=sim_train)


explainer_rf <- explain(rf_tuned,
                        data=sim_train,
                        y=sim_train$AttackRate,
                        label="random forest")


sim_train %>% arrange(desc(AttackRate)) -> sim_train_desc

ob_high <- sim_train_desc[1,]
ob_low  <-  sim_train_desc[nrow(sim_train_desc),]

# CP Code
tm_highest_payoff <- predict_profile(explainer = explainer_rf,
                                     new_observation = ob_high)

plot(tm_highest_payoff,variables= names(sim_data)[-1])

tm_lowest_payoff <- predict_profile(explainer = explainer_rf,
                                  new_observation = ob_low)

plot(tm_lowest_payoff,variables= names(sim_data)[-1])


# The two observations in one analysis

tm_compare <- predict_profile(explainer = explainer_rf,
                              new_observation = rbind(ob_high,ob_low))

plot(tm_compare,color="_ids_",variables= names(sim_data)[-1])+
  scale_color_manual(name="Simulation Run",breaks=1:2,values=c("red","blue"),labels=c("High","Low"))
