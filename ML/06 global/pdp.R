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

set.seed(2000)


vars_categ <- c("UseCasesFlag",
              "VaccinateFlags_A00_04",
              "VaccinateFlags_A05_14",
              "VaccinateFlags_A15_29",
              "VaccinateFlags_A30_44",
              "VaccinateFlags_A45_64",
              "VaccinateFlags_A65_Plus",
              "MobilityReduction00_04",
              "MobilityReduction05_14",
              "MobilityReduction15_29",
              "MobilityReduction30_44",
              "MobilityReduction45_64",
              "MobilityReduction65P"
              )

rf_pdp_categ <- model_profile(explainer_rf,
                              N=10000,
                              variables=vars_categ)

rf_pdp_categ_tbl <- as_tibble(rf_pdp_categ$agr_profiles)


ggplot(rf_pdp_categ_tbl, aes(x=`_yhat_`, y=`_vname_`,fill=`_x_`))+
  geom_col(position="dodge")+xlab("Hospital Attack Rate")+ylab("Flag Variable")+
  labs(fill="Parameter Activated")

vars_contin <- sim_test %>%
                 select_if(is.numeric) %>%
                 select(-HAttackRate) %>%
                 names()

rf_pdp_pars <- model_profile(explainer_rf,
                            N=10000,
                            variables=vars_contin)




ggplot(rf_pdp_pars$agr_profiles,aes(x=`_x_`,y=`_yhat_`))+
  geom_line()+facet_wrap(~`_vname_`,scales="free")+
  ylab("Model Payoff")+xlab("Model Parameter")
  

