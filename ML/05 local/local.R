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
                                   data=sim_train[,-1],
                                   y=sim_train$PAYOFF,
                                   label="random forest",
                                   verbose = FALSE)

set.seed(2026)

sim_train %>% arrange(desc(PAYOFF)) -> sim_train_desc

shap_duplex <- predict_parts(explainer = explainer_rf,
                             new_observation = sim_train_desc[1,],
                             type = "shap",
                             B = 20)

shap_duplex_highest_payoff <- shap_duplex
p1 <- plot(shap_duplex_highest_payoff)+ggtitle("Highest Payoff Sensitivity Run")

shap_duplex_lowest_payoff <- predict_parts(explainer = explainer_rf,
                             new_observation = sim_train_desc[nrow(sim_train_desc),],
                             type = "shap",
                             B = 20)

p2 <- plot(shap_duplex_lowest_payoff)+ggtitle("Lowest Payoff Sensitivity Run (1 sample)")

saveRDS(list(highest=shap_duplex_highest_payoff,
             lowest=shap_duplex_lowest_payoff),
        "EMA/PH/05 local/shap_results.rds")

p3 <- ggarrange(p1, p2, ncol = 1, nrow = 2)




  
