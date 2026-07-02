library(tidyverse)
library(tidymodels)
library(vip)
library(ggplot2)
library(glue)
library(ranger)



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

# predict for training set and test set
predict_tr <- sim_train %>%
  select(HAttackRate) %>%
  bind_cols(predict(rf_tuned,sim_train)) %>%
  mutate(DS=as_factor("Training"))

predict_ts <- sim_test %>%
  select(HAttackRate) %>%
  bind_cols(predict(rf_tuned,sim_test)) %>%
  mutate(DS=as_factor("Test"))

# Merge datasets
all_data <- predict_tr %>%
  bind_rows(predict_ts)

# Display actual vs predicted
ggplot(all_data,aes(y=HAttackRate,x=.pred,colour=DS))+geom_point()+
  geom_abline(slope=1,intercept=0)+
  expand_limits(x = 0, y = 0)+
  xlab("Compartmental Model Output")+ylab("Predicted Compartmental Model Output")

