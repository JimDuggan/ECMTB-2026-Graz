library(tidyverse)
library(tidymodels)
library(vip)
library(ggplot2)
library(glue)

# Overall process acknowledgment: https://stackoverflow.com/questions/60368047/tidymodels-ranger-with-cross-validation


# Read the simulation data and generate subset
sim_data <- read_csv("ML/datasets/SM_Sensitivity_Input.csv") %>%
             select(-Run)


# Create training and testing datasets
sim_split <- initial_split(sim_data)
sim_train <- training(sim_split)
sim_test  <- testing(sim_split)

# Create the model object
rf_model <- rand_forest(mtry=tune(),
                        trees=tune(),
                        min_n = tune()) %>%
              set_engine("ranger",importance="impurity") %>%
              set_mode("regression")

rf_model %>% translate()

# Set the workflow
rf_wkfl <- workflow() %>%
            add_formula(HAttackRate ~ .) %>%
            add_model(rf_model)

# Choose hyperparameter grid
rf_grid <- grid_space_filling(mtry(range=c(1,20)),
                              trees(range=c(500,1000)),
                              min_n(range=c(2,10)),
                              size=10)

# Setup crossfold validation method
cv_fold <- vfold_cv(sim_train,10)

# Choose metrics
rf_mets <- metric_set(rmse)

# Tune mode based on hyperparameter samples
rf_fit <- tune_grid(rf_wkfl,
                    resamples = cv_fold,
                    grid=rf_grid,
                    metrics=rf_mets,
                    control=control_grid(verbose = TRUE))

saveRDS(list(FIT=rf_fit,
             WORK=rf_wkfl),
        "ML/03 model/tuned_sm.rds")
