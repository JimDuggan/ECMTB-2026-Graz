library(readr)
library(dplyr)
library(ggplot2)
library(tidyr)

source("ML/02 explore/get_pair_wise.R")


sens_data_ml <- read_csv("ML/datasets/SM_Sensitivity_Input.csv") 



pars_con <- sens_data_ml %>%
              select_if(is.numeric) %>%
              select(-Run)



p <- get_pair_wise(pars_con,"Plots")

pars_con_names <- names(pars_con)

pars_cat <- sens_data_ml %>%
              select(HAttackRate,!matches(pars_con_names)) %>%
              pivot_longer(-c(Run,HAttackRate),names_to = "Sim_Flag", values_to="Value")

ggplot(pars_cat,aes(x=Sim_Flag,y=HAttackRate,colour=Value))+geom_boxplot()

