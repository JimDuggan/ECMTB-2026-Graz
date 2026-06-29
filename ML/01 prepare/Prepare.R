library(readr)
library(stringr)
library(dplyr)
library(tidyr)
library(purrr)

# Target stella output file
s_file     <- c("models/SensitivityRunCSV.csv")



organise_as_wide <- function(f0){
  f1 <- read_csv(f0)
  st_1 <- separate_wider_delim(f1, 
                               Days,delim = ":", 
                               names = c("Run", "Variable")) %>%
    mutate(Run=str_replace_all(Run,'\"',"")) %>%
    mutate(Variable=trimws(str_replace_all(Variable,'\"',""))) %>%
    mutate(Variable=str_replace_all(Variable,"-","_")) %>%
    mutate(Variable=str_replace_all(Variable,"\\+","_Plus")) %>%
    mutate(Variable=str_remove_all(Variable," ")) %>%
    mutate(Run=str_replace_all(Run,"=","")) %>%
    mutate(Run=as.integer(str_extract(Run, "(\\d)+"))) %>%
    rename(Value=`200`) %>%
    arrange(Run)
  
  st_wide <- st_1 %>%
    pivot_wider(id_cols=Run,
                names_from = Variable,
                values_from = Value) %>%
    select(Run,everything())
  
  st_wide
}


sens_data_1 <- organise_as_wide(s_file)
# Organise the data format and tidy up column names
sens_data_2 <- sens_data_1 %>%
               mutate(UseCasesFlag=as.logical(UseCasesFlag),
                      Vaccinate00_14=as.logical(Vaccinate00_14),
                      Vaccinate15_44=as.logical(Vaccinate15_44),
                      Vaccinate45_65P=as.logical(Vaccinate45_65P),
                      MobilityReduction00_14=as.logical(MobilityReduction00_14),
                      MobilityReduction15_44=as.logical(MobilityReduction15_44),
                      MobilityReduction45_65P=as.logical(MobilityReduction45_65P))



write_csv(sens_data_2,"ML/datasets/SM_Sensitivity_Input.csv")




             




