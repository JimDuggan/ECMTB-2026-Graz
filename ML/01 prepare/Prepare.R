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
    mutate(Variable=str_replace_all(Variable,"\\[","_")) %>%
    mutate(Variable=str_replace_all(Variable,"\\]","")) %>%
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
                      VaccinateFlags_A00_04=as.logical(VaccinateFlags_A00_04),
                      VaccinateFlags_A05_14=as.logical(VaccinateFlags_A05_14),
                      VaccinateFlags_A15_29=as.logical(VaccinateFlags_A15_29),
                      VaccinateFlags_A30_44=as.logical(VaccinateFlags_A30_44 ),
                      VaccinateFlags_A45_64=as.logical(VaccinateFlags_A45_64),
                      VaccinateFlags_A65_Plus =as.logical(VaccinateFlags_A65_Plus),
                      MobilityReduction00_04=as.logical(MobilityReduction00_04),
                      MobilityReduction05_14=as.logical(MobilityReduction05_14),
                      MobilityReduction15_29=as.logical(MobilityReduction15_29),
                      MobilityReduction30_44=as.logical(MobilityReduction30_44),
                      MobilityReduction45_64=as.logical(MobilityReduction45_64),
                      MobilityReduction65P=as.logical(MobilityReduction65P))



write_csv(sens_data_2,"ML/datasets/SM_Sensitivity_Input.csv")



             




