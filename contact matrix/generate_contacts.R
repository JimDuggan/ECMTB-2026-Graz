library(readr)
library(dplyr)
library(tidyr)
library(socialmixr)
library(stringr)


get_nl_summary <- function(scale_div=1){
  nl <- read.csv2("data/Age composition in the Nederlands 2026 (estimate).csv") %>%
    as_tibble()
  
  nl1 <- nl %>%
    mutate(Men = as.integer(str_replace_all(Men," ","")),
           Women = as.integer(str_replace_all(Women," ","")),
           Age= as.integer(str_extract(Age, "(\\d)+")))
  
  nl2 <- nl1 %>%
    mutate(Total=Men+Women) %>%
    select(Age, Total) %>%
    mutate(Cohort=cut(Age, breaks = c(-1, 9, 19, 29, 39,49,59,69,79,89,110), 
                      labels = c("0-9","10-19","20-29","30-39",
                                 "40-49","50-59","60-69","70-79","80-89",
                                 "90-105"))) %>%
    separate(Cohort,into = c("From","To"),remove = FALSE) %>%
    mutate(From=as.integer(From),
           To=as.integer(To),
           lower.age.limit=From)
  
  nl2 <- nl1 %>%
    mutate(Total=Men+Women) %>%
    select(Age, Total) %>%
    mutate(Cohort=cut(Age, breaks = c(-1, 4, 14, 30, 44,64,105), 
                      labels = c("0-4","5-14","15-29","30-44",
                                 "45-64","65-105"))) %>%
    separate(Cohort,into = c("From","To"),remove = FALSE) %>%
    mutate(From=as.integer(From),
           To=as.integer(To),
           lower.age.limit=From)
  
  
  nl_summ <- nl2 %>% 
     group_by(Cohort) %>%
     summarise(Total=sum(Total)/scale_div,
               lower.age.limit=first(lower.age.limit)) %>%
     rename(age=Cohort,population=Total)
  
  nl_summ
  
}

generate_contacts <- function(population){
  
  population$population <- population$population
  cm <- contact_matrix(polymod, 
                       age_limits = c(0, 5, 15, 30,45,65), 
                       countries = "Netherlands",
                       survey.pop = population, 
                       symmetric = TRUE)
  
  # Check is m(i,j) * N(i) = m(j,i) * N(j)
  # cat("Check 1 =",cm$matrix[1,4]*cm$demography$population[1],"\n")
  # cat("Check 2 =",cm$matrix[4,1]*cm$demography$population[4],"\n")
  # 

  round(cm$matrix,4)
  
}

pop <- get_nl_summary(20)

con <- generate_contacts(pop)


NGM <- con * 2 * 0.1

