library(deSolve)
library(dplyr)
library(ggplot2)

seirabv_model <- function(time, stocks, auxs){
  with(as.list(c(stocks, auxs)),{ 
    #convert the stocks vector to a matrix
    
    NUM_COHORTS=6
    NUM_ASTOCKS=7
    
    C_Base <- matrix(c(3.7188,  2.3128,  1.0762,  4.3065, 1.2111, 0.3342,
                       1.0786, 12.6809,  2.0301,  3.7771, 1.7636, 0.6416, 
                       0.2516,  1.0178,  1.0178,  2.8280, 2.8068, 0.6041,
                       1.1234,  2.21129, 3.1553,  7.4643, 4.3252, 1.3626,
                       0.2190,  0.6838,  2.1706,  2.9979, 4.8966, 1.5060,
                       0.0743,  0.3057,  0.5741,  1.1607, 1.8509, 2.4783),
                            nrow=6,ncol=6,byrow=TRUE)
    
    # Transmission coefficient
    U_Base <- c(A_00_04=1.0,   A_05_14=0.612, A_15_29=0.0712,
                A_30_44=0.697, A_45_64=1.1,   A_65P=2.07)

    U <- U_Base * U_BASE_15_29
    U["A_15_29"] <- U_BASE_15_29
    
    # Hospitalisations
    H_Base <- c(A_00_04=0.7,   A_05_14=0.2, A_15_29=1.0,
                A_30_44=1.6, A_45_64=2.5,   A_65P=5)
    H <- H_Base * H_BASE_15_29
    H["A_15_29"] <- H_BASE_15_29
    
    Per_Capita_C_Base <- C_Base/N
    
    names_rows <- c("A_00_04","A_05_14","A_15_29",
                    "A_30_44","A_45_64","A_65P")
    names_cols <- c("S","Sv","E","I","R","Rh","CI")
    
    
    arrayed_states <- stocks[1:(NUM_COHORTS*NUM_ASTOCKS)]
    
    a_states<-matrix(arrayed_states,
                     nrow=NUM_COHORTS,
                     ncol=NUM_ASTOCKS,
                     dimnames = list(names_rows,names_cols))
    
    
    beta_matrix = U * Per_Capita_C_Base
    lambda <- beta_matrix %*% a_states[,"I"]
    

    
    dSv_dt  <- c(0,0,0,0,0,0)
    dS_dt   <-  -lambda * a_states[,"S"]
    dE_dt   <- lambda * a_states[,"S"] - a_states[,"E"]/2
    dI_dt   <- a_states[,"E"]/2 - a_states[,"I"]/2
    dR_dt   <- a_states[,"I"]/2 * 1 - H
    dRh_dt  <- a_states[,"I"]/2 * H
    dCI_dt  <- a_states[,"E"]/2

    # browser()

    return (list(c(dS_dt,dSv_dt,dE_dt,dI_dt,dR_dt,dRh_dt,dCI_dt)))
  })
}

# It's useful to wrap the call to ode with a function
run_seirabv_model<- function(start=0, 
                             finish=200,
                             step=1/8
                           ){

  # The age cohort sizes
  N <- c(N_00_04=42600,  N_05_14=91350,  N_15_29=182200,
         N_30_44=163300, N_45_64=235600, N_65P=191700) 
    
  # The susceptible stocks
  S <- c(S_00_04=N[[1]]-1, S_05_14=N[[2]]-1, S_15_29=N[[3]]-1,
         S_30_44=N[[4]]-1, S_45_64=N[[5]]-1, S_65P=N[[6]]-1) 
  
  # The vaccinated stocks
  Sv <- c(Sv_00_04=0, Sv_05_14=0, Sv_15_29=0,
          Sv_30_44=0, Sv_45_64=0, Sv_65P=0)
  
  # The exposed stocks
  E  <- c(E_00_04=0, E_05_14=0, E_15_29=0,
          E_30_44=0, E_45_64=0, E_65P=0)
  
  # The infected stocks
  I  <- c(I_00_04=1, I_05_14=1, I_15_29=1,
          I_30_44=1, I_45_64=1, I_65P=1)
  
  # The recovered stocks
  R  <- c(R_00_04=0, R_05_14=0, R_15_29=0,
          R_30_44=0, R_45_64=0, R_65P=0)
  
  # The recovered hospital stocks
  Rh  <- c(Rh_00_04=0, Rh_05_14=0, Rh_15_29=0,
          Rh_30_44=0, Rh_45_64=0, Rh_65P=0)
  
  # The cumulative infected stocks
  CI  <- c(CI_00_04=0, CI_05_14=0, CI_15_29=0,
           CI_30_44=0, CI_45_64=0, CI_65P=0)

  
  stocks <- c(S,
              Sv,
              E,
              I,
              R,
              Rh,
              CI)
  

  simtime <- seq(start, finish, step)

  
  # initialise vector of auxiliaries
  auxs    <- c(N=N,
               U_BASE_15_29=0.0712,
               H_BASE_15_29=0.05)
  
  
  sim <-data.frame(deSolve::ode(y=stocks, 
                                times  = simtime, 
                                func   = seirabv_model, 
                                parms  = auxs, 
                                method = "euler"))
  
  dplyr::as_tibble(sim)
}

# One single run, default values
sim <- run_seirabv_model()

