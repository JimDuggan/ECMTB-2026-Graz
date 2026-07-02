library(deSolve)
library(dplyr)
library(ggplot2)

seirabv_model <- function(time, stocks, auxs){
  with(as.list(c(stocks, auxs)),{ 
    #convert the arrayed elements of stocks vector to a matrix
  
    NUM_COHORTS=6
    NUM_ASTOCKS=6
    
    C_Base <- matrix(c(3.7188,  2.3128,  1.0762,  4.3065, 1.2111, 0.3342,
                       1.0786, 12.6809,  2.0301,  3.7771, 1.7636, 0.6416, 
                       0.2516,  1.0178,  1.0178,  2.8280, 2.8068, 0.6041,
                       1.1234,  2.21129, 3.1553,  7.4643, 4.3252, 1.3626,
                       0.2190,  0.6838,  2.1706,  2.9979, 4.8966, 1.5060,
                       0.0743,  0.3057,  0.5741,  1.1607, 1.8509, 2.4783),
                            nrow=6,ncol=6,byrow=TRUE)
    
    # Transmission coefficient
    U_Base <- c(A_00_04=0.147,   A_05_14=0.0509, A_15_29=0.109,
                A_30_44=0.0442,   A_45_64=0.0693,   A_65P=0.191)

    U <- U_Base * Susceptibility_Multiplier
    
    # Hospitalisations
    H_Base <- c(A_00_04=0.05,   A_05_14=0.01, A_15_29=0.05,
                A_30_44=0.15,   A_45_64=0.30,   A_65P=0.50)
    H <- H_Base * Hospitalisation_Multiplier
    
    N <- c(auxs["N_00_04"],auxs["N_05_14"],auxs["N_15_29"],
           auxs["N_30_44"],auxs["N_45_64"],auxs["N_65P"])
    
    # browser()

    # Per_Capita_C_Base <- C_Base/N
    # Column division 
    Per_Capita_C_Base <- sweep(C_Base, MARGIN = 2, STATS = N, FUN = "/")
    
    names_rows <- c("A_00_04","A_05_14","A_15_29",
                    "A_30_44","A_45_64","A_65P")
    names_cols <- c("S","Sv","E","I","R","Rh")
    
    
    arrayed_states <- stocks[1:(NUM_COHORTS*NUM_ASTOCKS)]
    one_d_stocks <- stocks[(NUM_COHORTS*NUM_ASTOCKS+1):length(stocks)]
    
    alphas <- c(Alpha_00_04,Alpha_05_14,Alpha_15_29,
                Alpha_30_44,Alpha_45_64,Alpha_65P)
    
    names(alphas) <- names_rows
    
    # browser()
    
    a_states<-matrix(arrayed_states,
                     nrow=NUM_COHORTS,
                     ncol=NUM_ASTOCKS,
                     dimnames = list(names_rows,names_cols))
    
    Checksum=sum(a_states)
  
    # beta_matrix = U * Per_Capita_C_Base
    # lambda_base <- beta_matrix %*% a_states[,"I"]
    # names(lambda_base) <- names_rows
    
    Lambda_Intermediate <- Per_Capita_C_Base*a_states[,"I"]
    Lambda_Stella <- U*apply(Lambda_Intermediate,MARGIN = 1,sum)
    
    # if (time == 100)
    #   browser()

    # behavioural loop calculations
    Incidence <- sum(a_states[,"E"]/2) * Reporting_Fraction
    Error     <-  Incidence - Reported_Incidence
    dRepI_dt    <- Error * Case_Reporting_Responsiveness
    
    Hospitalisations <- sum(a_states[,"I"]/2 * H)
    Error_RH         <-  Hospitalisations - Reported_Hospitalisations
    dRepH_dt         <- Error_RH * Hospitalisation_Reporting_Responsiveness
    
    if (Use_Cases_Flag == 1) 
      Cases_Signal <- Reported_Incidence 
    else
      Cases_Signal <- Reported_Hospitalisations
    
    Possible_Behavioural_Effects <- 1/(1+0.5*Cases_Signal)^alphas
    names(Possible_Behavioural_Effects) <- names_rows
    
    Mobility_Flags <- c(Mobility_Reduction_Flag_00_04,
                        Mobility_Reduction_Flag_05_14,
                        Mobility_Reduction_Flag_15_29,
                        Mobility_Reduction_Flag_30_44,
                        Mobility_Reduction_Flag_45_64,
                        Mobility_Reduction_Flag_65P)
    names(Mobility_Flags) <- names_rows
    
    Behavioural_Impact <- ifelse(Mobility_Flags == 1,  
                                 Possible_Behavioural_Effects,
                                 1)
    

    lambda <- Behavioural_Impact * Lambda_Stella
    names(lambda) <- names_rows
    
    
    # transmission model flow calculations     
    dSv_dt  <- c(0,0,0,0,0,0)
    names(dSv_dt) <- names_rows
    
    dS_dt   <-  -lambda * a_states[,"S"]
    names(dS_dt) <- names_rows
    
    dE_dt   <- lambda * a_states[,"S"] - a_states[,"E"]/2.0
    names(dE_dt) <- names_rows
    
    dI_dt   <- a_states[,"E"]/2.0 - a_states[,"I"]/2.0
    names(dI_dt) <- names_rows
    
    dR_dt   <- (1 - H)*a_states[,"I"]/2.0 
    names(dR_dt) <- names_rows
    
    dRh_dt  <- H * a_states[,"I"]/2.0 
    names(dRh_dt) <- names_rows
    
    # browser()

    return (list(c(dS_dt,dSv_dt,dE_dt,dI_dt,dR_dt,dRh_dt,
                   dRepI_dt,dRepH_dt),
                   N,
                   Checksum=Checksum,
                   Lambda=lambda,
                   Alphas=alphas,
                   PB_Effects=Possible_Behavioural_Effects,
                   Behavioural_Impact=Behavioural_Impact,
                   MP_Mobility_Flags=Mobility_Flags,
                   MP_Susceptibility_Multiplier=Susceptibility_Multiplier,
                   MP_Hospitalisation_Multiplier=Hospitalisation_Multiplier,
                   MP_Reporting_Fraction=Reporting_Fraction,
                   MP_Case_Reporting_Responsiveness=Case_Reporting_Responsiveness,
                   MP_Hospitalisation_Reporting_Responsiveness=Hospitalisation_Reporting_Responsiveness,
                   MP_Use_Cases_Flag=Use_Cases_Flag
                 ))
  })
}

# It's useful to wrap the call to ode with a function
run_seirabv_model<- function(start=0, 
                             finish=200,
                             step=1/8,
                             Mobility_Reduction_Flag_00_14=1,
                             Mobility_Reduction_Flag_15_44=1,
                             Mobility_Reduction_Flag_45_65P=1
                           ){

  # The age cohort sizes
  N <- c(N_00_04=42600,  N_05_14=91350,  N_15_29=182200,
         N_30_44=163300, N_45_64=235600, N_65P=191700) 
    
  # The arrayed susceptible stocks
  S <- c(S_00_04=N[[1]]-1, S_05_14=N[[2]]-1, S_15_29=N[[3]]-1,
         S_30_44=N[[4]]-1, S_45_64=N[[5]]-1, S_65P=N[[6]]-1) 
  
  # The arrayed vaccinated stocks
  Sv <- c(Sv_00_04=0, Sv_05_14=0, Sv_15_29=0,
          Sv_30_44=0, Sv_45_64=0, Sv_65P=0)
  
  # The arrayed exposed stocks
  E  <- c(E_00_04=0, E_05_14=0, E_15_29=0,
          E_30_44=0, E_45_64=0, E_65P=0)
  
  # The arrayed infected stocks
  I  <- c(I_00_04=1, I_05_14=1, I_15_29=1,
          I_30_44=1, I_45_64=1, I_65P=1)
  
  # The arrayed recovered stocks
  R  <- c(R_00_04=0, R_05_14=0, R_15_29=0,
          R_30_44=0, R_45_64=0, R_65P=0)
  
  # The arrayed recovered hospital stocks
  Rh  <- c(Rh_00_04=0, Rh_05_14=0, Rh_15_29=0,
          Rh_30_44=0, Rh_45_64=0, Rh_65P=0)
  
  # Now add the 1-dimensional stocks
  one_d_stocks <- c(Reported_Incidence=0,
                    Reported_Hospitalisations=0) 
  

  
  all_stocks <- c(S,
                  Sv,
                  E,
                  I,
                  R,
                  Rh,
                  one_d_stocks)
  

  simtime <- seq(start, finish, step)

  # initialise vector of auxiliaries
  auxs    <- c(N_00_04=N[["N_00_04"]],
               N_05_14=N[["N_05_14"]],
               N_15_29=N[["N_15_29"]],
               N_30_44=N[["N_30_44"]],
               N_45_64=N[["N_45_64"]],
               N_65P=N[["N_65P"]],
               Susceptibility_Multiplier=1.0,
               Hospitalisation_Multiplier=1.0,
               Reporting_Fraction=0.7,
               Case_Reporting_Responsiveness=0.5,
               Hospitalisation_Reporting_Responsiveness=0.1,
               Use_Cases_Flag=1,
               Alpha_00_04=0.0403,
               Alpha_05_14=0.0403,
               Alpha_15_29=0.05,
               Alpha_30_44=0.0403,
               Alpha_45_64=0.05888,
               Alpha_65P=0.0906,
               Mobility_Reduction_Flag_00_04=Mobility_Reduction_Flag_00_14,
               Mobility_Reduction_Flag_05_14=Mobility_Reduction_Flag_00_14,
               Mobility_Reduction_Flag_15_29=Mobility_Reduction_Flag_15_44,
               Mobility_Reduction_Flag_30_44=Mobility_Reduction_Flag_15_44,
               Mobility_Reduction_Flag_45_64=Mobility_Reduction_Flag_45_65P,
               Mobility_Reduction_Flag_65P=Mobility_Reduction_Flag_45_65P
               )
  
  
  sim <-data.frame(deSolve::ode(y=all_stocks, 
                                times  = simtime, 
                                func   = seirabv_model, 
                                parms  = auxs, 
                                method = "euler"))
  
  dplyr::as_tibble(sim)
}

# One single run, default values
sim <- run_seirabv_model(finish = 400)

