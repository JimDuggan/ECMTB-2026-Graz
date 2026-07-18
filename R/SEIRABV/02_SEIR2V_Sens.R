library(purrr)
library(mirai)
library(dplyr)
library(ggplot2)
library(glue)


source("R/SEIRABV/01_SEIR2V_Model.R")

# Setup sensitivity sweep
NSIMS <- 10000
sim_seir2v_args <- list(
  Net_Population_Coverage_arg_01=runif(NSIMS,0.2,0.8),
  Production_Setup_Responsiveness_arg_02=runif(NSIMS,0.01,0.05)
)

cat("Start sensitivity...",format(Sys.time(), "%a %b %d %X %Y"),"\n")
daemons(4,output = TRUE)
daemons(10,output = TRUE)

# Run simulations in parallel
sens <- pmap(sim_seir2v_args,in_parallel(~{
  out_sim <- run_seir2v_model(Net_Population_Coverage = ..1,
                              Production_Setup_Responsiveness = ..2)
  out_sim
},run_seir2v_model=run_seir2v_model,
seir2v_model=seir2v_model))

daemons(0)

cat(format(Sys.time(), "%a %b %d %X %Y"),"\n")

# Add a column for the run number
sens <- map2(1:NSIMS,sens,\(x,y)mutate(y,Run=x) |> select(Run,everything()))



full_sims <- bind_rows(sens)

rm("sens")

p2 <- ggplot(full_sims,aes(x=time,y=S_00_04,colour=Run,group=Run))+
  geom_line()+scale_colour_gradientn(colours=rainbow(10))

final_sim <- filter(full_sims,time==max(time))


saveRDS(final_sim,"R/SEIRABV/final_sim.rds")



