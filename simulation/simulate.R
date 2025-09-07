library(hyperspace)
library(data.table)
library(parallel)
library(ggpubr)
source("simulation/helper.R")
roh <- 0.5
gamma <- 3
# true_embedings <- generate_positions(n = 100,roh = roh,gamma = gamma,
#                                      seed = k + seed)
# 
# plot(L_to_P(true_embedings))


possible_sizes <- c(2,3,4)
booster_sizes <- c(1,1,1)

beta <- 1
# sparsity <-  c(1, 0.1,0.001)
sparsity <- c(1, 0.001,0.00001)

p <-  - 20
n_control <- c(1,1)
set.seed(13)
euclidean <- FALSE
n_actors <- 1000
cl <- parallel::makeCluster(100, outfile = "output.txt")
parallel::clusterCall(cl, function() library(hyperspace))
times <- length(cl)

results_repetition <- parallel::parLapply(cl,X = 1:times,
                                          fun = check_control,
                                          booster_sizes= booster_sizes,
                                          n_actors = n_actors,
                                          enumerate_percentage = 0.1,
                                          possible_sizes = possible_sizes,
                                          beta = beta, n_control_grid = c(1,5,10, 15, 20),
                                          sparsity = sparsity,MCMC_burnin = 0, 
                                          p = p, euclidean = euclidean,
                                          max_it = 100,roh = roh,
                                          gamma = gamma)
saveRDS(results_repetition, paste0("../results/no_mcmc_results_control_more_",n_actors,".RDS"))

n_actors_grid <- seq(100, 1000, by = 100)
for(n_actors in n_actors_grid){
  results_repetition <- parallel::parLapply(cl,X = 1:times,
                                            fun = check_control,
                                            booster_sizes= booster_sizes,
                                            n_actors = n_actors,
                                            enumerate_percentage = 0.05,
                                            possible_sizes = possible_sizes,
                                            beta = beta, n_control_grid = c(10),
                                            sparsity = sparsity, 
                                            p = p, euclidean = euclidean,
                                            max_it = 100,roh = roh, MCMC_burnin = 0, 
                                            gamma = gamma)
  saveRDS(results_repetition, paste0("../results/no_mcmc_results_units_",n_actors,".RDS"))
}


parallel::stopCluster(cl)

if (file.exists("output.txt")) {
  file.remove("output.txt")
}
