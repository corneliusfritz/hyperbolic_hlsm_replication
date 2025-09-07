library(hyperspace)
library(parallel)
data_test <- readRDS(file = "results/data_test.RDS")
data_train <- readRDS(file = "results/data_train.RDS")
people_information_cut <- readRDS(file = "results/people_information_cut.RDS")
res_hyperbolic <- readRDS(file = "results/res_hyperbolic_robust_final.RDS")
res_euclidean <- readRDS(file = "results/res_euclidean_robust_final.RDS")

cl <- makeCluster(100)

sim_hyperedges_hyperbolic <- simulate(object = res_hyperbolic,
                                 probability_shuffle = 0.3,
                                 MCMC_burnin = 0, 
                                 seed = 1234,
                                 nsim = 100, 
                                 enumerate_percentage = 0.01,
                                 cluster = cl)  

sim_hyperedges_euclidean <- simulate(object = res_euclidean,
                                 probability_shuffle = 0.3,
                                 MCMC_burnin = 0, 
                                 seed = 1234,
                                 nsim = 100, 
                                 enumerate_percentage = 0.01,
                                 cluster = cl)  


stopCluster(cl)

saveRDS(sim_hyperedges_euclidean, 
        file = "results/sim_hyperedges_euclidean.RDS")

saveRDS(sim_hyperedges_hyperbolic, 
        file = "results/sim_hyperedges_hyperbolic.RDS")



