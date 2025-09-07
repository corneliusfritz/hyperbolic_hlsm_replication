library(data.table)
library(hyperspace)


data_test <- readRDS(file = "results/data_test.RDS")
data_train <- readRDS(file = "results/data_train.RDS")
people_information_cut <- readRDS(file = "results/people_information_cut.RDS")
observed_hyperedges <- readRDS(file = "results/observed_hyperedges.RDS")
n_actors <- length(unique(unlist(observed_hyperedges)))
p <- -20
cl <- parallel::makeCluster(100, outfile = "")

embedings_fun <- function(seed, n_actors){
  embeddings <- generate_positions_around_center(n = n_actors,seed = seed*4,
                                                 radius = 0.1,
                                                 euclidean = F)
  return(embeddings)
}



res_hyperbolic <- estimation_hhlsm_robust(cl = cl, embeddings_function = embedings_fun,
                        n_restarts = 100,
                        data_train = data_train,separate_sparsity = T,
                        estimate_sparsity = T,sparsity = 1e-4,
                        p =p,tol = 10^(-5), max_it =100,
                        beta = 1, weights_train = data_train$weight,
                        prob = 1,
                        strat_outcome = TRUE,strat_size = TRUE,
                        post = FALSE,save_positions = FALSE, eval_llh = TRUE,
                        euclidean = F,
                        exhaustive = F, verbose = 2)


saveRDS(res_hyperbolic,
        file = "results/res_hyperbolic_robust_final.RDS")

embedings_fun <- function(seed, n_actors){
  embeddings <- generate_positions_around_center(n = n_actors,seed = seed*4,
                                                 radius = 0.1,
                                                 euclidean = T)
  return(embeddings)
}

res_euclidean <- estimation_hhlsm_robust(cl = cl, embeddings_function = embedings_fun,
                                                  n_restarts = 100,
                                                  data_train = data_train,separate_sparsity = T,
                                                  estimate_sparsity = T,sparsity = 1e-4,
                                                  p =p,tol = 10^(-5), max_it =100,
                                                  beta = 1, weights_train = data_train$weight,
                                                  prob = 1,
                                                  strat_outcome = TRUE,strat_size = TRUE,
                                                  post = FALSE,save_positions = FALSE, eval_llh = TRUE,
                                                  euclidean = T, verbose = 2,
                                                  exhaustive = F)

saveRDS(res_euclidean, 
        file = "results/res_euclidean_robust_final.RDS")

p <- -25
embedings_fun <- function(seed, n_actors){
  embeddings <- generate_positions_around_center(n = n_actors,seed = seed*4,
                                                 radius = 0.1,
                                                 euclidean = F)
  return(embeddings)
}


res_hyperbolic <- estimation_hhlsm_robust(cl = cl, embeddings_function = embedings_fun,
                                          n_restarts = 100,
                                          data_train = data_train,separate_sparsity = T,
                                          estimate_sparsity = T,sparsity = 1e-4,
                                          p =p,tol = 10^(-5), max_it =100,
                                          beta = 1, weights_train = data_train$weight,
                                          prob = 1,
                                          strat_outcome = TRUE,strat_size = TRUE,
                                          post = FALSE,save_positions = FALSE, eval_llh = TRUE,
                                          euclidean = F, 
                                          exhaustive = F, verbose = 2)

saveRDS(res_hyperbolic, file = "results/res_hyperbolic_robust_final_sens.RDS")
parallel::stopCluster(cl)

