library(ggpubr)
library(data.table)
library(hyperspace)
library(ggrepel)

hyperedges_test <- readRDS(file = "results/hyperedges_test.RDS")
hyperedges_train <- readRDS(file = "results/hyperedges_train.RDS")
people_information_cut <- readRDS(file = "results/people_information_cut.RDS")
observed_hyperedges <- readRDS(file = "results/observed_hyperedges.RDS")
n_actors <- length(unique(unlist(observed_hyperedges)))

sample_control_robustness <- function(x,n_actors, hyperedges_test, hyperedges_train, possible_sizes, p){
  # Start with different embeddings
  seed <- x
  embeddings <- generate_positions_around_center(n = n_actors,seed = seed*4,
                                                 radius = 0.1,
                                                 euclidean = F)

  data_train <- sample_control_stratified(observed_hyperedges = hyperedges_train,
                                          n_control = 40, possible_sizes = possible_sizes,
                                          n_tries = 100, n_actors = n_actors, seed = seed,
                                          nosample = hyperedges_test)
  res_hyperbolic <- estimation_hhlsm(embeddings = embeddings,
                                     data_train = data_train,
                                     separate_sparsity = T,
                                     estimate_sparsity = T,sparsity = 1e-4,
                                     p =p,tol = 10^(-5), max_it =100,
                                     beta = 1, weights_train = data_train$weight,
                                     prob = 1,
                                     strat_outcome = TRUE,strat_size = TRUE,
                                     post = FALSE,save_positions = FALSE, eval_llh = TRUE,
                                     euclidean = F,
                                     exhaustive = F, verbose = 3)


  return(res_hyperbolic)

}

parallel::clusterCall(cl, function(x) library(hyperspace))

res <- parLapply(cl,fun = sample_control_robustness, X = 1:length(cl), n_actors = n_actors,
          hyperedges_test = hyperedges_test,hyperedges_train = hyperedges_train, 
          possible_sizes =possible_sizes, p = p )
res <- lapply(res, function(x) x[names(x) != "arguments"])


saveRDS(res,
        file = "results/res_sensitivity.RDS")


