check_control <- function(x, n_actors, true_embedings= NULL, possible_sizes,booster_sizes = NULL, 
                          n_control_grid, densities = NULL, beta, sparsity, p, euclidean,MCMC_burnin = 10000,
                          max_it = 30, n_control, roh = 3,gamma = 10, enumerate_percentage = 0.2){
  cat("Starting with:",x,'\n')
  if(is.null(true_embedings)){
    true_embedings <- generate_positions(n = n_actors,roh = roh,gamma = gamma,seed = x)  
  }
  if(is.null(booster_sizes)){
    booster_sizes <- rep(1, length(possible_sizes))
  }
  class(true_embedings) <- "hyper_embedding"
  
  includes_zero <- TRUE
  tries <- 1
  while(includes_zero){
    obs_hyperedges <- simulate(object = true_embedings,approx = "Poisson",
                                     n_times_approx = 2000, 
                                     nsim = 1, n_actors_approx = 40,
                                     possible_sizes = possible_sizes,
                                     densities =densities, 
                                     sparsity = sparsity,
                                     probability_shuffle = 0.5,
                                     MCMC_burnin = MCMC_burnin, 
                                     beta = 1, seed = x*n_actors+tries,
                                     p = p, euclidean = euclidean, 
                                     enumerate_percentage = enumerate_percentage)  
    
    includes_zero <- obs_hyperedges$includes_zero
    obs_hyperedges <- obs_hyperedges$obs_hyperedges
    tries <- tries + 1
  }
  
  embeddings <-  generate_positions_around_center(n = n_actors,radius = 0.6,seed = x*n_actors*23)
  res <- vector("list", length(n_control_grid))
  k <- 1
  for(n_control in n_control_grid){
    now <- Sys.time()
    
    cat("Starting with:",x,' and sample\n')
    
    
    data_train <- sample_control_stratified(observed_hyperedges = obs_hyperedges,
                                            n_control = n_control*booster_sizes,
                                            possible_sizes = possible_sizes,
                                            n_tries = 100, n_actors = n_actors,
                                            seed = 1234*n_control)
    
    
    
    res_hyperbolic <- estimation_hhlsm(embeddings = embeddings,
                                       data_train = data_train,
                                       weights_train = data_train$weight,
                                       separate_sparsity = T,
                                       estimate_sparsity = T,sparsity = 0.001,
                                       lrs = scheduler(from = 0.0001,
                                                       to = 1,by = 100,
                                                       maximum_function = function(x) 1),
                                       p =p,tol = 0.000000000000001,
                                       max_it =max_it,lp_it = 1, seed = 123,
                                       beta = 1,
                                       prob = 1,
                                       strat_outcome = TRUE,strat_size = TRUE,
                                       post = FALSE,save_positions = TRUE,
                                       eval_llh = TRUE,
                                       offset = 0.001, euclidean = FALSE,
                                       verbose = 3,
                                       exhaustive = F)
    used_time <- Sys.time() - now
    prob_hyperedges_true <- get_prob_hyperedges(data_train$actors_per_hyperedge,
                                                true_embedings,
                                                p = p,
                                                beta = beta,
                                                sparsity = sparsity,
                                                euclidean = FALSE)
    
    prob_hyperedges_cc <- get_prob_hyperedges(data_train$actors_per_hyperedge,
                                              res_hyperbolic$embeddings,
                                              p = p,
                                              beta = beta,
                                              sparsity = res_hyperbolic$sparsity,
                                              euclidean = FALSE)
    
    
    
    llh <- get_llh_hhlsm(data_train, prob = prob_hyperedges_true, weights = data_train$weight)
    llh_cc <- get_llh_hhlsm(data_train, prob = prob_hyperedges_cc, weights = data_train$weight)
    res[[k]] <-  list(n_control = n_control, 
                      time_needed = used_time, 
                      llh = llh,
                      llh_cc = llh_cc,
                      res_normal_embeddings = res_hyperbolic$embeddings,
                      res_normal_sparsity = res_hyperbolic$sparsity,
                      res_normal_llh = res_hyperbolic$llh)
    k <- k + 1
  }
  
  cat("Done with:",x,'\n')
  
  return(list(res_per_controls = res,
              true_embedings = true_embedings, 
              booster_sizes = booster_sizes))
  
}


check_cc <- function(x, n_actors, possible_sizes, target_means = NULL, beta, sparsity, p, euclidean,
                     max_it_sampled = 30, max_it_full = 10, n_control, roh = 3,gamma = 10){
  true_embedings <- generate_positions(n = n_actors,roh = roh,gamma = gamma,seed = x)
  
  
  if(is.null(target_means)){
    data <- generate_hhlsm_cases(positions = true_embedings,
                                 possible_sizes = possible_sizes, seed = x*n_actors,
                                 p = p, sparsity = sparsity, euclidean = euclidean,
                                 return_full = TRUE)  
  } else {
    obs_hyperedges <- list()
    for(i in 1:length(possible_sizes)){
      
      obs_hyperedges[[i]] <- sample_cases(N = n_actors,k = possible_sizes[i], 
                                          positions = true_embedings,
                                          p = p,
                                          beta = beta,
                                          euclidean = euclidean,
                                          target_size = rpois(n = 1, choose(n_actors, possible_sizes[i])*target_means[i]),
                                          seed =  x*n_actors*possible_sizes[i])
    }
    obs_hyperedges <- unlist(obs_hyperedges, recursive = FALSE)
  }
  # browser()
  
  
  data_train <- sample_control_stratified(observed_hyperedges = obs_hyperedges,
                                          n_control = n_control,
                                          possible_sizes = possible_sizes,
                                          n_tries = 100, n_actors = n_actors,
                                          seed = 1234)
  
  embeddings <-  generate_positions_around_center(n = n_actors,radius = 0.6,seed = x*n_actors*3124)
  res_hyperbolic_halfweight <- estimation_hhlsm(embeddings = embeddings,
                                                data_train = data_train,
                                                weights_train = data_train$weight,
                                                weights_position = rep(1, length(data_train$weight)),
                                                separate_sparsity = T,
                                                estimate_sparsity = T,sparsity = 0.001,
                                                lrs = scheduler(from = 0.0001,
                                                                to = 1,by = 100,
                                                                maximum_function = function(x) 1),
                                                p =p,tol = 0.000000000000001,
                                                max_it =max_it_sampled,lp_it = 1, seed = 123,
                                                beta = 1,
                                                prob = 1,
                                                strat_outcome = TRUE,strat_size = TRUE,
                                                post = FALSE,save_positions = TRUE, eval_llh = TRUE,
                                                offset = 0.001, euclidean = FALSE,
                                                verbose = 1,
                                                exhaustive = F)
  
  embeddings <-  generate_positions_around_center(n = n_actors,radius = 0.6,seed = x*n_actors*23)
  
  res_hyperbolic <- estimation_hhlsm(embeddings = embeddings,
                                     data_train = data_train,
                                     weights_train = data_train$weight,
                                     separate_sparsity = T,
                                     estimate_sparsity = T,sparsity = 0.001,
                                     lrs = scheduler(from = 0.0001,
                                                     to = 1,by = 100,
                                                     maximum_function = function(x) 1),
                                     p =p,tol = 0.000000000000001,
                                     max_it =max_it_sampled,lp_it = 1, seed = 123,
                                     beta = 1,
                                     prob = 1,
                                     strat_outcome = TRUE,strat_size = TRUE,
                                     post = FALSE,save_positions = TRUE,
                                     eval_llh = TRUE,
                                     offset = 0.001, euclidean = FALSE,
                                     verbose = 1,
                                     exhaustive = F)
  
  no_weight <- rep(1, length(data_train$weight))
  embeddings <-  generate_positions_around_center(n = n_actors,radius = 0.6,seed = x*n_actors*32)
  res_hyperbolic_noweight <- estimation_hhlsm(embeddings = embeddings,
                                              data_train = data_train,
                                              weights_train = no_weight,
                                              separate_sparsity = T,
                                              estimate_sparsity = T,sparsity = 0.001,
                                              lrs = scheduler(from = 0.0001,
                                                              to = 1,by = 100,
                                                              maximum_function = function(x) 1),
                                              p =p,tol = 0.000000000000001,
                                              max_it =max_it_sampled,lp_it = 1, seed = 123,
                                              beta = 1,
                                              prob = 1,
                                              strat_outcome = TRUE,strat_size = TRUE,
                                              post = FALSE,save_positions = TRUE, eval_llh = TRUE,
                                              offset = 0.001, euclidean = FALSE,
                                              verbose = 1,
                                              exhaustive = F)
  
  
  if(is.null(target_means)){
    hyperedge_per_actor <- get_hyperedge_per_actor(actors_per_hyperedge = data$hyperedges,
                                                   n_actors = n_actors)
    res_full <- list(hyperedge_per_actor = hyperedge_per_actor,
                     outcome = data$outcome,
                     actors_per_hyperedge = data$hyperedges)
    
    embeddings <-  generate_positions_around_center(n = n_actors,radius = 0.6,seed = x*n_actors*2312)
    
    res_hyperbolic_full <- estimation_hhlsm(embeddings = embeddings,
                                            data_train = res_full,
                                            separate_sparsity = T,
                                            estimate_sparsity = T,sparsity = 0.001,
                                            lrs = scheduler(from = 0.0001,
                                                            to = 1,by = 100,
                                                            maximum_function = function(x) 1),
                                            p =p,tol = 0.000000000000001,
                                            max_it =max_it_full,lp_it = 1, seed = 123,
                                            beta = 1,
                                            prob = 1,
                                            strat_outcome = TRUE,strat_size = TRUE,
                                            post = FALSE,save_positions = TRUE, eval_llh = TRUE,
                                            offset = 0.001, euclidean = FALSE, verbose = 1,
                                            exhaustive = F)
    
    sub_sample <- sample(length(data$outcome), length(data_train$weight), replace = FALSE)
    hyperedge_per_actor <- get_hyperedge_per_actor(actors_per_hyperedge = data$hyperedges[sub_sample],
                                                   n_actors = n_actors)
    res_full_subsample <- list(hyperedge_per_actor = hyperedge_per_actor,
                               outcome = data$outcome[sub_sample],
                               actors_per_hyperedge = data$hyperedges[sub_sample])
    
    random_weight <- rep(length(data$outcome)/ length(data_train$weight), length(data_train$weight))
    
    embeddings <-  generate_positions_around_center(n = n_actors,radius = 0.6,seed = x*n_actors*3213)
    
    
    res_hyperbolic_subsample <- estimation_hhlsm(embeddings = embeddings,
                                                 data_train = res_full_subsample,
                                                 weights_train = random_weight,
                                                 separate_sparsity = T,
                                                 estimate_sparsity = T,sparsity = 0.001,
                                                 lrs = scheduler(from = 0.0001,
                                                                 to = 1,by = 100,
                                                                 maximum_function = function(x) 1),
                                                 p =p,tol = 0.000000000000001,
                                                 max_it =max_it_sampled,lp_it = 1, seed = 123,
                                                 beta = 1,
                                                 prob = 1,
                                                 strat_outcome = TRUE,strat_size = TRUE,
                                                 post = FALSE,save_positions = TRUE, eval_llh = TRUE,
                                                 offset = 0.001, euclidean = FALSE,
                                                 verbose = 1,
                                                 exhaustive = F)
    
    
    prob_hyperedges_true <- get_prob_hyperedges(res_full$actors_per_hyperedge,
                                                true_embedings,
                                                p = p,
                                                beta = beta,
                                                sparsity = sparsity,
                                                euclidean = FALSE)
    
    prob_hyperedges_cc <- get_prob_hyperedges(res_full$actors_per_hyperedge,
                                              res_hyperbolic$embeddings,
                                              p = p,
                                              beta = beta,
                                              sparsity = res_hyperbolic$sparsity,
                                              euclidean = FALSE)
    prob_hyperedges_halfweight <- get_prob_hyperedges(res_full$actors_per_hyperedge,
                                                      res_hyperbolic_halfweight$embeddings,
                                                      p = p,
                                                      beta = beta,
                                                      sparsity = res_hyperbolic_halfweight$sparsity,
                                                      euclidean = FALSE)
    
    
    
    
    prob_hyperedges_noweight <- get_prob_hyperedges(res_full$actors_per_hyperedge,
                                                    res_hyperbolic_noweight$embeddings,
                                                    p = p,
                                                    beta = beta,
                                                    sparsity = res_hyperbolic_noweight$sparsity,
                                                    euclidean = FALSE)
    
    prob_hyperedges_subsample <- get_prob_hyperedges(res_full$actors_per_hyperedge,
                                                     res_hyperbolic_subsample$embeddings,
                                                     p = p,
                                                     beta = beta,
                                                     sparsity = res_hyperbolic_subsample$sparsity,
                                                     euclidean = FALSE)
    
    
    prob_hyperedges_full <- get_prob_hyperedges(res_full$actors_per_hyperedge,
                                                res_hyperbolic_full$embeddings,
                                                p = p,
                                                beta = beta,
                                                sparsity = res_hyperbolic_full$sparsity,
                                                euclidean = FALSE)
    
    
    
    llh <- get_llh_hhlsm(res_full, prob = prob_hyperedges_true)
    llh_cc <- get_llh_hhlsm(res_full, prob = prob_hyperedges_cc)
    llh_halfweight <- get_llh_hhlsm(res_full, prob = prob_hyperedges_halfweight)
    llh_subsample <- get_llh_hhlsm(res_full, prob = prob_hyperedges_subsample)
    llh_noweight <- get_llh_hhlsm(res_full, prob = prob_hyperedges_noweight)
    llh_full <- get_llh_hhlsm(res_full, prob = prob_hyperedges_full)
    
    return(list(llh = llh,
                llh_cc = llh_cc,
                llh_halfweight = llh_halfweight, 
                llh_noweight = llh_noweight,
                llh_full = llh_full,
                llh_subsample = llh_subsample,
                true_embedings = true_embedings, 
                res_normal_embeddings = res_hyperbolic$embeddings,
                res_halfweight_embeddings = res_hyperbolic_halfweight$embeddings,
                res_noweight_embeddings =res_hyperbolic_noweight$embeddings,
                res_subsample_embeddings =res_hyperbolic_subsample$embeddings,
                res_full_embeddings = res_hyperbolic_full$embeddings, 
                res_normal_sparsity = res_hyperbolic$sparsity,
                res_halfweight_sparsity = res_hyperbolic_halfweight$sparsity,
                res_noweight_sparsity =res_hyperbolic_noweight$sparsity,
                res_subsample_sparsity =res_hyperbolic_subsample$sparsity,
                res_full_sparsity = res_hyperbolic_full$sparsity,
                res_normal_llh = res_hyperbolic$llh,
                res_halfweight_llh = res_hyperbolic_halfweight$llh,
                res_subsample_llh = res_hyperbolic_subsample$llh,
                res_noweight_llh =res_hyperbolic_noweight$llh,
                res_full_llh = res_hyperbolic_full$llh))
  } else {
    prob_hyperedges_true <- get_prob_hyperedges(data_train$actors_per_hyperedge,
                                                true_embedings,
                                                p = p,
                                                beta = beta,
                                                sparsity = sparsity,
                                                euclidean = FALSE)
    
    prob_hyperedges_cc <- get_prob_hyperedges(data_train$actors_per_hyperedge,
                                              res_hyperbolic$embeddings,
                                              p = p,
                                              beta = beta,
                                              sparsity = res_hyperbolic$sparsity,
                                              euclidean = FALSE)
    prob_hyperedges_halfweight <- get_prob_hyperedges(data_train$actors_per_hyperedge,
                                                      res_hyperbolic_halfweight$embeddings,
                                                      p = p,
                                                      beta = beta,
                                                      sparsity = res_hyperbolic_halfweight$sparsity,
                                                      euclidean = FALSE)
    
    
    
    
    prob_hyperedges_noweight <- get_prob_hyperedges(data_train$actors_per_hyperedge,
                                                    res_hyperbolic_noweight$embeddings,
                                                    p = p,
                                                    beta = beta,
                                                    sparsity = res_hyperbolic_noweight$sparsity,
                                                    euclidean = FALSE)
    
    
    
    
    llh <- get_llh_hhlsm(data_train, prob = prob_hyperedges_true)
    llh_cc <- get_llh_hhlsm(data_train, prob = prob_hyperedges_cc)
    llh_halfweight <- get_llh_hhlsm(data_train, prob = prob_hyperedges_halfweight)
    llh_noweight <- get_llh_hhlsm(data_train, prob = prob_hyperedges_noweight)
    return(list(llh = llh,
                llh_cc = llh_cc,
                llh_halfweight = llh_halfweight, 
                llh_noweight = llh_noweight,
                true_embedings = true_embedings, 
                res_normal_embeddings = res_hyperbolic$embeddings,
                res_halfweight_embeddings = res_hyperbolic_halfweight$embeddings,
                res_noweight_embeddings =res_hyperbolic_noweight$embeddings,
                res_normal_sparsity = res_hyperbolic$sparsity,
                res_halfweight_sparsity = res_hyperbolic_halfweight$sparsity,
                res_noweight_sparsity =res_hyperbolic_noweight$sparsity,
                res_normal_llh = res_hyperbolic$llh,
                res_halfweight_llh = res_hyperbolic_halfweight$llh,
                res_noweight_llh =res_hyperbolic_noweight$llh))
  }
  
  
}
