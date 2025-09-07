library(ggpubr)
library(data.table)
library(hyperspace)
library(WikidataR)
library(lubridate)
library(MLmetrics)
library(ggrepel)

# Run first the get_data.R script
observed_hyperedges <- readRDS("results/observed_hyperedges.RDS")
people_information_cut<- readRDS("results/people_information.RDS")
people_information_cut <- people_information_cut[birth>ymd("1900-01-01")]
table(people_information_cut$person_occupation)
people_information_cut$included <- people_information_cut$republican +people_information_cut$democrat > 0
people_information_cut <- people_information_cut[people_information_cut$republican +people_information_cut$democrat > 0]
people_information_cut<- people_information_cut[people_information_cut$person_occupation %in% c("politician","judge","lawyer","military officer","military personnel")]
rownames(people_information_cut) <- people_information_cut$wikidata_id

min_number <- 5
possible_sizes <- c(2,3,4)


for(i in 1:10){
  cat(nrow(people_information_cut),"\n")
  # Only keep people that are in at least min_number hyperedges
  people_information_cut <- people_information_cut[wikidata_id %in% names(which(table(unlist(observed_hyperedges))>=min_number))]
  observed_hyperedges <- lapply(observed_hyperedges, function(x) sort(x[x %in% people_information_cut$wikidata_id]))
  observed_hyperedges <- observed_hyperedges[unlist(lapply(observed_hyperedges, length)) %in% possible_sizes]
  observed_hyperedges <- observed_hyperedges[!duplicated(observed_hyperedges)]
}

degree_info <- table(unlist(observed_hyperedges))
people_information_cut$degree <- degree_info[match(people_information_cut$wikidata_id, names(degree_info))]

observed_hyperedges <- lapply(observed_hyperedges,
                              function(x, people_information_cut) sort(match(x, people_information_cut$wikidata_id)), 
                              people_information_cut = people_information_cut)
observed_hyperedges <- observed_hyperedges[unlist(lapply(observed_hyperedges, length)) %in% possible_sizes]
observed_hyperedges <- observed_hyperedges[!duplicated(observed_hyperedges)]


seed <- 123456
set.seed(seed)

p = -20
n_actors <- length(unique(unlist(observed_hyperedges)))
n_hyperedges <- length(observed_hyperedges)
id_train <- sample(n_hyperedges, size = n_hyperedges*0.8, replace = FALSE)
hyperedges_train <- observed_hyperedges[id_train]
hyperedges_test <- observed_hyperedges[-id_train]

data_test <- readRDS("results/data_test.RDS")


cl <- parallel::makeCluster(100, outfile = "")

data_train <- sample_control_stratified(observed_hyperedges = hyperedges_train, 
                                        n_control = 45, possible_sizes = possible_sizes,
                                        n_tries = 100, n_actors = n_actors, seed = seed, 
                                        nosample = c(hyperedges_test, data_test$actors_per_hyperedge))



degrees_tmp <- degrees_from_list(data_train$actors_per_hyperedge[data_train$outcome == 1],
                                 n = n_actors)
embedings_fun <- function(seed, n_actors, degrees){
  embeddings <- generate_positions_around_center(n = n_actors,seed = seed*4,
                                                 radius = 0.1,
                                                 euclidean = F)
  return(embeddings)
}


res_hyperbolic <- estimation_hhlsm_robust(cl = cl, embeddings_function = embedings_fun,
                        n_restarts = 100,
                        data_train = data_train,separate_sparsity = T,
                        estimate_sparsity = T,sparsity = 1e-4,
                        lrs = scheduler(from = 0.0001,
                                        to = 1,by = 30,
                                        maximum_function = function(x) x),
                        p =p,tol = 0.0000001, max_it =100,
                        beta = 1, weights_train = data_train$weight,
                        prob = 1,
                        strat_outcome = TRUE,strat_size = TRUE,
                        post = FALSE,save_positions = FALSE, eval_llh = TRUE,
                        euclidean = F, 
                        exhaustive = F, verbose = 2)


saveRDS(res_hyperbolic,
        file = "results/res_hyperbolic_robust_final_45.RDS")


data_train <- sample_control_stratified(observed_hyperedges = hyperedges_train, 
                                        n_control = 35, possible_sizes = possible_sizes,
                                        n_tries = 100, n_actors = n_actors, seed = seed*2, 
                                        nosample = c(hyperedges_test, data_test$actors_per_hyperedge))



degrees_tmp <- degrees_from_list(data_train$actors_per_hyperedge[data_train$outcome == 1],
                                 n = n_actors)
embedings_fun <- function(seed, n_actors, degrees){
  embeddings <- generate_positions_around_center(n = n_actors,seed = seed*4,
                                                 radius = 0.1,
                                                 euclidean = F)
  return(embeddings)
}


res_hyperbolic <- estimation_hhlsm_robust(cl = cl, embeddings_function = embedings_fun,
                                          n_restarts = 100,
                                          data_train = data_train,separate_sparsity = T,
                                          estimate_sparsity = T,sparsity = 1e-4,
                                          lrs = scheduler(from = 0.0001,
                                                          to = 1,by = 30,
                                                          maximum_function = function(x) x),
                                          p =p,tol = 0.0000001, max_it =100,
                                          beta = 1, weights_train = data_train$weight,
                                          prob = 1,
                                          strat_outcome = TRUE,strat_size = TRUE,
                                          post = FALSE,save_positions = FALSE, eval_llh = TRUE,
                                          euclidean = F, 
                                          exhaustive = F, verbose = 2)


saveRDS(res_hyperbolic,
        file = "results/res_hyperbolic_robust_final_35.RDS")


parallel::stopCluster(cl)
