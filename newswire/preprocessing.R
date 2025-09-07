library(data.table)
library(hyperspace)
library(lubridate)
# Run first the get_data.R script
observed_hyperedges_org <- readRDS("results/observed_hyperedges.RDS")
observed_hyperedges <- observed_hyperedges_org
people_information_cut<- readRDS("results/people_information.RDS")
people_information_cut <- people_information_cut[birth>ymd("1900-01-01")]
people_information_cut$included <- people_information_cut$republican +people_information_cut$democrat > 0
people_information_cut <- people_information_cut[people_information_cut$republican +people_information_cut$democrat > 0]
people_information_cut<- people_information_cut[people_information_cut$person_occupation %in% c("politician","judge","lawyer","military officer","military personnel")]
rownames(people_information_cut) <- people_information_cut$wikidata_id
observed_hyperedges <- lapply(observed_hyperedges, function(x) sort(x[x %in% people_information_cut$wikidata_id]))
observed_hyperedges <- observed_hyperedges[unlist(lapply(observed_hyperedges, length)) > 1]
observed_hyperedges <- observed_hyperedges[!duplicated(observed_hyperedges)]
sum(table(unlist(lapply(observed_hyperedges, length)))[1:3])/sum(table(unlist(lapply(observed_hyperedges, length))))

# Min number of hyperedges per unit
min_number <- 5
# Possible sizes of hyperedges
possible_sizes <- c(2,3,4)
# possible_sizes <- 2:20
observed_hyperedges <- lapply(observed_hyperedges, function(x) sort(x))
for(i in 1:10){
  cat(nrow(people_information_cut),"\n")
  # Only keep people that are in at least min_number hyperedges
  people_information_cut <- people_information_cut[wikidata_id %in% names(which(table(unlist(observed_hyperedges))>=min_number))]
  observed_hyperedges <- observed_hyperedges[unlist(lapply(observed_hyperedges, length)) %in% possible_sizes]
  observed_hyperedges <- lapply(observed_hyperedges, function(x) sort(x[x %in% people_information_cut$wikidata_id]))
  # observed_hyperedges_ind <- unlist(lapply(observed_hyperedges, function(x) sum(x %in% people_information_cut$wikidata_id) == length(x)))
  # observed_hyperedges <- observed_hyperedges[observed_hyperedges_ind]
  observed_hyperedges <- observed_hyperedges[!duplicated(observed_hyperedges)]
}


observed_hyperedges <- lapply(observed_hyperedges,
                              function(x, people_information_cut) sort(match(x, people_information_cut$wikidata_id)),
                              people_information_cut = people_information_cut)
observed_hyperedges <- observed_hyperedges[unlist(lapply(observed_hyperedges, length)) %in% possible_sizes]
observed_hyperedges <- observed_hyperedges[!duplicated(observed_hyperedges)]

seed <- 123456
set.seed(seed)
n_control_train <- 40
n_control_test <- 40
n_actors <- length(unique(unlist(observed_hyperedges)))
n_hyperedges <- length(observed_hyperedges)
id_train <- sample(n_hyperedges, size = n_hyperedges*0.8, replace = FALSE)
hyperedges_train <- observed_hyperedges[id_train]
hyperedges_test <- observed_hyperedges[-id_train]

data_train <- sample_control_stratified(observed_hyperedges = hyperedges_train,
                                        n_control = n_control_train, possible_sizes = possible_sizes,
                                        n_tries = 100, n_actors = n_actors, seed = seed,
                                        nosample = hyperedges_test)

data_test <- sample_control_stratified(observed_hyperedges = hyperedges_test,
                                       n_control = n_control_test, possible_sizes = possible_sizes,
                                       n_tries = 1000, n_actors = n_actors, seed = seed*2,
                                       test = T, nosample = data_train$actors_per_hyperedge)
saveRDS(observed_hyperedges, file = "results/observed_hyperedges.RDS")
saveRDS(data_test, file = "results/data_test.RDS")
saveRDS(data_train, file = "results/data_train.RDS")
saveRDS(hyperedges_test, file = "results/hyperedges_test.RDS")
saveRDS(hyperedges_train, file = "results/hyperedges_train.RDS")
saveRDS(people_information_cut, file = "results/people_information_cut.RDS")

