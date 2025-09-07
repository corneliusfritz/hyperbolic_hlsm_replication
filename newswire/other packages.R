library(data.table)

# devtools::install_github("LB1304/HyperSBM")
library(HyperSBM)
data_test <- readRDS(file = "results/data_test.RDS")
data_train <- readRDS(file = "results/data_train.RDS")
data_train <- data_train$actors_per_hyperedge[data_train$outcome==1]
tmp <- lapply(data_train, paste, collapse = ", ")
writeLines(unlist(tmp), "tmp.txt")
HG <- import_Hypergraph(file_name = "tmp.txt", method = "full")
file.remove("tmp.txt")
# Set time limit to 24 hours
setTimeLimit(elapsed = 86400)

result_HyperSBM <- tryCatch({
  HSBM(HG, Q = 10, M_max = 4, 
       start = 0, model = 0, 
       tol = 1e-6, maxit_VEM = 50, maxit_FP = 50, 
       n_threads = 1, print = TRUE, seed = NULL)
}, error = function(e) {
  message("Process terminated due to time limit.")
  NULL
})



# devtools::install_github("grosed/hyperlatent")
library(hyperlatent)
elst = data_train
elst = lapply(elst, sort)
elst = unique(elst)
N = length(unique(unlist(elst)))
K = max( unlist( lapply( elst, length ) ) )

elen = unlist(lapply(elst, length))
dens = rep(NA, K-1)
for (k in 2:K){dens[k-1] = sum(elen==k)/choose(N,k) }

## ############################################
## 1) fit nonsimplicial model 
## ############################################

avec = rep(2, K-1)
bvec = rep(20, K-1)
lvec = .9*dens 
prior = list( m = c(0,0), sigmu = .2*diag(2), a0=avec, a1=avec, b0 = bvec, b1=bvec, lims=lvec, Phi = NA, nu = NA, lam = rep(1, K-1))
nIts = 400000
eps = c(0.15, .01) 

## run mcmc and save output
t1 = Sys.time()

result_hyperlatent <- tryCatch({
  out = runMCMC_cech(elst, N, K, nIts, eps, prior, modif=TRUE, bkids=c(39,71), DA=TRUE, rSimp=FALSE) 
}, error = function(e) {
  message("Process terminated due to time limit.")
  NULL
})
save(result_hyperlatent, file="results/result_hyperlatent.RData")
save(result_HyperSBM, file="results/result_HyperSBM.RData")


