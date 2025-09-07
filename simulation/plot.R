library(patchwork)
library(ggpubr)
library(data.table)
library(latex2exp)
library(dplyr)
n_actors <- 100
sparsity <- c(1, 0.001,0.00001)

n_actors_grid <- seq(100, 1000, by = 100)


my_theme <- theme_pubr() + theme(plot.title = element_text(hjust = 0.5))
make_label_fn <- function(digits) {
  function(x) {
    s <- scales::number(x, accuracy = 10^(-digits))
    ifelse(x == 0, "0", sub("^0", "", s))
  }
}

plot_data_list <- list()
j <- 1
for(n_actors in n_actors_grid){
  cat(j,'Step \n')
  results_repetition <- readRDS(paste0("results/no_mcmc_results_units_",n_actors,".RDS"))
  simulation_data <- list()
  for(i in 1:length(results_repetition[[1]]$res_per_controls)){
    simulation_data[[i]] <- cbind(results_repetition[[1]]$res_per_controls[[i]]$n_control,
                                  do.call("rbind",
                                          lapply(results_repetition,
                                                 function(x) x$res_per_controls[[i]]$res_normal_sparsity)))
    simulation_data[[i]] <- cbind(simulation_data[[i]],frobenius = unlist(lapply(results_repetition,function(x){
      return(norm(get_D(x$res_per_controls[[i]]$res_normal_embeddings) - get_D(x$true_embedings), type = "F"))
    }
    )))
  }
  simulation_data <- do.call("rbind",simulation_data)
  simulation_data <- data.table(simulation_data)
  
  names(simulation_data) <- c("n_control", "sparsity_2", "sparsity_3", "sparsity_4","error_D")
  simulation_data$sparsity_inf_norm <- 
    apply(abs(sweep(simulation_data[,c(2:4)],
                    MARGIN = 2,FUN = "-", STATS = sparsity)), 
          MARGIN = 1, FUN = max)/max(sparsity)
  
  
  time_needed <- c()
  for(i in 1:length(results_repetition[[1]]$res_per_controls)){
    time_needed <- c(time_needed,unlist(lapply(results_repetition,
                                               function(x) as.numeric(x$res_per_controls[[i]]$time_needed, units = "mins"))))
  }
  simulation_data$time_needed <- time_needed
  plot_data <- melt.data.table(simulation_data,
                               id.vars = c("n_control","time_needed","error_D"))
  plot_data$n_actors <- n_actors
  plot_data_list[[j]] <- plot_data
  
  j <- j+1
}
sparsity_df <- data.frame(
  variable = c("sparsity_2", "sparsity_3", "sparsity_4"),  # must match levels in plot_data_full$variable
  sparsity = sparsity
)
plot_data_full <- rbindlist(plot_data_list)
results_repetition <- readRDS("results/no_mcmc_results_control_more_400.RDS")
simulation_data <- list()
for(i in 1:length(results_repetition[[1]]$res_per_controls)){
  simulation_data[[i]] <- cbind(results_repetition[[1]]$res_per_controls[[i]]$n_control,
                                do.call("rbind",
                                        lapply(results_repetition,
                                               function(x) x$res_per_controls[[i]]$res_normal_sparsity)))
  
  simulation_data[[i]] <- cbind(simulation_data[[i]],frobenius = unlist(lapply(results_repetition,function(x){
    return(norm(get_D(x$res_per_controls[[i]]$res_normal_embeddings) - get_D(x$true_embedings), type = "F"))
  })))
  
  
  simulation_data[[i]] <- cbind(simulation_data[[i]] ,sweep(abs(sweep(simulation_data[[i]][,c(2:4)],
                                                                      MARGIN = 2,FUN = "-", STATS = sparsity)),MARGIN = 2,FUN = "/",STATS =  sparsity))
  
}

simulation_data <- do.call("rbind",simulation_data)
simulation_data <- data.table(simulation_data)
names(simulation_data) <- c("n_control", "sparsity_2", "sparsity_3", "sparsity_4", "frobenius",
                            "sparsity_2_error","sparsity_3_error","sparsity_4_error")

time_needed <- c()
for(i in 1:length(results_repetition[[1]]$res_per_controls)){
  time_needed <- c(time_needed,unlist(lapply(results_repetition,
                                             function(x) as.numeric(x$res_per_controls[[i]]$time_needed, units = "mins"))))
}
simulation_data$time_needed <- time_needed
plot_data <- melt.data.table(simulation_data,id.vars = c("n_control","time_needed","frobenius"))
plot_data$error <- FALSE
plot_data$error[grep("error",plot_data$variable)] <- TRUE


a <- ggplot(data = plot_data[error == TRUE], aes(x = factor(n_control), y = value, by = variable,
                                                 fill = variable)) +
  geom_boxplot(position = position_dodge(width = 0.8)) +
  scale_fill_manual("",values = c( "#A3C4BC",
                                   "#F4D19B",
                                   "#CAB8D9"),
                    labels = c(expression(hat(alpha)[2]), 
                               expression(hat(alpha)[3]), 
                               expression(hat(alpha)[4])
                    )) +
  xlab("Number of controls (n)") + 
  scale_y_continuous(labels = make_label_fn(1))+
  ggtitle("(a) Sparsity Error, Increasing n") + 
  ylab(expression(frac("|"*hat(alpha)[k] - alpha[k]^"*"*"|", "|"*alpha[k]^"*"*"|"))) + 
  my_theme +    
  theme(legend.position = c(0.8, 0.8))

a

plot_data$frobenius_normalized <- plot_data$frobenius/(400*399)

b <- ggplot(data = plot_data, aes(x = factor(n_control), y = frobenius_normalized)) +
  geom_boxplot(position = position_dodge(width = 0.8)) +
  xlab("Number of controls (n)") + 
  ggtitle("(b) Gram Matrix Error, Increasing n") + 
  scale_y_continuous(labels = make_label_fn(4))+
  ylab(expression(frac("|||" * hat(bold(D)) - bold(D)^"*" * "|||" [F]^2, N*(N-1))))+
  my_theme

c <- ggplot(data = plot_data_full[variable =="sparsity_inf_norm"], 
            aes(x = factor(n_actors), y = value)) +
  geom_boxplot() +
  scale_y_continuous(labels = make_label_fn(1))+
  xlab("Number of units (N)") +
  ylab(  expression(frac("\u2016" * hat(bold(alpha)) - bold(alpha)^"*" * "\u2016"[infinity],
                         "\u2016" *  bold(alpha)^"*"* "\u2016"[infinity])
                    
  )) + 
  ggtitle("(c) Sparsity Error, Increasing N")+
  my_theme

c

plot_data_full$error_D_normalized <- plot_data_full$error_D^2/(plot_data_full$n_actors*(plot_data_full$n_actors-1))

d <- ggplot(data = plot_data_full, aes(x = factor(n_actors), y = error_D_normalized)) +
  geom_boxplot(position = position_dodge(width = 0.8)) +
  xlab("Number of units (N)") +
  ggtitle("(d) Gram Matrix Error, Increasing N")+
  ylab(expression(frac("|||" * hat(bold(D)) - bold(D)^"*" * "|||" [F]^2, N*(N-1))))+ 
  my_theme


(a |b)/(c|d)

ggsave(filename = "plots/plots_error_final.png", width = 10, height = 6)

