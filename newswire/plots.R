library(ggpubr)
library(data.table)
library(hyperspace)
library(lubridate)
library(ggrepel)
library(PRROC)
library(ROCR)
library(mgcv)
library(patchwork)
library(scales)
library(vegan)
library(HyperG)
library(RSpectra)
library(latex2exp)

my_theme <- theme_pubr() + theme(    legend.background = element_rect(fill = "transparent", color = NA),
                                     legend.key = element_rect(fill = "transparent", color = NA), 
                                     legend.text = element_text(size = 10),
                                     legend.title = element_text(size = 10),
                                     plot.title = element_text(hjust = 0.5))
# label_fn <- function(x) {
#   s <- number(x, accuracy = 10^(-digits))
#   ifelse(x == 0, "0", sub("^0", "", s))
# }

make_label_fn <- function(digits) {
  function(x) {
    s <- scales::number(x, accuracy = 10^(-digits))
    ifelse(x == 0, "0", sub("^0", "", s))
  }
}




sim_hyperedges_euclidean <- readRDS(file = "results/sim_hyperedges_euclidean.RDS")
sim_hyperedges_hyperbolic <- readRDS(file = "results/sim_hyperedges_hyperbolic.RDS")

data_test <- readRDS(file = "results/data_test.RDS")
data_train <- readRDS(file = "results/data_train.RDS")
people_information_cut <- readRDS(file = "results/people_information_cut.RDS")
observed_hyperedges <- readRDS(file = "results/observed_hyperedges.RDS")
res_hyperbolic_35 <- readRDS(file = "results/res_hyperbolic_robust_final_35.RDS")
res_hyperbolic_45 <- readRDS(file = "results/res_hyperbolic_robust_final_45.RDS")
res_hyperbolic <- readRDS(file = "results/res_hyperbolic_robust_final.RDS")
res_euclidean <- readRDS(file = "results/res_euclidean_robust_final.RDS")
res_hyperbolic_sens <- readRDS(file = "results/res_hyperbolic_robust_final_sens.RDS")
res_sensitivity <- readRDS(file = "results/res_sensitivity.RDS")
found_embeddings <- L_to_P(make_embedding_identifiable(res_hyperbolic$embeddings))
colnames(found_embeddings) <- c("x","y")
n_actors <- length(unique(unlist(observed_hyperedges)))

watergate_figures <- c(
  "Richard Nixon",
  "Henry Kissinger",
  "John Ehrlichman",
  "John N. Mitchell",
  "Charles Colson",
  "Jeb Stuart Magruder",
  "Alexander Butterfield",
  "William Ruckelshaus"
)

watergate_figures <- c(
  "Richard Nixon",
  "Henry Kissinger",
  "John F. Kennedy",
  "JohnLyndon B. Johnson",
  "Gerald Ford",
  "J. William Fulbright"
)

people_information_cut$id <- 1:length(people_information_cut$wikidata_id)
ids_watergate <- people_information_cut[person_name %in% watergate_figures,id]
names_watergate <- people_information_cut[person_name %in% watergate_figures,person_name]
# names_watergate <- c("Nixon", "Kissinger", "Ruckelshaus", 
#   "Mitchell", "Ehrlichman", "Colson", "Magruder", 
#   "Butterfield")
names_watergate <- c("Fulbright", "Kennedy", "Nixon","Ford", "Kissinger")

subhyperedges_gatergate <- lapply(observed_hyperedges, function(x, ids, names){
  return(names[match(x, ids)])
}, ids = ids_watergate, names = names_watergate)
subhyperedges_gatergate <- subhyperedges_gatergate[unlist(lapply(subhyperedges_gatergate, function(x) sum(is.na(x))==0))]
subhyperedges_gatergate <- subhyperedges_gatergate[unlist(lapply(subhyperedges_gatergate, function(x) length(x) >1))]



hg <- hypergraph_from_edgelist(x = subhyperedges_gatergate)


set.seed(123)
layout <- layout_with_dh(as.graph(hg))
layout <- layout_with_gem(as.graph(hg),temp.min = 2,temp.max = 100)
library(RColorBrewer)

pastel_colors <- c(
  "#377EB8",  # Blue
  "#4DAF4A",  # Green
  "#984EA3",  # Purple
  "#FFFF33",  # Yellow
  "#A65628",  # Brown
  "#F781BF",  # Pink
  "#999999",  # Grey
  "#66C2A5",  # Teal
  "#FC8D62",  # Coral
  "#8DA0CB",  # Steel Blue
  "#E78AC3",  # Magenta
  "#A6D854",  # Lime Green
  "#FFD92F",  # Sun Yellow
  "#E5C494",   # Sand
  "#E41A1C",  # Red
  "#FF7F00"  # Orange
)

add_alpha <- function(hex_colors, alpha = 1) {
  # Check that alpha is in [0,1]
  if (!is.numeric(alpha) || any(alpha < 0 | alpha > 1)) {
    stop("Alpha must be a numeric value between 0 and 1.")
  }
  
  # Convert alpha to two-digit hex
  alpha_hex <- toupper(sprintf("%02X", as.integer(alpha * 255)))
  
  # Append alpha to each hex color
  sapply(hex_colors, function(col) {
    # Remove '#' if present and ensure 6-digit hex
    clean_col <- gsub("#", "", col)
    if (nchar(clean_col) != 6) stop("Each hex color must be 6 characters.")
    paste0("#", clean_col, alpha_hex)
  }, USE.NAMES = FALSE)
}

# pastel_colors <- make_colors_more_vivid(pastel_colors, sat_factor = 1)
pdf("plots/watergate_network.pdf", width =4, height = 4)
plot(hg,layout=layout,  vertex.color = "white",
     vertex.frame.color = "black",
     mark.col = add_alpha(pastel_colors,alpha = 0.4),
     mark.border =pastel_colors,
     mark.border.width =3, 
     vertex.label.color = "black",
     vertex.size = 48, vertex.label.cex = 0.5418)
dev.off()

# Figures for comparison  -----
embedding_hyperbolic_normal <- make_embedding_identifiable(res_hyperbolic$embeddings)
embedding_hyperbolic_sensitive <- make_embedding_identifiable(res_hyperbolic_sens$embeddings)

people_information_cut$party <- "Both"
people_information_cut$party[people_information_cut$republican & !people_information_cut$democrat] <- "Republican"
people_information_cut$party[people_information_cut$democrat& !people_information_cut$republican] <- "Democrat"
distance_hyp <- t(res_hyperbolic$embeddings) %dL%matrix(c(1,0,0), nrow = 1, ncol = 3)
distance_euclidean <- sqrt(rowSums(sweep(res_euclidean$embeddings,
                                         MARGIN = 2,
                                         STATS = colMeans(res_euclidean$embeddings),
                                         FUN = "-"))^2)

centrality <- eigenvector_centrality(observed_hyperedges = observed_hyperedges, n_actors = n_actors)

plot_data <- data.table(Hyperbolic = distance_hyp,
                        Euclidean =distance_euclidean, degree  = centrality,
                        party = people_information_cut$party)

plot_data_melt <- melt.data.table(plot_data, id.vars = c("degree", "party"))

tmp_hyperbolic <- gam(log(value) ~ s((degree), bs = "cs"), method = "REML", 
                      data = plot_data_melt[variable == "Hyperbolic"])
tmp_euclidean <- gam(log(value) ~ s((degree), bs = "cs"), method = "REML", 
                     data = plot_data_melt[variable == "Euclidean"])
# predict(tmp_euclidean, newdata = data.frame(degree = sort(unique(plot_data$degree))))
# predict(tmp_hyperbolic, newdata = data.frame(degree = sort(unique(plot_data$degree))))

plot_data_lines <- data.table(degree = sort(unique(plot_data$degree)),
                        Euclidean =exp(predict(tmp_euclidean, newdata = data.frame(degree = sort(unique(plot_data$degree))))), 
                        Hyperbolic =exp(predict(tmp_hyperbolic, newdata = data.frame(degree = sort(unique(plot_data$degree)))))
                        )
plot_data_lines <- melt.data.table(plot_data_lines, id.vars = c("degree"))

make_label_fn(2)(round(summary(tmp_hyperbolic)$r.sq,3))

points_data_labels <- data.frame(x = rep(750,2), y = rep(12,2),
                                 label = c(paste(make_label_fn(3)(round(summary(tmp_hyperbolic)$r.sq,3))),
                                           paste(make_label_fn(3)(round(summary(tmp_euclidean)$r.sq,3)))),
                                 variable = factor(c("Hyperbolic", "Euclidean")))

digits <- 5
ggplot(data = plot_data_melt, aes(x = (degree), y = value)) +
  geom_point(size = 1, alpha = 0.5) +
  geom_line(color = "#A1C6EA", linewidth = 1, data = plot_data_lines, aes(x = (degree),y = value)) +
  # geom_text(data = points_data_labels, aes(x = x, y = y,label =label),parse = TRUE) +
  # geom_smooth(color = "#A1C6EA", linewidth = 1, method ="gam", se = FALSE)+
  xlab("Eigenvector Centrality") +
  scale_x_log10(labels = make_label_fn(5)) + 
  my_theme+
  theme(legend.position = c(.75, 0.95)) + 
  labs(caption = "(c) TV size-k degree distribution") + 
  theme(plot.caption = element_text(hjust = 0.5, vjust = 1, 
                                    size = 15))  +
  ylab("Distance to center")+
  facet_grid(. ~ variable) +   theme(
    strip.background = element_blank(), 
    strip.text = element_text(size = 15)
  )

ggsave("plots/degree_comparison.png", width = 5, height = 3)


a <- ggplot(data = plot_data_melt[variable == "Hyperbolic"], aes(x = degree, y = value)) +
  geom_point(size = 1, alpha = 0.5) +
  # geom_text(data = points_data_labels[1,], aes(x = x, y = y,label =label),parse = TRUE) +
  # geom_smooth(color = "#A1C6EA", linewidth = 1, method ="gam", se = FALSE)+
  geom_line(color = "#A1C6EA", linewidth = 1, data = plot_data_lines[variable == "Hyperbolic"], aes(x = degree,y = value)) +
  xlab("Eigenvector centrality") +
  my_theme+
  scale_x_log10(labels = make_label_fn(5)) + 
  ylab("Distance to center") + 
  labs(caption = bquote("(a) Hyperbolic (" * R^2*": "*.(points_data_labels$label[1]) *")")) + 
  theme(plot.caption = element_text(hjust = 0.5, vjust = 1, 
                                    size = 15))  
a

# labs(caption = "My Plot Title Below") +
  
b <- ggplot(data = plot_data_melt[variable == "Euclidean"], aes(x = degree, y = value)) +
  geom_point(size = 1, alpha = 0.5) +
  # geom_text(data = points_data_labels[1,], aes(x = x, y = y,label =label),parse = TRUE) +
  # geom_smooth(color = "#A1C6EA", linewidth = 1, method ="gam", se = FALSE)+
  geom_line(color = "#A1C6EA", linewidth = 1, data = plot_data_lines[variable == "Euclidean"], aes(x = degree,y = value)) +
  xlab("Eigenvector centrality") +
  my_theme+
  theme(legend.position = c(.75, 0.95)) + 
  labs(caption = "(c) TV size-k degree distribution") + 
  theme(plot.caption = element_text(hjust = 0.5, vjust = 1, 
                                    size = 15))  +
  scale_x_log10(labels = make_label_fn(5)) + 
  ylab("Distance to center") + 
  labs(caption = bquote("(b) Euclidean (" * R^2*": "*.(points_data_labels$label[2]) *")")) + 
  theme(plot.caption = element_text(hjust = 0.5, vjust = 1, 
                                    size = 15))  



# Degree per size
tv_distance <- function(x, y, n_actors) {
  isolates_x <- n_actors- sum(x)
  names(isolates_x) <- "0"
  x <- c(isolates_x, x)
  x <- x/ sum(x)
  
  isolates_y <- n_actors- sum(y)
  names(isolates_y) <- "0"
  y <- c(isolates_y, y)
  y <- y/ sum(y)
  
  
  unique_vals <- sort(as.numeric(unique(c(names(x), names(y)))))
  x_new <- numeric(length(unique_vals))
  x_new[match(names(x), unique_vals)] <- x
  y_new <- numeric(length(unique_vals))
  y_new[match(names(y), unique_vals)] <- y
  return(sum(abs(x_new - y_new)) / 2)
}

sim_hyperedges_euclidean <- sim_hyperedges_euclidean$obs_hyperedges
sim_hyperedges_hyperbolic <- sim_hyperedges_hyperbolic$obs_hyperedges
euclidean_table_size_2 <- lapply(sim_hyperedges_euclidean, FUN = function(x) {
  table(table(unlist(lapply(x, function(y) if(length(y) == 2) return(y)))))
})
euclidean_table_size_3 <- lapply(sim_hyperedges_euclidean, FUN = function(x) {
  table(table(unlist(lapply(x, function(y) if(length(y) == 3) return(y)))))
})
euclidean_table_size_4 <- lapply(sim_hyperedges_euclidean, FUN = function(x) {
  table(table(unlist(lapply(x, function(y) if(length(y) == 4) return(y)))))
})
hyperbolic_table_size_2 <- lapply(sim_hyperedges_hyperbolic, FUN = function(x) {
  table(table(unlist(lapply(x, function(y) if(length(y) == 2) return(y)))))
})
hyperbolic_table_size_3 <- lapply(sim_hyperedges_hyperbolic, FUN = function(x) {
  table(table(unlist(lapply(x, function(y) if(length(y) == 3) return(y)))))
})
hyperbolic_table_size_4 <- lapply(sim_hyperedges_hyperbolic, FUN = function(x) {
  table(table(unlist(lapply(x, function(y) if(length(y) == 4) return(y)))))
})


res_euclidean_2 <- unlist(lapply(euclidean_table_size_2,FUN = tv_distance, n_actors = n_actors, 
                                 y = table(table(unlist(lapply(observed_hyperedges, function(x) if(length(x) == 2) return(x)))))))
res_euclidean_3 <- unlist(lapply(euclidean_table_size_3,FUN = tv_distance, n_actors = n_actors, 
                                 y = table(table(unlist(lapply(observed_hyperedges, function(x) if(length(x) == 3) return(x)))))))
res_euclidean_4 <- unlist(lapply(euclidean_table_size_4,FUN = tv_distance, n_actors = n_actors, 
                                 y = table(table(unlist(lapply(observed_hyperedges, function(x) if(length(x) == 4) return(x)))))))
res_hyperbolic_2 <- unlist(lapply(hyperbolic_table_size_2,FUN = tv_distance, n_actors = n_actors, 
                                  y = table(table(unlist(lapply(observed_hyperedges, function(x) if(length(x) == 2) return(x)))))))
res_hyperbolic_3 <- unlist(lapply(hyperbolic_table_size_3,FUN = tv_distance, n_actors = n_actors, 
                                  y = table(table(unlist(lapply(observed_hyperedges, function(x) if(length(x) == 3) return(x)))))))
res_hyperbolic_4 <- unlist(lapply(hyperbolic_table_size_4,FUN = tv_distance, n_actors = n_actors, 
                                  y = table(table(unlist(lapply(observed_hyperedges, function(x) if(length(x) == 4) return(x)))))))

possible_sizes <- c(2,3,4)
plot_data <- data.table(value = c(res_euclidean_2, res_euclidean_3, res_euclidean_4, res_hyperbolic_2, res_hyperbolic_3, res_hyperbolic_4), 
                        geometry = c(rep("Euclidean",length(res_euclidean_2)*3),
                                     rep("Hyperbolic",length(res_euclidean_2)*3)), 
                        size = rep(rep(possible_sizes, each = length(res_euclidean_2)), times = 2))


plot_data$geometry <- factor(plot_data$geometry, levels = c("Hyperbolic", "Euclidean"))

digits <- 2
c <- ggplot(plot_data, aes(x = factor(size), y = value,
                      fill = geometry, color = geometry)) +
  xlab("Size (k)") +
  ylab("Total variation distance") +
  geom_boxplot( position = position_identity()) +
  ylim(c(0.14,0.45))+
  scale_y_continuous(labels = make_label_fn(2))+
  scale_fill_manual("", values = c("black", "grey")) +
  scale_color_manual("", values = c("grey50", "black")) +
  # scale_linetype_manual("", values = c("solid","dotdash"))+ 
  my_theme +
  theme(legend.position = c(.75, 0.95)) + 
  # labs(caption = "(c) TV degree distribution") + 
  labs(caption = bquote("(c) TV size-k degree distribution"^phantom(2))) + 
  theme(plot.caption = element_text(hjust = 0.5, vjust = 1, 
                                    size = 15))  


a |b | c

ggsave(filename = "plots/comparison_alt.png", width = 9.5, height = 3.5)


a |b

ggsave(filename = "plots/comparison_alt2.png", width = round(9.5*2/3, digits = 3), height = 3.5)


c

# Plots of positions ----



# Create a data frame for the unit circle (Poincaré disk boundary)
circle_data <- data.frame(
  x = cos(seq(0, 2 * pi, length.out = 1000)),
  y = sin(seq(0, 2 * pi, length.out = 1000))
)


value <-  0.19
# Create a data frame for the unit circle (Poincaré disk boundary)
circle_data_small <- data.frame(
  x = cos(seq(0, 2 * pi, length.out = 1000))*value,
  y = sin(seq(0, 2 * pi, length.out = 1000))*value
)

points_data <- data.frame(found_embeddings)
points_data$degree <- unlist(lapply(get_hyperedge_per_actor(actors_per_hyperedge = observed_hyperedges,
                                                n_actors = n_actors), length))
points_data$person_name <- people_information_cut$person_name
# included <- sqrt(points_data$x^2+ points_data$y^2) < 0.045
included <- sqrt(points_data$x^2+ points_data$y^2) < 0.19
distance_hyperbolic <- apply(found_embeddings, MARGIN = 1, FUN = function(x){x%dP% c(0,0)})

fit <- procrustes(X = points_data[,c(1,2)], Y = res_euclidean$embeddings, scale = TRUE)
points_data_euclidean <- data.table(fit$Yrot)
names(points_data_euclidean) <- names(points_data)[1:2]
# distance_euclidean <- sqrt(points_data_euclidean$x^2+ points_data_euclidean$y^2) 
distance_euclidean <- sqrt(res_euclidean$embeddings[,1]^2+ res_euclidean$embeddings[,2]^2)

# plot(distance_hyperbolic,sqrt(points_data$x^2+ points_data$y^2) )
# distance_hyperbolic <- sqrt(points_data$x^2+ points_data$y^2) 
# included_euclidean <- distance_euclidean < 0.001520298
points_data_euclidean_plot <- points_data
points_data_euclidean_plot$x_euclidean <- points_data_euclidean$x
points_data_euclidean_plot$y_euclidean <- points_data_euclidean$y
points_data_euclidean_plot$party <- people_information_cut$party
points_data_euclidean_plot$distance_euclidean <- distance_euclidean
points_data_euclidean_plot$distance_hyperbolic <- distance_hyperbolic
setDT(points_data_euclidean_plot)
setDT(points_data)
points_data$id <- people_information_cut$id
points_data_cut <- points_data[included,]
points_data_cut$degree <- NULL
points_data_cut$party <- people_information_cut$party[included]
points_data_cut$distance <- sqrt(points_data_cut$x^2+ points_data_cut$y^2)

circle_data_small$x <- (circle_data_small$x + mean(points_data_cut$x))
circle_data_small$y <- (circle_data_small$y + mean(points_data_cut$y))
ggplot() +
  geom_point(data = points_data, aes(x = x, y = y, color =people_information_cut$party), size = 1, alpha = 0.5) +
  geom_path(data = circle_data, aes(x = x, y = y), color = "black", linewidth = 1) +
  geom_path(data = circle_data_small, aes(x = x, y = y), color = "black",  lty = 2) +
  # geom_point(aes(x = 0, y = 0), size = 3, shape =4,stroke = 1) +
  geom_point(aes(x = 0, y = 0), size = 2,  stroke = 1.5  ,shape =4, color = "#f5d57d") +
  scale_color_manual(values = c("#74658B","#00AEF3","#E81B23"))+
  coord_fixed() +
  theme_void() + 
  guides(color = "none")
  
ggsave("plots/embeddings.png", width = 6.5, height = 6.2)

set.seed(12)
points_data_cut$party <- factor(points_data_cut$party, unique(people_information_cut$party))
big_actors <- c("Richard Nixon",
                "Henry Kissinger",
                "Melvin Laird", 
                "Barry Goldwater", 
                "Nelson Rockefeller")
setDT(points_data_cut)
centroid <- points_data_cut[person_name %in% big_actors, .(mean(x),mean(y), mean(distance))]
dummy_row <- data.frame(x = centroid$V1, 
                        y = centroid$V2, 
                        person_name = "Watergate Republicans", 
                        id = NA, 
                        party = factor("Republican", 
                                       levels = c("Republican", "Democrat", "Both")), 
                        distance = centroid$V3)
paste(big_actors,collapse = " \n ")

points_data_aug <- rbind(points_data_cut, dummy_row)

dummy_row <- data.frame(x = NA, y = NA, person_name = NA, id = NA, 
                        party = factor("Both", 
                                       levels = c("Republican", "Democrat", "Both")), distance = NA)
points_data_aug <- rbind(points_data_aug, dummy_row)
points_data_aug <- points_data_aug[!person_name %in% big_actors]
points_data_aug$size <- c(rep(1,8),1.01,3)


ggplot() +
  geom_point(data = points_data_aug,
             aes(x = x, y = y,
                 color =party, size = size)) +
  geom_point(aes(x = 0, y = 0), size = 2,  stroke = 1.5  ,shape =4, color = "#f5d57d") +
  geom_path(data = circle_data_small, aes(x = 0.82*x, y = 0.82*y), color = "black",  lty = 2) +
  geom_text_repel(data = points_data_aug,size = 6, seed = 2323, aes(x = x, y = y,
                                              label =person_name),arrow = arrow(length = unit(0.05, "inches")), 
                  max.overlaps = 12) +
  #scale_color_manual(values = c("#00AEF3","#E81B23"), "")+
  scale_color_manual(values = c("Republican" = "#E81B23", 
                                "Democrat" = "#00AEF3", 
                                "Both" ="#74658B"), drop = FALSE, "Party Affiliation")+
  coord_fixed() +
  theme_void() +
  guides(size = "none") +
  labs(color = NULL) + 
  theme(plot.title = element_text(hjust = 0.5, size = 13.5),
        legend.text=element_text(size=13.5), legend.title = element_text(size=13.5),
        legend.position = c(.91, .08))


ggsave("plots/positions_zoom.png", width = 6.5, height = 6.2)





a <- ggplot() +
  geom_point(data = points_data, aes(x = x, y = y, color =people_information_cut$party),  alpha = 0.5) +
  geom_path(data = circle_data, aes(x = x, y = y), color = "black", linewidth = 1) + 
  geom_point(aes(x = 0, y = 0), size = 3, shape =4,stroke = 1) +
  scale_color_manual(values = c("#74658B","#00AEF3","#E81B23"), "")+
  coord_fixed() +
  theme_void() +
  labs(caption = "(b) Hyperbolic Space") + 
  theme(plot.title = element_text(hjust = 0.5, size = 15), legend.text=element_text(size=15),
        legend.position = c(.885, .1)) + 
  theme(plot.caption = element_text(hjust = 0.5, vjust = 1, 
                                    size = 16))  
  

b <- ggplot() +
  geom_point(data = points_data_euclidean, aes(x = x, y = y, color =people_information_cut$party), alpha = 0.5) +
  scale_color_manual(values = c("#74658B","#00AEF3","#E81B23"), "Party Affiliation")+
  coord_fixed() +
  # labs(title = "Positions on the Poincaré Disk") +
  theme_void() +
  labs(caption = "(a) Euclidean Space") + 
  theme(plot.title = element_text(hjust = 0.5, size = 15), legend.text=element_text(size=15),
        legend.position = "n") + 
  theme(plot.caption = element_text(hjust = 0.5, vjust = 1, 
                                    size = 16))  



b | a

ggsave("plots/positions_comparison.png", width = 12, height = 6)



dist_hyperbolic <- matrix(NA, ncol = nrow(res_hyperbolic$embeddings), 
                          nrow = nrow(res_hyperbolic$embeddings))
# Calculate pairwise distances
dist_hyperbolic <- PdLP(t(as.matrix(res_hyperbolic$embeddings[,])),
                        t(as.matrix(res_hyperbolic$embeddings[,])))
dist_euclidean <- as.matrix(dist(res_euclidean$embeddings))

dist_hyperbolic[lower.tri(dist_hyperbolic)] <- NA
diag(dist_hyperbolic) <- NA
dist_euclidean[lower.tri(dist_hyperbolic)] <- NA
diag(dist_euclidean) <- NA
rownames(dist_hyperbolic) <- 1:nrow(dist_hyperbolic)
colnames(dist_hyperbolic) <- 1:nrow(dist_hyperbolic)
df <- data.table(as.table(dist_hyperbolic))
df_euclidean <- data.table(as.table(dist_euclidean))
names(df)[3] <- "Hyperbolic"
df$Euclidean <- df_euclidean$N
df <- df[!is.na(Euclidean)]

df$diff <- (df$Hyperbolic - df$Euclidean)
df$large <- abs(df$diff)>=quantile(abs(df$diff), probs = 0.99)
df$degree_x <- points_data_euclidean_plot$degree[as.numeric(df$V1)]
df$degree_y <- points_data_euclidean_plot$degree[as.numeric(df$V2)]
df$distance_euclidean_x <- points_data_euclidean_plot$distance_euclidean[as.numeric(df$V1)]
df$distance_euclidean_y <- points_data_euclidean_plot$distance_euclidean[as.numeric(df$V2)]
df$distance_hyperbolic_x <- points_data_euclidean_plot$distance_hyperbolic[as.numeric(df$V1)]
df$distance_hyperbolic_y <- points_data_euclidean_plot$distance_hyperbolic[as.numeric(df$V2)]
df$party_x <- points_data_euclidean_plot$party[as.numeric(df$V1)]
df$party_y <- points_data_euclidean_plot$party[as.numeric(df$V2)]

df$centrality_x <- centrality[as.numeric(df$V1)]
df$centrality_y <- centrality[as.numeric(df$V2)]




# df <- df[large==T]
df$degree_diff <- abs(df$degree_x - df$degree_y)
df$degree_sum <- df$degree_x + df$degree_y
df$distance_hyperbolic_sum <- df$distance_hyperbolic_x + df$distance_hyperbolic_y
df$distance_hyperbolic_min <- pmin(df$distance_hyperbolic_x, df$distance_hyperbolic_y)
df$distance_euclidean_min <- pmin(df$distance_euclidean_x, df$distance_euclidean_y)
df$centrality_max <- pmax(df$centrality_x, df$centrality_y)

df$distance_euclidean_sum <- df$distance_euclidean_x + df$distance_euclidean_y

ggplot(df, aes(x = diff, y = (distance_hyperbolic_min))) +
  stat_density_2d(bins = 20, 
    aes(fill = after_stat(level)),
    geom = "polygon",
    contour = TRUE
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  scale_fill_gradientn(
    colors = c("#FFFFFF", "#E0F7F7", "#80DFDF", "#0090CC", "#003F88"),
    name = "Density",
    guide = guide_colorbar(barwidth = 7, barheight = 1),
    labels = function(x) ifelse(x == 0, "0", sub("^0\\.", ".", format(x, digits = 2)))
  ) + 
  scale_x_continuous(breaks = seq(-8,8, by=2), limits = c(-8,8))+
  # scale_y_log10()+
  xlab("Higher Euclidean pairwise distances          Higher hyperbolic pairwise distances") +
  ylab("Minimal distance to center within pair") +
  my_theme


ggsave("plots/pairwise_distances_per_distance_to_center.png", width = 8, height = 6)


plot_data <- data.table(distance_hyperbolic = as.numeric(dist_hyperbolic),
                        distance_euclidean = as.numeric(dist_euclidean))
plot_data <- plot_data[!is.na(distance_hyperbolic)]
cor(plot_data$distance_euclidean, plot_data$distance_hyperbolic)
mean(plot_data$distance_hyperbolic - plot_data$distance_euclidean)
var(plot_data$distance_hyperbolic)
var(plot_data$distance_euclidean)

ggplot(plot_data, aes(x = distance_hyperbolic, y = distance_euclidean)) +
  stat_density_2d(bins = 20, 
    aes(fill = after_stat(level)),
    geom = "polygon",
    contour = TRUE
  ) +
  scale_fill_gradientn(
    colors = c("#FFFFFF", "#E0F7F7", "#80DFDF", "#0090CC", "#003F88"),
    name = "Density",
    guide = guide_colorbar(barwidth = 7, barheight = 1),
    labels = function(x) ifelse(x == 0, "0", sub("^0\\.", ".", format(x, digits = 2)))
  ) + 
  scale_x_continuous(labels = make_label_fn(2))+
  xlab("Hyperbolic Distance") +
  ylab("Euclidean Distance") +
  my_theme



ggsave("plots/distances_compared.png", width = 6, height = 6)


dist_hyperbolic <- matrix(NA, ncol = nrow(res_hyperbolic$embeddings), 
                          nrow = nrow(res_hyperbolic$embeddings))
# Calculate pairwise distances
dist_hyperbolic <- PdLP(t(as.matrix(res_hyperbolic$embeddings[,])),
     t(as.matrix(res_hyperbolic$embeddings[,])))
dist_euclidean <- as.matrix(dist(res_euclidean$embeddings))

mds_coords <- cmdscale(dist_hyperbolic, k = 2)
fit <- procrustes(Y = mds_coords, X= res_euclidean$embeddings, scale = T)
mds_points <- data.frame(fit$Yrot)
# mds_points <- data.frame(mds_coords)
names(mds_points)<- names(points_data)[1:2]
a <- ggplot() +
  geom_point(data = mds_points, aes(x = x, y = y, color =people_information_cut$party),  alpha = 0.5) +
  # geom_point(aes(x = 0, y = 0), size = 3, shape =4,stroke = 1) +
  scale_color_manual(values = c("#74658B","#00AEF3","#E81B23"), "Party Affiliation")+
  coord_fixed() +
  theme_void() +
  labs(caption = "(a) Hyperbolic Space") + 
  theme(plot.title = element_text(hjust = 0.5, size = 15), legend.text=element_text(size=15),
        legend.position = "n") + 
  theme(plot.caption = element_text(hjust = 0.5, vjust = 1, 
                                    size = 16))  


b <- ggplot() +
  geom_point(data = points_data_euclidean, aes(x = x, y = y, color =people_information_cut$party),  alpha = 0.5) +
  scale_color_manual(values = c("#74658B","#00AEF3","#E81B23"), "Party Affiliation")+
  coord_fixed() +
  # labs(title = "Positions on the Poincaré Disk") +
  theme_void() +
  labs(caption = "(b) Euclidean Space") + 
  theme(plot.title = element_text(hjust = 0, size = 15), legend.title=element_text(size=15), 
        legend.text=element_text(size=15),
        legend.position = c(.895, .063)) + 
  theme(plot.caption = element_text(hjust = 0.5, vjust = 1, 
                                    size = 16))  


a | b

ggsave("plots/positions_comparison_projected.png", width = 12, height = 6.2)


included_euclidean <- sqrt(points_data_euclidean$x^2+ points_data_euclidean$y^2) < 0.001520298 

# points_data_euclidean_plot$distance_euclidean <- sqrt(res_euclidean$embeddings[,1]^2+ res_euclidean$embeddings[,2]^2)
points_data_euclidean_plot$distance_euclidean <- sqrt(res_euclidean$embeddings[,1]^2+ res_euclidean$embeddings[,2]^2)

points_data_euclidean_plot$alpha <- points_data_euclidean_plot$distance_euclidean <0.1

a <- ggplot(points_data_euclidean_plot, aes(x = distance_euclidean, y = distance_hyperbolic)) +
  geom_point(aes(color = party), alpha = 0.5, size = 1) +
  scale_color_manual(values = c("#74658B","#00AEF3","#E81B23"), "Party Affiliation")+
  xlab("Euclidean distance to center") +
  ylab("Hyperbolic distance to center") +
  geom_segment(aes(x = 0.1, xend = 0.1, y = 0, yend = 1),size = 0.8,
               linetype = "dashed") +
  geom_segment(aes(x = 0, xend = 0.1, y = 1, yend = 1),size = 0.8,
               linetype = "dashed") +
  scale_x_continuous(expand = c(0, 0), labels = make_label_fn(2)) +
  scale_y_continuous(expand = c(0, 0)) + 
  my_theme + 
  # xlim(c(0,8))+
  labs(caption = "(a) Distance to center of all units") + 
  theme(legend.position = "top", plot.caption = element_text(hjust = 0, vjust = 1, 
                                    size = 15)) + 
  theme(plot.title = element_text(hjust = 0.5, size = 15), legend.title =element_text(size=15),
          legend.text=element_text(size=15)) +
  guides(alpha = "none")

a

points_data_euclidean_plot_tmp <- points_data_euclidean_plot[distance_euclidean<0.1]
points_data_euclidean_plot_tmp[order(distance_euclidean)]

# points_tmp <- points_data_euclidean_plot_tmp[person_name %in% c("John F. Kennedy",
#                                                   "Lyndon B. Johnson",
#                                                   "Eugene McCarthy",
#                                                   "Robert F. Kennedy",
#                                                   "Henry M. Jackson",
#                                                   "George Wallace",
#                                                   "Hubert Humphrey", 
#                                                   "Richard Nixon")]

set.seed(1233)
points_data_euclidean_plot_tmp$nudge <- 0.016
points_data_euclidean_plot_tmp$nudge[rank(points_data_euclidean_plot_tmp$distance_euclidean)%%2 ==1] <- -0.015

points_data_euclidean_plot_tmp$person_name[order(points_data_euclidean_plot_tmp$distance_hyperbolic)]


b <- ggplot(points_data_euclidean_plot_tmp, aes(x = distance_euclidean, y = distance_hyperbolic)) +
  geom_point(aes(color = party), size = 2, alpha = 0.5) +
  scale_color_manual(values = c("#00AEF3","#E81B23"), "Party Affiliation")+
  xlab("Euclidean distance to center") +
  ylab("Hyperbolic distance to center") +
  geom_segment(aes(x = 0.1, xend = 0.1, y = 0, yend = 1),size = 0.8,
               linetype = "dashed") +
  geom_segment(aes(x = 0.045, xend = 0.1, y = 1, yend = 1),size = 0.8,
               linetype = "dashed") +
  scale_x_continuous(expand = c(0, 0), labels = make_label_fn(2)) +
  scale_y_continuous(expand = c(0, 0), labels = make_label_fn(2)) + 
  my_theme + 
  labs(caption = "(b) Distance to center of units close to \n     the center of the Poincaré disk") + 
  theme(legend.position = "top",
        plot.caption = element_text(hjust = 0, vjust = 1,
                                    size = 15)) +
  geom_text_repel(
    arrow = arrow(length = unit(0.05, "inches")),
    nudge_x =points_data_euclidean_plot_tmp$nudge,              
    box.padding = 0.25,
    data = points_data_euclidean_plot_tmp[distance_euclidean<0.1], 
    aes(x = distance_euclidean, y = distance_hyperbolic,label =person_name),
    point.padding = 0.1,
    max.overlaps = Inf
  )+
  guides(color = "none")
  



(a | b)+ plot_layout(guides = "collect") & 
  theme(legend.position = "top")

ggsave("plots/positions_distance_center.png", width = 9, height = 5.5)



points_data$party <- people_information_cut$party

circle_data_small <- data.frame(
  x = cos(seq(0, 2 * pi, length.out = 1000))*0.5,
  y = sin(seq(0, 2 * pi, length.out = 1000))*0.5
)

points_data$included <- points_data_euclidean_plot$distance_euclidean <0.1
points_data$alpha <- points_data$included
points_data$alpha[points_data$included] <- 1
points_data$alpha[!points_data$included] <- 0.1
set.seed(1243)

c <- ggplot() +
  geom_point(data = points_data[points_data_euclidean_plot$distance_hyperbolic <1],
             aes(x = x, y = y, color =party,alpha = alpha) ) +
  geom_path(data = circle_data_small, aes(x = x, y = y), color = "grey", linewidth = 1, lty = 2) +
  geom_point(aes(x = 0, y = 0), size = 2,  stroke = 1.5  ,shape =4, color = "#f5d57d") +
  scale_color_manual(values = c("#74658B","#00AEF3","#E81B23"), "Party Affiliation")+
  coord_fixed() +
  theme_void() +
  geom_text_repel(
    arrow = arrow(length = unit(0.05, "inches")),
    box.padding = 0.25,
    data = points_data_euclidean_plot_tmp[distance_euclidean<0.1],
    aes(x = x, y = y,label =person_name),
    point.padding = 0.1,
    max.overlaps = Inf
  )+
  labs(caption = "(b) Units on the Poincaré disk with \n        hyperbolic distance to center < 1") +
  theme(plot.title = element_text(hjust = 0.5, size = 15), legend.text=element_text(size=15),
        legend.position = c(.885, .1)) +
  theme(plot.caption = element_text(hjust = 0.5, vjust = 1,
                                    size = 16))  +
  guides(color = "none", alpha = "none")

c

# c <- ggplot() +
#   geom_point(data = points_data[points_data$included], 
#              aes(x = x, y = y, color =party)) +
#   geom_path(data = circle_data_small, aes(x = x, y = y), color = "grey", linewidth = 1, lty = 2) + 
#   geom_point(aes(x = 0, y = 0), size = 2,  stroke = 1.5  ,shape =4, color = "#f5d57d") +
#   scale_color_manual(values = c("#00AEF3","#E81B23"), "Party Affiliation")+
#   coord_fixed() +
#   theme_void() +
#   geom_text_repel(
#     arrow = arrow(length = unit(0.05, "inches")),
#     box.padding = 0.25,
#     data = points_data_euclidean_plot_tmp[distance_euclidean<0.1], 
#     aes(x = x, y = y,label =person_name),
#     point.padding = 0.1,
#     max.overlaps = Inf
#   )+
#   labs(caption = "(b) Units on the Poincaré disk with \n        Euclidean distance to center < .1") + 
#   theme(plot.title = element_text(hjust = 0.5, size = 15), legend.text=element_text(size=15),
#         legend.position = c(.885, .1)) + 
#   theme(plot.caption = element_text(hjust = 0.5, vjust = 1, 
#                                     size = 16))  +
#   guides(color = "none", alpha = "none")



(a | c)+ plot_layout(guides = "collect") & 
  theme(legend.position = "top")


ggsave("plots/positions_distance_center_alt.png", width = 8.5, height = 5.5)

# (a | b | c)+ plot_layout(guides = "collect") & 
#   theme(legend.position = "top")
# ggsave("plots/positions_distance_center.png", width = 12, height = 5.5)



# 
# value <-  0.19
# # Create a data frame for the unit circle (Poincaré disk boundary)
# circle_data_small <- data.frame(
#   x = cos(seq(0, 2 * pi, length.out = 1000))*value,
#   y = sin(seq(0, 2 * pi, length.out = 1000))*value
# )

# 
# dist_hyperbolic <- PdLP(t(as.matrix(res_hyperbolic$embeddings[,])),
#                         t(as.matrix(res_hyperbolic$embeddings[,])))
# diag(dist_hyperbolic) <- Inf
# dist_euclidean <- as.matrix(dist(res_euclidean$embeddings))
# diag(dist_euclidean) <- Inf
# dist_mat <- dist_hyperbolic
# labels <- people_information_cut$party
# k <- 5
# local_average <- function(labels, dist_mat,k = 10) {
#   entropies <- sapply(1:length(labels), function(i, dist_mat) {
#    neighbor_labels <- labels[rank(dist_mat[i, ]) <= k]
#     p <- mean(neighbor_labels == labels[i])
#     return(p)
#     # q <- 1 - p
#     # if (p == 0 || q == 0) return(0)
#     # -p * log(p) - q * log(q)
#   }, dist_mat = dist_mat)
#   mean(entropies)
# }
# 
# k_vals <- 1:20
# local_entropy_euclidean <- c()
# local_entropy_hyperbolic <- c()
# for(k in k_vals){
#   local_entropy_euclidean[k] <- local_average(dist_mat = dist_euclidean,
#                                                   labels = people_information_cut$party, k = k)
#   local_entropy_hyperbolic[k] <- local_average(dist_mat = dist_hyperbolic,
#                                                    labels = people_information_cut$party, k = k)
# }
# 
# plot_data <- data.table(x = k_vals,
#                         local_entropy_hyperbolic = local_entropy_hyperbolic, 
#                         local_entropy_euclidean = local_entropy_euclidean)
# plot_data <- melt.data.table(plot_data,id.vars = "x")
# 
# ggplot(plot_data, aes(x = x, y = value, color = variable))+
#   geom_line() +
#   my_theme +
#   scale_color_manual("Latent Space Type",values = c("black", "grey"),
#                      labels = c("Hyperbolic", "Euclidean")) +
#   ylab("Average Local Entropy")+
#   xlab("Neighborhood Size")
# 
# ggsave("plots/est_sparsity_hyperbolic_euclidean_local_comp.png", width =5, height = 5)


# Prediction ----

probabilities_hyperbolic <- get_prob_hyperedges(actors_per_hyperedge = data_test$actors_per_hyperedge,
                                                embeddings = res_hyperbolic$embeddings,
                                                p = res_hyperbolic$arguments$p, beta = 1,
                                                sparsity =  res_hyperbolic$sparsity,euclidean = F)

probabilities_hyperbolic35 <- get_prob_hyperedges(actors_per_hyperedge = data_test$actors_per_hyperedge,
                                                embeddings = res_hyperbolic_35$embeddings,
                                                p = res_hyperbolic_35$arguments$p, beta = 1,
                                                sparsity =  res_hyperbolic_35$sparsity,euclidean = F)

probabilities_hyperbolic45 <- get_prob_hyperedges(actors_per_hyperedge = data_test$actors_per_hyperedge,
                                                embeddings = res_hyperbolic_45$embeddings,
                                                p = res_hyperbolic_45$arguments$p, beta = 1,
                                                sparsity =  res_hyperbolic_45$sparsity,euclidean = F)


probabilities_hyperbolic_alt <- get_prob_hyperedges(actors_per_hyperedge = data_test$actors_per_hyperedge,
                                                    embeddings = res_hyperbolic_sens$embeddings,
                                                    p = res_hyperbolic_sens$arguments$p,
                                                    beta = 1,
                                                    sparsity =  res_hyperbolic_sens$sparsity,euclidean = F)

probabilities_euclidean <- get_prob_hyperedges(actors_per_hyperedge = data_test$actors_per_hyperedge,
                                               embeddings = res_euclidean$embeddings,
                                               p = res_euclidean$arguments$p, beta = 1,
                                               sparsity = res_euclidean$sparsity,euclidean = T)


prediction_data <- data.table(euclidean  = as.vector(probabilities_euclidean),
                              hyperbolic = as.vector(probabilities_hyperbolic),
                              hyperbolic35 = as.vector(probabilities_hyperbolic35),
                              hyperbolic45 = as.vector(probabilities_hyperbolic45),
                              hyperbolic_alt = as.vector(probabilities_hyperbolic_alt),
                              outcome = data_test$outcome,
                              length = data_test$lengths, 
                              weights = data_test$weights)


prediction_data_per_length <- split.data.frame(prediction_data,prediction_data$length)

tmp_colors <-  c("black", "#666666")
l <- 1
plotlist <- list()
plotlist_sens <- list()
plotlist_control <- list()
for(i in 1:length(prediction_data_per_length)){
  # i <- 1
  df <- prediction_data_per_length[[i]]
  pr_hyperbolic <- roc.curve(curve = TRUE,
                             scores.class1 = prediction_data_per_length[[i]]$hyperbolic[prediction_data_per_length[[i]]$outcome ==0],
                            scores.class0 =  prediction_data_per_length[[i]]$hyperbolic[prediction_data_per_length[[i]]$outcome ==1])
  
  pr_hyperbolic35 <- roc.curve(curve = TRUE,
                             scores.class1 = prediction_data_per_length[[i]]$hyperbolic35[prediction_data_per_length[[i]]$outcome ==0],
                             scores.class0 =  prediction_data_per_length[[i]]$hyperbolic35[prediction_data_per_length[[i]]$outcome ==1])
  
  pr_hyperbolic45 <- roc.curve(curve = TRUE,
                               scores.class1 = prediction_data_per_length[[i]]$hyperbolic45[prediction_data_per_length[[i]]$outcome ==0],
                               scores.class0 =  prediction_data_per_length[[i]]$hyperbolic45[prediction_data_per_length[[i]]$outcome ==1])
  
  
  pr_euclidean <- roc.curve(curve = TRUE, sorted = FALSE, 
                            scores.class1 = prediction_data_per_length[[i]]$euclidean[prediction_data_per_length[[i]]$outcome ==0],
                           scores.class0 =  prediction_data_per_length[[i]]$euclidean[prediction_data_per_length[[i]]$outcome ==1])
  pr_hyperbolic_sens <- roc.curve(curve = TRUE, sorted = FALSE, 
                                  scores.class1 = prediction_data_per_length[[i]]$hyperbolic_alt[prediction_data_per_length[[i]]$outcome ==0],
                                 scores.class0 =  prediction_data_per_length[[i]]$hyperbolic_alt[prediction_data_per_length[[i]]$outcome ==1])

  rocs_tmp <- rbind(
    data.frame(recall = pr_hyperbolic$curve[,1],
               precision = pr_hyperbolic$curve[,2], group = "Hyperbolic"),
    data.frame(recall = pr_euclidean$curve[,1],
               precision = pr_euclidean$curve[,2], group = "Euclidean")
  )
  rocs_tmp$group <- factor(rocs_tmp$group, levels = c("Hyperbolic", "Euclidean"))
  
  rocs_tmp_sens <- rbind(
    data.frame(recall = pr_hyperbolic$curve[,1],
               precision = pr_hyperbolic$curve[,2], group = "p = -20"),
    data.frame(recall = pr_hyperbolic_sens$curve[,1],
               precision = pr_hyperbolic_sens$curve[,2], group = "p = -25")
  )
  rocs_tmp_sens$group <- factor(rocs_tmp_sens$group, levels = c("p = -20", "p = -25"))
  
  rocs_tmp_control <- rbind(
    data.frame(recall = pr_hyperbolic$curve[,1],
               precision = pr_hyperbolic$curve[,2], group = "n = 40"),
    data.frame(recall = pr_hyperbolic45$curve[,1],
               precision = pr_hyperbolic45$curve[,2], group = "n = 45"),
    data.frame(recall = pr_hyperbolic35$curve[,1],
               precision = pr_hyperbolic35$curve[,2], group = "n = 35")
  )

  format(0.1, trim = TRUE)
  sub("^0", "",0.1)
  
  plotlist[[l]] <-  ggplot(rocs_tmp, aes(x = recall, y = precision, color = factor(group),
                                         lty = factor(group))) +
    my_theme +
    xlab("1 - Specificity") +
    ylab("Recall") +
    geom_line(lwd = 0.6) +
    scale_x_continuous(labels = make_label_fn(2))+
    scale_y_continuous(labels = make_label_fn(2))+
    scale_color_manual("       AUC",values = tmp_colors,
                          label = c(paste0(sub("^0", "",round(pr_hyperbolic$auc, 2)),": Hyperbolic"),
                                    paste0(sub("^0", "",round(pr_euclidean$auc, 2)),": Euclidean"))) +
    scale_linetype_manual("       AUC",values = c("solid","dashed"),
                          label = c(paste0(sub("^0", "",round(pr_hyperbolic$auc, 2)),": Hyperbolic"),
                                    paste0(sub("^0", "",round(pr_euclidean$auc, 2)),": Euclidean"))) +
    theme(plot.title =  element_text(hjust = 0.5, size = 15),
          legend.position = c(.8, .3))
  
  
  
  plotlist_sens[[l]] <-  ggplot(rocs_tmp_sens, aes(x = recall, y = precision, 
                                                   color = factor(group),
                                                   lty = factor(group))) +
    my_theme +
    xlab("1 - Specificity") +
    ylab("Recall") +
    geom_line(lwd = 0.6) +
    scale_x_continuous(labels = make_label_fn(2))+
    scale_y_continuous(labels = make_label_fn(2))+
    scale_color_manual("      AUC",values = tmp_colors,
                          label = c(paste0(sub("^0", "",round(pr_hyperbolic$auc, 2)),": p = -20"),
                                    paste0(sub("^0", "",round(pr_hyperbolic_sens$auc, 2)),": p = -25"))) +
    scale_linetype_manual("      AUC",values = c("solid","dashed"),
                          label = c(paste0(sub("^0", "",round(pr_hyperbolic$auc, 2)),": p = -20"),
                                    paste0(sub("^0", "",round(pr_hyperbolic_sens$auc, 2)),": p = -25"))) +
    theme(plot.title =  element_text(hjust = 0.5, size = 15),
          legend.position = c(.8, .3))
  
  plotlist_control[[l]] <-  ggplot(rocs_tmp_control, aes(x = recall, y = precision, 
                                                         color = factor(group), 
                                                         lty = factor(group))) +
    my_theme +
    xlab("1 - Specificity") +
    ylab("Recall") +
    geom_line(lwd = 0.6) +
    scale_x_continuous(labels = make_label_fn(2))+
    scale_y_continuous(labels = make_label_fn(2))+
    scale_color_manual("      AUC",values = c(tmp_colors,"grey80"),
                          label = c(paste0(sub("^0", "",round(pr_hyperbolic35$auc, 2)),": n = 35"),
                                    paste0(sub("^0", "",round(pr_hyperbolic$auc,2)),": n = 40"), 
                                    paste0(sub("^0", "",round(pr_hyperbolic45$auc, 2)),": n = 45"))) +
    scale_linetype_manual("      AUC",values = c("solid","dashed","dotdash"),
                          label = c(paste0(sub("^0", "",round(pr_hyperbolic35$auc, 2)),": n = 35"),
                                    paste0(sub("^0", "",round(pr_hyperbolic$auc,2)),": n = 40"), 
                                    paste0(sub("^0", "",round(pr_hyperbolic45$auc, 2)),": n = 45"))) +
    theme(plot.title =  element_text(hjust = 0.5, size = 15),
          legend.position = c(.8, .3))
  

  l <- l+1
  
  pr_hyperbolic <- pr.curve(curve = TRUE, sorted = FALSE, 
                            scores.class1 = prediction_data_per_length[[i]]$hyperbolic[prediction_data_per_length[[i]]$outcome ==0],
                                       scores.class0 =  prediction_data_per_length[[i]]$hyperbolic[prediction_data_per_length[[i]]$outcome ==1])
  pr_hyperbolic35 <- pr.curve(curve = TRUE, sorted = FALSE, 
                            scores.class1 = prediction_data_per_length[[i]]$hyperbolic35[prediction_data_per_length[[i]]$outcome ==0],
                            scores.class0 =  prediction_data_per_length[[i]]$hyperbolic35[prediction_data_per_length[[i]]$outcome ==1])
  pr_hyperbolic45 <- pr.curve(curve = TRUE, sorted = FALSE, 
                              scores.class1 = prediction_data_per_length[[i]]$hyperbolic45[prediction_data_per_length[[i]]$outcome ==0],
                              scores.class0 =  prediction_data_per_length[[i]]$hyperbolic45[prediction_data_per_length[[i]]$outcome ==1])
  
  
  
  pr_euclidean <- pr.curve(curve = TRUE, sorted = FALSE, scores.class1 = prediction_data_per_length[[i]]$euclidean[prediction_data_per_length[[i]]$outcome ==0],
                            scores.class0 =  prediction_data_per_length[[i]]$euclidean[prediction_data_per_length[[i]]$outcome ==1])
  pr_hyperbolic_sens <- pr.curve(curve = TRUE, sorted = FALSE, 
                                 scores.class1 = prediction_data_per_length[[i]]$hyperbolic_alt[prediction_data_per_length[[i]]$outcome ==0],
                            scores.class0 =  prediction_data_per_length[[i]]$hyperbolic_alt[prediction_data_per_length[[i]]$outcome ==1])
  
  rocs_tmp <- rbind(
    data.frame(recall = pr_hyperbolic$curve[,1],
               precision = pr_hyperbolic$curve[,2], group = "Hyperbolic"),
    data.frame(recall = pr_euclidean$curve[,1],
               precision = pr_euclidean$curve[,2], group = "Euclidean")
  )
  rocs_tmp$group <- factor(rocs_tmp$group, levels = c("Hyperbolic", "Euclidean"))
  rocs_tmp_sens <- rbind(
    data.frame(recall = pr_hyperbolic$curve[,1],
               precision = pr_hyperbolic$curve[,2], group = "p = -20"),
    data.frame(recall = pr_hyperbolic_sens$curve[,1],
               precision = pr_hyperbolic_sens$curve[,2], group = "p = -25")
  )
  rocs_tmp_sens$group <- factor(rocs_tmp_sens$group, levels = c("p = -20", "p = -25"))
  
  rocs_tmp_control <- rbind(
    data.frame(recall = pr_hyperbolic$curve[,1],
               precision = pr_hyperbolic$curve[,2], group = "n = 40"),
    data.frame(recall = pr_hyperbolic45$curve[,1],
               precision = pr_hyperbolic45$curve[,2], group = "n = 45"),
    data.frame(recall = pr_hyperbolic35$curve[,1],
               precision = pr_hyperbolic35$curve[,2], group = "n = 35")
  )
  
  
  
  plotlist[[l]] <- ggplot(rocs_tmp, aes(x = recall, y = precision, color = group, lty = group)) +
    my_theme +
    xlab("Recall") +
    ylab("Precision") +
    scale_x_continuous(labels = make_label_fn(2))+
    scale_y_continuous(labels = make_label_fn(2))+
    scale_color_manual("       AUC",values = tmp_colors,
                          label = c(paste0(sub("^0", "",round(pr_hyperbolic$auc.integral, 2)),": Hyperbolic"),
                                    paste0(sub("^0", "",round(pr_euclidean$auc.integral, 2)),": Euclidean"))) +
    scale_linetype_manual("       AUC",values = c("solid","dashed"),
                          label = c(paste0(sub("^0", "",round(pr_hyperbolic$auc.integral, 2)),": Hyperbolic"),
                                 paste0(sub("^0", "",round(pr_euclidean$auc.integral, 2)),": Euclidean"))) +
    geom_line(lwd = 0.6) +
    theme(plot.title =  element_text(hjust = 0.5, size = 15),
          legend.position = c(.8, .3))
  
  plotlist_sens[[l]] <- ggplot(rocs_tmp_sens, aes(x = recall, y = precision, 
                                                  color = group, lty = group)) +
    my_theme +
    xlab("Recall") +
    ylab("Precision") +
    scale_x_continuous(labels = make_label_fn(2))+
    scale_y_continuous(labels = make_label_fn(2))+
    scale_color_manual("      AUC",values = tmp_colors,
                          label = c(paste0(sub("^0", "",round(pr_hyperbolic$auc.integral, 2)),": p = -20"),
                                    paste0(sub("^0", "",round(pr_hyperbolic_sens$auc.integral, 2)),": p = -25"))) +
    
    scale_linetype_manual("      AUC",values = c("solid","dashed"),
                          label = c(paste0(sub("^0", "",round(pr_hyperbolic$auc.integral, 2)),": p = -20"),
                                    paste0(sub("^0", "",round(pr_hyperbolic_sens$auc.integral, 2)),": p = -25"))) +
    geom_line(lwd = 0.6) +
    theme(plot.title =  element_text(hjust = 0.5, size = 15),
          legend.position = c(.8, .3))
  
  

  
  plotlist_control[[l]] <-    ggplot(rocs_tmp_control, aes(x = recall, y = precision, 
                                                           color = group,
                                                           lty = group)) +
    my_theme +
    xlab("Recall") +
    ylab("Precision") +
    scale_x_continuous(labels = make_label_fn(2))+
    scale_y_continuous(labels = make_label_fn(2))+
    scale_color_manual("      AUC",values = c(tmp_colors,"grey80"),
                          label = c(paste0(sub("^0", "",round(pr_hyperbolic35$auc.integral, 2)),": n = 35"),
                                    paste0(sub("^0", "",round(pr_hyperbolic$auc.integral, 2)),": n = 40"), 
                                    paste0(sub("^0", "",round(pr_hyperbolic45$auc.integral, 2)),": n = 45"))) +
    scale_linetype_manual("      AUC",values = c("solid","dashed","dotdash"),
                          label = c(paste0(sub("^0", "",round(pr_hyperbolic35$auc.integral, 2)),": n = 35"),
                                    paste0(sub("^0", "",round(pr_hyperbolic$auc.integral, 2)),": n = 40"), 
                                    paste0(sub("^0", "",round(pr_hyperbolic45$auc.integral, 2)),": n = 45"))) +
    geom_line(lwd = 0.6) +
    theme(plot.title =  element_text(hjust = 0.5, size = 15),
          legend.position = c(.8, .3))
  
  
  l <- l+1
}


title_2 <- wrap_elements(grid::textGrob("2", gp = grid::gpar(fontsize = 14)))
title_3 <- wrap_elements(grid::textGrob("3", gp = grid::gpar(fontsize = 14)))
title_4 <- wrap_elements(grid::textGrob("4", gp = grid::gpar(fontsize = 14)))

row_1 <- (title_2 |title_3 |title_4)

row_2 <- ((plotlist[[2]] + theme(legend.position = c(0.65, 0.8))| 
             plotlist[[4]] + theme(legend.position = c(0.36, 0.2))| 
             plotlist[[6]]+ theme(legend.position = c(0.4, 0.2)) ) & 
            theme(legend.background = element_rect(fill = "transparent", color = "transparent"),
                  legend.key = element_rect(fill = "transparent", color = "transparent"))  )

row_3 <- ((plotlist[[1]]| 
             plotlist[[3]] | 
             plotlist[[5]] ) & 
            theme(legend.position = c(0.6, 0.2), 
                  legend.background = element_rect(fill = "transparent", color = "transparent"),
                  legend.key = element_rect(fill = "transparent", color = "transparent"))  )

(row_1/ row_2/ row_3) +   plot_layout(heights = c(0.1,1,1)) + 
  plot_annotation(title = "Size of Hyperedges",
                  theme = theme(plot.title = element_text(hjust = 0.5)))

ggsave(filename = "plots/roc_pr.png", width = 8.5, height = 7)

row_2 <- ((plotlist_sens[[2]] + theme(legend.position = c(0.65, 0.8))| 
             plotlist_sens[[4]] + theme(legend.position = c(0.36, 0.2))| 
             plotlist_sens[[6]]+ theme(legend.position = c(0.4, 0.2)) ) & 
            theme(legend.background = element_rect(fill = "transparent", color = "transparent"),
                  legend.key = element_rect(fill = "transparent", color = "transparent"))  )

row_3 <- ((plotlist_sens[[1]]| 
             plotlist_sens[[3]] | 
             plotlist_sens[[5]] ) & 
            theme(legend.position = c(0.6, 0.2), 
                  legend.background = element_rect(fill = "transparent", color = "transparent"),
                  legend.key = element_rect(fill = "transparent", color = "transparent"))  )

(row_1/ row_2/ row_3) +   plot_layout(heights = c(0.1,1,1)) + 
  plot_annotation(title = "Size of Hyperedges",
                  theme = theme(plot.title = element_text(hjust = 0.5)))


ggsave(filename = "plots/roc_pr_sens.png", width = 8.5, height = 7)


row_2 <- ((plotlist_control[[2]] + theme(legend.position = c(0.65, 0.8))| 
             plotlist_control[[4]] + theme(legend.position = c(0.36, 0.2))| 
             plotlist_control[[6]]+ theme(legend.position = c(0.4, 0.2)) ) & 
            theme(legend.background = element_rect(fill = "transparent", color = "transparent"),
                  legend.key = element_rect(fill = "transparent", color = "transparent"))  )

row_3 <- ((plotlist_control[[1]]| 
             plotlist_control[[3]] | 
             plotlist_control[[5]] ) & 
            theme(legend.position = c(0.6, 0.2), 
                  legend.background = element_rect(fill = "transparent", color = "transparent"),
                  legend.key = element_rect(fill = "transparent", color = "transparent"))  )

(row_1/ row_2/ row_3) +   plot_layout(heights = c(0.1,1,1)) + 
  plot_annotation(title = "Size of Hyperedges",
                  theme = theme(plot.title = element_text(hjust = 0.5)))


ggsave(filename = "plots/roc_pr_control.png", width = 8.5, height = 7)


# Other plots for the Supplement ---- 
plot_data <- data.frame(est = res_hyperbolic$sparsity_per_fit[,1],
                        possible_sizes = factor(possible_sizes[res_hyperbolic$sparsity_per_fit[,2]]))
plot_data_sens <- data.frame(est = res_hyperbolic_sens$sparsity_per_fit[,1],
                             possible_sizes = factor(possible_sizes[res_hyperbolic_sens$sparsity_per_fit[,2]]))

plot_data_all <- rbind(cbind(plot_data,type = "p = -20"),cbind(plot_data_sens,type =  "p = -25"))

ggplot(plot_data_all, aes(x = possible_sizes, y = est, fill = type))+
  geom_boxplot() +
  my_theme +
  scale_fill_manual("",values = c("grey", "white")) +
  scale_y_continuous(labels = make_label_fn(1))+
  ylab(expression(hat(alpha)[" "*k]))+
  xlab("k")+
  theme(legend.position = c(0.75,0.95))


ggsave("plots/est_sparsity_hyperbolic_comp.png", width = 6, height = 3)


plot_data <- data.frame(est = res_hyperbolic$sparsity_per_fit[,1],
                        possible_sizes = factor(possible_sizes[res_hyperbolic$sparsity_per_fit[,2]]))
plot_data_sens <- data.frame(est = res_euclidean$sparsity_per_fit[,1],
                             possible_sizes = factor(possible_sizes[res_euclidean$sparsity_per_fit[,2]]))

plot_data_all <- rbind(cbind(plot_data,type = "Hyperbolic"),cbind(plot_data_sens,type =  "Euclidean"))

ggplot(plot_data_all, aes(x = possible_sizes, y = est, fill = type))+
  geom_boxplot() +
  my_theme +
  scale_y_continuous(labels = make_label_fn(1))+
  scale_fill_manual("",values = c("grey", "white")) +
  ylab(expression(hat(alpha)[" "*k]))+
  xlab("k")+
  theme(legend.position = c(0.75,0.95))


ggsave("plots/est_sparsity_hyperbolic_euclidean_robust_comp.png", width = 6, height = 3)


plot_data <- data.frame(est = res_hyperbolic_35$sparsity_per_fit[,1],
                        possible_sizes = factor(possible_sizes[res_hyperbolic_35$sparsity_per_fit[,2]]))
plot_data_sens <- data.frame(est = res_hyperbolic_45$sparsity_per_fit[,1],
                             possible_sizes = factor(possible_sizes[res_hyperbolic_45$sparsity_per_fit[,2]]))
plot_data_org <- data.frame(est = res_hyperbolic$sparsity_per_fit[,1],
                             possible_sizes = factor(possible_sizes[res_hyperbolic$sparsity_per_fit[,2]]))

plot_data_all <- rbind(cbind(plot_data,type = "n = 35"),
                       cbind(plot_data_sens,type =  "n = 45"), 
                       cbind(plot_data_org,type =  "n = 40"))


ggplot(plot_data_all, aes(x = possible_sizes, y = est, fill = type))+
  geom_boxplot() +
  my_theme +
  scale_y_continuous(labels = make_label_fn(1))+
  scale_fill_manual("",values = c("grey", "white", "black")) +
  ylab(expression(hat(alpha)[" "*k]))+
  xlab("k")+
  theme(legend.position = c(0.75,0.95))

ggsave("plots/est_sparsity_control.png", width = 3, height = 3)


ggplot(plot_data_org, aes(x = possible_sizes, y = est))+
  geom_boxplot(fill = "grey") +
  scale_y_continuous(labels = make_label_fn(1))+
  my_theme +
  ylab(expression(hat(alpha)[" "*k]))+
  xlab("k")

ggsave("plots/est_sparsity_hyperbolic.png", width = 3, height = 3)


plot_data <- data.frame(est = res_euclidean$sparsity_per_fit[,1],
                        possible_sizes =
                          factor(possible_sizes[res_euclidean$sparsity_per_fit[,2]]))

ggplot(plot_data, aes(x = possible_sizes, y = est))+
  geom_boxplot(fill = "grey") +
  my_theme +
  scale_y_continuous(labels = make_label_fn(1))+
  ylab(expression(hat(alpha)[" "*k]))+
  xlab("k")

ggsave("plots/est_sparsity_euclidean.png", width = 3, height = 3)


data_tmp <- data.table(res_hyperbolic$llhs_per_fit)
names(data_tmp) <- c("value", "iteration", "id")
data_tmp$geometry <- "Hyperbolic"
data_tmp_euclidean <- data.table(res_euclidean$llhs_per_fit)
names(data_tmp_euclidean) <- c("value", "iteration", "id")
data_tmp_euclidean$geometry <- "Euclidean"

plot_data <- rbind(data_tmp, data_tmp_euclidean)
label_tmp <- rep("",max(data_tmp$iteration))
label_tmp[c(1,seq(10,100, 10))] <- c(1,seq(10,100, 10))
plot_data <- plot_data[,.(max_value = max(value),
                          min_value = min(value), mean_value = mean(value)),
                       by = .(iteration, geometry)]

ggplot(plot_data[iteration>1], aes(x =iteration, ymin = -min_value, ymax = -max_value,fill = geometry))+
  geom_ribbon(alpha = 0.2) +
  geom_line(aes(y = -mean_value, color = geometry)) +
  my_theme +
  # scale_x_discrete(labels = label_tmp) +
  scale_fill_manual("",values = c("grey50", "black")) +
  scale_color_manual("",values = c("grey50", "black")) +
  ylab(expression(-hat("\u2113")*(Lambda)))+
  xlab("Iteration")+
  theme(legend.position = c(0.85,0.2))


ggsave("plots/est_robust_comp.png", width = 5, height = 5)



data_tmp <- data.table(res_hyperbolic$llhs_per_fit)
names(data_tmp) <- c("value", "iteration", "id")
data_tmp$type <- "n = 40"
data_tmp_euclidean <- data.table(res_hyperbolic_35$llhs_per_fit)
names(data_tmp_euclidean) <- c("value", "iteration", "id")
data_tmp_euclidean$type <- "n = 35"
data_tmp_euclidean_sens <- data.table(res_hyperbolic_45$llhs_per_fit)
names(data_tmp_euclidean_sens) <- c("value", "iteration", "id")
data_tmp_euclidean_sens$type <- "n = 45"

plot_data <- rbind(data_tmp, data_tmp_euclidean,data_tmp_euclidean_sens)
label_tmp <- rep("",max(data_tmp$iteration))
label_tmp[c(1,seq(10,100, 10))] <- c(1,seq(10,100, 10))
plot_data <- plot_data[,.(max_value = max(value),
                          min_value = min(value), mean_value = mean(value)),
                       by = .(iteration, type)]

ggplot(plot_data[iteration>1], aes(x =iteration, ymin = -min_value, ymax = -max_value,fill = type, linetype = type))+
  geom_ribbon(alpha = 0.2) +
  geom_line(aes(y = -mean_value, color = type)) +
  my_theme +
  # scale_x_discrete(labels = label_tmp) +
  scale_fill_manual("Number of controls",values = c("gray30", "black","gray80")) +
  scale_color_manual("Number of controls",values = c("gray30", "black","gray80")) +
  scale_linetype_manual("Number of controls",values = c("dotdash","solid", "dashed")) +
  ylab("Negative Log-Likelihood")+
  xlab("Iteration")+
  # guides(linetype = "none") + 
  theme(legend.position = c(0.8,0.2))

ggsave("plots/est_robust_llh_controls_comp.png", width = 5, height = 5)

colours <- c("#0072B2","#E69F00", "#009E73")

data_tmp <- data.table(res_hyperbolic$sparsity_per_iteration)
data_tmp$iteration <- 1:length(data_tmp$V1)
data_tmp <- melt.data.table(data_tmp,id.vars = c("iteration"))
data_tmp_euclidean <- data.table(res_euclidean$sparsity_per_iteration)
data_tmp_euclidean$iteration <- 1:length(data_tmp_euclidean$V1)
data_tmp_euclidean <- melt.data.table(data_tmp_euclidean,id.vars = c("iteration"))

data_tmp_euclidean$type <- "Euclidean"
data_tmp$type <- "Hyperbolic"
data_tmp_all <- rbind(data_tmp, data_tmp_euclidean)
data_tmp_all$type <- factor(data_tmp_all$type, levels = c("Hyperbolic","Euclidean"))
data_tmp_all$value <- data_tmp_all$value/2
a <- ggplot(data_tmp_all, aes(x = iteration, y = value, color = variable, lty = type))+
  geom_line() +
  my_theme +
  labs(caption = "(a) Sparsity Estimates")+
  scale_linetype_manual("", values = c("solid","dotdash"))+ 
  scale_color_manual(" ",values = colours,
                     labels = c(expression(alpha[2]),
                                expression(alpha[3]),
                                expression(alpha[4]))) +
  ylab("Estimate")+
  xlab("Iteration") + 
  scale_y_continuous(labels = make_label_fn(1)) + 
  theme(plot.caption = element_text(hjust = 0.5, vjust = 1, 
                                    size = 16))  
  


# ggsave("plots/est_sparsity.png", width = 5, height = 5)

plot_hyperbolic <- data.table(cbind(value = res_hyperbolic$llh_per_iteration,
                                    iteration = 1:length(res_hyperbolic$llh_per_iteration)))
plot_hyperbolic$geometry <- "Hyperbolic"

plot_euclidean <- data.table(cbind(value = res_euclidean$llh_per_iteration,
                                   iteration = 1:length(res_euclidean$llh_per_iteration)))
plot_euclidean$geometry <- "Euclidean"

plot_full <- rbind(plot_hyperbolic,plot_euclidean)
plot_full$geometry <- factor(plot_full$geometry, levels = c("Hyperbolic", "Euclidean"))

b <- ggplot(plot_full[iteration>1], 
       aes(x =iteration, y = -value, color = geometry))+
  geom_line() +
  scale_color_manual("",values = c("black", "grey50")) +
  my_theme +
  labs(caption = "(b) Approximate Negative Log-Likelihood")+
  ylab(TeX("$-\\hat{\u2113}(\\Lambda^{(t)})$"))+
  xlab("Iteration") + 
  theme(plot.caption = element_text(hjust = 0.5, vjust = 1, 
                                    size = 16))  
#+ theme(legend.position = c(0.85,0.2))

# ggsave("plots/est_llh.png", width = 5, height = 5)


a | b

ggsave("plots/est_sparsity_llh.png", width = 10, height = 5)



llh_per_iteration <- do.call("rbind", mapply(
  x = res_sensitivity,
  y = as.list(seq_along(res_sensitivity)),
  FUN = function(x, y) cbind(x$llh_per_iteration, id = y, iteration = 1:length(x$llh_per_iteration)),
  SIMPLIFY = FALSE
))

sparsity_per_iteration <- do.call("rbind", mapply(
  x = res_sensitivity,
  y = as.list(seq_along(res_sensitivity)),
  FUN = function(x, y) {
    melt(as.data.table(cbind(x$sparsity_per_iteration, 
                             id = y, iteration = 1:nrow(x$sparsity_per_iteration))), id.vars = c("id","iteration"))
  },
  SIMPLIFY = FALSE
))
levels(sparsity_per_iteration$variable) <- c("alpha_2", "alpha_3", "alpha_4")

data_tmp <- data.table(llh_per_iteration)
names(data_tmp) <- c("value", "id", "iteration")
label_tmp <- rep("",max(data_tmp$iteration))
label_tmp[c(1,seq(10,100, 10))] <- c(1,seq(10,100, 10))

plot_data <- data_tmp[,.(max_value = max(value),
                         min_value = min(value), mean_value = mean(value)),
                      by = .(iteration)]

b <- ggplot(plot_data[iteration>1], 
       aes(x =iteration, ymin = -min_value, ymax = -max_value))+
  geom_ribbon(alpha = 0.2) +
  geom_line(aes(y = -mean_value)) +
  my_theme +
  labs(caption = "(b) Approximate Negative Log-Likelihood")+
  ylab(TeX("$-\\hat{\u2113}(\\Lambda^{(t)})$"))+
  xlab("Iteration")+
  theme(legend.position = c(0.85,0.2)) + 
  theme(plot.caption = element_text(hjust = 0.5, vjust = 1, 
                                    size = 16))  
# ggsave("plots/est_robust_sensitivity.png", width = 5, height = 5)

colours <- c("#0072B2","#E69F00", "#009E73")

data_tmp <- data.table(sparsity_per_iteration)
# Correct just that alpha is defined half in the paper than in the implementation 
data_tmp$value <- data_tmp$value/2
plot_data <- data_tmp[,.(max_value = max(value),
                         min_value = min(value), mean_value = mean(value)),
                      by = .(iteration,variable)]




a <- ggplot(plot_data, aes(x = iteration,  ymin = min_value, ymax = max_value,
                      by = variable))+
  geom_ribbon(aes(fill = variable), data = plot_data, alpha = 0.2) +
  geom_line(aes(y = mean_value, color = variable), data = plot_data) +
  my_theme +
  labs(caption = "(a) Sparsity Estimates")+
  scale_color_manual(" ",values = colours,
                     labels = c(expression(alpha[2]),
                                expression(alpha[3]),
                                expression(alpha[4]))) +
  scale_fill_manual(" ",values = colours,
                    labels = c(expression(alpha[2]),
                               expression(alpha[3]),
                               expression(alpha[4]))) +
  ylab("Estimate")+
  xlab("Iteration")  + 
  scale_y_continuous(labels = make_label_fn(1)) + 
  theme(plot.caption = element_text(hjust = 0.5, vjust = 1, 
                                    size = 16))  
  # theme(legend.position = c(0.9, 0.4))

a | b

ggsave("plots/est_sensitivity.png", width = 10, height = 5)



