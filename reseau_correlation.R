library(igraph)
library(ggraph)
library(ggplot2)
library(dplyr)

graph_correlation <- function(pairs){
  
  colnames(pairs) <- c("from","to","corr")
  
  # Construire le graphe
  edges <- pairs[, c("from","to")]
  all_vars <- unique(c(edges$from, edges$to))
  
  G <- graph_from_data_frame(edges, directed = FALSE, vertices = all_vars)
  
  # composantes connexes
  groups_membership <- components(G)$membership
  groups_list <- split(names(groups_membership), groups_membership)
  
  # choisir représentant basé sur corrélation moyenne
  representatives <- sapply(groups_list, function(group){
    
    if(length(group) == 1) return(group)
    
    sub_pairs <- pairs %>%
      filter(from %in% group & to %in% group)
    
    # symétriser
    sub_pairs_sym <- bind_rows(
      sub_pairs,
      sub_pairs %>% transmute(from = to, to = from, corr = corr)
    )
    
    mean_corr <- sub_pairs_sym %>%
      group_by(from) %>%
      summarise(mean_corr = mean(corr), .groups = "drop")
    
    mean_corr$from[which.max(mean_corr$mean_corr)]
  })
  
  # afficher groupes
  print(groups_list)
  cat("\nReprésentants:\n")
  print(unname(representatives))
  
  # plot
  colors <- rainbow(length(groups_list))
  vertex_colors <- colors[groups_membership]
  
  g <- ggraph(G, layout = "fr")

    p <- g +
    geom_edge_link(width = 0.8, alpha = 0.6) +
    geom_node_point(aes(color = factor(groups_membership)), size = 4) +
    geom_node_text(aes(label = name), repel = TRUE, size = 3) +
    scale_color_manual(values = colors) +
    theme_void(paper = "white")

    print(p)

    ggsave("correlation_network.png", p, width = 20, height = 16)
  
  return(
    representatives = unname(representatives)
  )
}