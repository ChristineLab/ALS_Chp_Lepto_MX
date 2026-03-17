rm(list=ls())
library(igraph)
library(ggraph)
library(Matrix)
library(tidyverse)

setwd("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig1_global/pando_cmb")
create_network_from_vectors <- function(vector_list) {
  # --- 1. Error Handling ---
  if (!is.list(vector_list)) {
    stop("Input must be a list of vectors.")
  }
  if (any(sapply(vector_list, function(x) !is.character(x) && !is.numeric(x) ))) {
    stop("Vectors in the list must contain only character or numeric elements (node names).")
  }
  if (is.null(names(vector_list))) {
    stop("The list must have named elements (vector names = node names).")
  }
  
  # --- 2. Create Edge List ---
  # Initialize an empty data frame to store edges.
  edge_list <- data.frame(from = character(), to = character(), stringsAsFactors = FALSE)
  
  # Iterate through each vector in the list.
  for (node_name in names(vector_list)) {
    connected_nodes <- vector_list[[node_name]]
    
    # Handle empty vectors (nodes with no connections)
    if (length(connected_nodes) > 0) {
      #Create temporary data frame
      temp_df <- data.frame(from = rep(node_name, length(connected_nodes)),
                            to = connected_nodes,
                            stringsAsFactors = FALSE)
      
      edge_list <- rbind(edge_list, temp_df)
    } else {
      # Add the node even if it has no outgoing connections, to ensure it appears in the graph.
      # No action needed here, as vertices with no edges are handled automatically by igraph.
    }
  }
  
  
  # --- 3. Create igraph Object ---
  #Use igraph to generate network
  library(igraph)
  graph <- graph_from_data_frame(edge_list, directed = TRUE) # Or directed = FALSE if appropriate
  
  return(list(network = graph, dataframe = edge_list))
}

## from pando 
sparse_covcor <- function(x, y=NULL) {
  if (!is(x, "dgCMatrix")) stop("x should be a dgCMatrix")
  if (is.null(y)) {
    n <- nrow(x)
    muX <- colMeans(x)
    covmat <- (as.matrix(crossprod(x)) - n * tcrossprod(muX)) / (n-1)
    sdvec <- sqrt(diag(covmat))
    cormat <- covmat / tcrossprod(sdvec)
    return(list(cov=covmat, cor=cormat))
  } else {
    if (!is(y, "dgCMatrix")) stop("y should be a dgCMatrix")
    if (nrow(x) != nrow(y)) stop("x and y should have the same number of rows")
    n <- nrow(x)
    muY <- colMeans(y)
    muX <- colMeans(x)
    covmat <- (as.matrix(crossprod(x, y)) - n * tcrossprod(muX, muY)) / (n-1)
    sdvecX <- sqrt((colSums(x^2) - n*muX^2) / (n-1))
    sdvecY <- sqrt((colSums(y^2) - n*muY^2) / (n-1))
    cormat <- covmat / tcrossprod(sdvecX, sdvecY)
    return(list(cov=covmat, cor=cormat))
  }
}

sparse_cor <- function(
    x,
    y = NULL,
    method = 'pearson',
    allow_neg = TRUE,
    remove_na = TRUE,
    remove_inf = TRUE,
    ...
){
  if (method == 'pearson'){
    x <- Matrix(x, sparse=TRUE)
    if (!is.null(y)){
      y <- Matrix(y, sparse=TRUE)
    }
    corr_mat <- sparse_covcor(x, y)$cor
  } else if (method == 'spearman' & require(presto, quietly=TRUE)){
    xr <- Matrix(presto::rank_matrix(t(x))$X_ranked, sparse=TRUE)
    rownames(xr) <- rownames(x)
    colnames(xr) <- colnames(x)
    if (!is.null(y)){
      yr <- Matrix(presto::rank_matrix(t(y))$X_ranked, sparse=TRUE)
      rownames(yr) <- rownames(y)
      colnames(yr) <- colnames(y)
      y <- yr
    }
    corr_mat <- sparse_covcor(xr, y)$cor
  } else {
    x <- as.matrix(x)
    if (!is.null(y)){
      y <- as.matrix(y)
    }
    corr_mat <- stats::cor(x, y, method=method, ...)
  }
  if (remove_na){
    corr_mat[is.na(corr_mat)] <- 0
  }
  if (remove_inf){
    corr_mat[is.infinite(corr_mat)] <- 1
  }
  corr_mat <- Matrix(corr_mat, sparse=TRUE)
  if (!allow_neg){
    corr_mat[corr_mat < 0] <- 0
  }
  return(corr_mat)
}

get_umap <- function(
    x,
    n_pcs = 100,
    ...
){
  if (ncol(x)>100){
    pca_mat <- irlba::prcomp_irlba(x, n=n_pcs)$x
    rownames(pca_mat) <- rownames(x)
    x <- as.matrix(pca_mat)
  }
  umap_tbl <- uwot::umap(x, ...) %>%
    {colnames(.) <- c('UMAP_1', 'UMAP_2'); .} %>%
    as_tibble(rownames='gene')
  return(umap_tbl)
}

top_15_genes <- read.csv("top15_genes.csv")

pos_net <- readRDS("pos_reg.rds")
pos_net  <- pos_net[names(pos_net) %in% top_15_genes$variable]
pos_net <- unique(c(names(pos_net),unlist(pos_net)))

rna_data <- readRDS("muo_dataRNA.rds")
module_meata <- read.csv("module_meta.csv")

rna_assay = 'RNA'
rna_layer = 'data'

rna_expr <- t(LayerData(rna_data, assay=rna_assay, layer=rna_layer))

rna_expr <- rna_expr[, pos_net]
gene_cor <- sparse_cor(rna_expr)

gene_cor_df <- gene_cor %>%
  as_tibble(rownames='source') %>%
  pivot_longer(!source, names_to='target', values_to='corr')


gene_net <- module_meata %>%
  select(tf, target, everything()) %>%
  group_by(target) %>%
  left_join(gene_cor_df, by=c('tf'='source', 'target')) %>%
  {.$corr[is.na(.$corr)] <- 0; .}


gene_net <- gene_net[gene_net$tf %in% top_15_genes$variable,]


coex_mat <- gene_net %>%
  select(target, tf, estimate) %>%
  pivot_wider(names_from=tf, values_from=estimate, values_fill=0) %>%
  column_to_rownames('target') %>% as.matrix()


coex_umap <- get_umap(as.matrix(coex_mat))
coex_umap


library(tidygraph)
library(ggraph)

gene_graph <- as_tbl_graph(gene_net) %>%
  activate(edges) %>%
  mutate(from_node=.N()$name[from], to_node=.N()$name[to]) %>%
  mutate(dir=sign(estimate)) %>%
  activate(nodes) %>%
  mutate(centrality=centrality_pagerank()) %>%
  inner_join(coex_umap, by=c('name'='gene'))

no_legend <- function(){
  theme(
    legend.position = 'none'
  )
}

plot_network_graph.GRNData <- function(
    network = Network,
    graph = 'module_graph',
    layout = 'umap',
    edge_width = 0.2,
    edge_color = c('-1'='darkgrey', '1'='orange'),
    node_color = pals::magma(100),
    node_size = c(1,5),
    text_size = 10,
    color_nodes = TRUE,
    label_nodes = TRUE,
    color_edges = TRUE,
    label_nodes_sel = NULL   # <- new argument
){
  library(tidygraph)
  library(ggraph)
  
  gene_graph <- network
  
  has_umap <- 'UMAP_1' %in% colnames(as_tibble(activate(gene_graph, 'nodes')))
  if (layout == 'umap' & !has_umap){
    stop('No UMAP coordinates found, please run `get_network_graph()` first.')
  }
  
  if (layout == 'umap'){
    p <- ggraph(gene_graph, x = UMAP_1, y = UMAP_2)
  } else {
    p <- ggraph(gene_graph, layout = layout)
  }
  
  if (color_edges){
    p <- p + geom_edge_diagonal(aes(color = factor(dir)), width = edge_width) +
      scale_edge_color_manual(values = edge_color)
  } else {
    p <- p + geom_edge_diagonal(width = edge_width, color = edge_color[1])
  }
  
  if (color_nodes){
    p <- p + geom_node_point(aes(fill = centrality, size = centrality),
                             color = 'darkgrey', shape = 21) +
      scale_fill_gradientn(colors = node_color)
  } else {
    p <- p + geom_node_point(
      color = 'darkgrey', shape = 21, fill = 'lightgrey',
      size = node_size[1], stroke = 0.5
    )
  }
  
  # Label only selected nodes
  if (label_nodes && !is.null(label_nodes_sel)) {
    p <- p + geom_node_text(
      aes(label = ifelse(name %in% label_nodes_sel, name, "")),
      repel = TRUE, size = text_size / ggplot2::.pt, max.overlaps = 99999
    )
  } else if (label_nodes && is.null(label_nodes_sel)) {
    p <- p + geom_node_text(
      aes(label = name),
      repel = TRUE, size = text_size / ggplot2::.pt, max.overlaps = 99999
    )
  }
  
  p <- p + scale_size_continuous(range = node_size) +
    theme_void() + no_legend()
  
  return(p)
  
}


plot_network_graph.GRNData(gene_graph,label_nodes_sel = top_15_genes$variable)