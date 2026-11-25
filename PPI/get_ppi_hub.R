get_ppi_hub <- function(g, top = 50, ...){
    # loading required package
    suppressPackageStartupMessages(require(tidygraph))
    suppressPackageStartupMessages(require(igraph))
    suppressPackageStartupMessages(require(ggraph))
    
    g <- g %>% 
        mutate(alpha = centrality_alpha(weights = .E()$combined_score), 
            authority = centrality_authority(weights = .E()$combined_score), 
            betweenness = centrality_betweenness(weights = .E()$combined_score), 
            degree = centrality_degree(weights = .E()$combined_score), 
            closeness = centrality_closeness(weights = .E()$combined_score), 
            eigen = centrality_closeness(weights = .E()$combined_score), 
            hub = centrality_hub(weights = .E()$combined_score), 
            pagerank = centrality_pagerank(weights = .E()$combined_score))

    df <- g %>% activate(nodes) %>% as.data.frame()
    methods <- df %>% colnames() %>% .[-1]
    
    hub_list <- lapply(methods, function(x){
        df %>% dplyr::arrange(!!sym(x)) %>% head(top) %>% dplyr::pull(name)
    })
    names(hub_list) <- methods
    
    return(hub_list)
}
