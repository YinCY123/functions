plot_branch <- function(cds = cds, 
        color_by = "Pseudotime",
        shape_by = NULL,
        shape_values = NULL,
        size = 2,
        brewer = "Java", 
        direction = 1,
        ...){
        # loading reqiured package
        library(magrittr)
        library(ggplot2)
        library(MetBrewer)

        # extract minimum span tree (MST)
        mst <- reducedDimK(cds) %>% t %>% as.data.frame()
        edge_list <- minSpanningTree(cds) %>% t %>% 
                igraph::get.edgelist() %>% 
                as.data.frame()
        
        mst_df <- data.frame(
            x = mst[edge_list$V1, 1],
            y = mst[edge_list$V1, 2],
            xend = mst[edge_list$V2, 1],
            yend = mst[edge_list$V2, 2]
        )

        # extract point data
        cell_meta <- pData(cds) %>% as.data.frame() %>% tibble::rownames_to_column("barcodes")
        coords <- reducedDimS(cds) %>% t %>% 
                as.data.frame %>% 
                tibble::rownames_to_column("barcodes") %>% 
                magrittr::set_colnames(c("barcodes", "x", "y"))

        plot_df <- dplyr::left_join(cell_meta, coords, by = "barcodes")


        # generate the base plot
        p <- ggplot(data = plot_df, aes(x = x, y = y)) +
                geom_segment(data = mst_df, aes(x = x, y = y, xend = xend, yend = yend)) +
                scale_x_continuous(name = "Component 1", expand = c(0,0)) +
                scale_y_continuous(name = "Component 2", expand = c(0,0)) +
                theme(panel.background = element_blank(), 
                        panel.border = element_rect(fill = NA), 
                        ...)

        # point and shape
        if(!is.null(shape_by)){
                p <- p + geom_point(aes(color = !!sym(color_by), shape = !!sym(shape_by)), size = size)
        }else{
                p <- p + geom_point(aes(color = !!sym(color_by)), size = size)
        }

        # color scale
        if(class(plot_df[[color_by]]) %in% c("numeric", "integer")){
                p <- p + scale_color_met_c(name = brewer, direction = direction)
        }else{
                p <- p + scale_colour_met_d(name = brewer, direction = direction)
        }

        return(p)
}
