plot_ridge <- function(cds, 
    x = "Pseudotime",
    y = "groups", 
    fill = "groups",
    levels = NULL,
    brewer = "Java",
    fill_direction = 1,
    ...){
        # loading reqiured package
        library(magrittr)
        library(monocle)
        library(ggplot2)
        library(MetBrewer)
        library(ggridges)
        library(rlang)

        # extract data from cds object
        cell_meta <- pData(cds) %>% 
            as.data.frame() %>% 
            tibble::rownames_to_column("barcodes") %>% 
            tibble::as_tibble()
        coords <- reducedDimS(cds) %>% t %>% 
            as.data.frame() %>% 
            tibble::rownames_to_column("barcodes") %>% 
            magrittr::set_colnames(c("barcodes", "Dimention-1", "Dimention-2"))

        plot_df <- dplyr::left_join(cell_meta, coords, by = "barcodes")

        # ridge plot
        # order levels
        if(is.null(levels)){
            plot_df[[fill]] <- plot_df[[fill]]
        }else{
            plot_df[[fill]] <- factor(plot_df[[fill]], levels = levels)
        }


        p <- ggplot(data = plot_df, aes(x = !!sym(x), y = !!sym(y))) +
            geom_density_ridges(aes(fill = !!sym(fill))) +
            scale_fill_met_d(name = brewer, direction = fill_direction) +
            labs(x = "Pseudotime", 
                y = NULL, 
                title = "Cell distribution along pseudotime") +
            scale_x_continuous(expand = c(0,0)) +
            scale_y_discrete(expand = c(0,0)) +
            theme(panel.background = element_blank(), 
                panel.border = element_rect(fill = NA),
                ...)
        return(p)
    }

plot_ridge(cds = cds, 
    fill = "subtype", 
    y = "subtype",
    brewer = "Peru1",
    # levels = c("N+", "N-"), 
    legend.position = "none")


ls("package:MetBrewer")

?scale_fill_met_d

?geom_segment
base_bone <- mst_df %>% ggplot() +
    geom_segment(aes(x = x,y = y,xend = xend, yend = yend))

library(ggridges)
plot_df %>% head
plot_df %>% 
    ggplot(aes(Pseudotime, y = groups)) +
    geom_density_ridges(aes(fill = groups), linewidth = 0.2) +
    scale_fill_brewer(palette = "Set2") +
    theme(legend.position = 'none', 
        panel.background = element_rect(fill = NA), 
        axis.line = element_line())
?scale_fill_brewer
