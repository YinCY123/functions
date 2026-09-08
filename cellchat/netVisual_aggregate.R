netVisual_aggregate <- function (object, signaling, signaling.name = NULL, color.use = NULL, 
          thresh = 0.05, vertex.receiver = NULL, sources.use = NULL, 
          targets.use = NULL, idents.use = NULL, top = 1, remove.isolate = FALSE, 
          vertex.weight = 1, vertex.weight.max = NULL, vertex.size.max = NULL, 
          weight.scale = TRUE, edge.weight.max = NULL, edge.width.max = 8, 
          layout = c("circle", "hierarchy", "chord", "spatial"), pt.title = 12, 
          title.space = 6, vertex.label.cex = 0.8, sample.use = NULL, 
          alpha.image = 0.15, point.size = 1.5, group = NULL, cell.order = NULL, 
          small.gap = 1, big.gap = 10, scale = FALSE, reduce = -1, 
          show.legend = FALSE, legend.pos.x = 20, legend.pos.y = 20, 
          return_data = FALSE,
          ...) 
{
  layout <- match.arg(layout)
  if (is.null(vertex.weight)) {
    vertex.weight <- as.numeric(table(object@idents))
  }
  if (is.null(vertex.size.max)) {
    if (length(unique(vertex.weight)) == 1) {
      vertex.size.max <- 5
    }
    else {
      vertex.size.max <- 15
    }
  }
  pairLR <- searchPair(signaling = signaling, pairLR.use = object@LR$LRsig, 
                       key = "pathway_name", matching.exact = T, pair.only = T)
  if (is.null(signaling.name)) {
    signaling.name <- signaling
  }
  net <- object@net
  pairLR.use.name <- dimnames(net$prob)[[3]]
  pairLR.name <- intersect(rownames(pairLR), pairLR.use.name)
  pairLR <- pairLR[pairLR.name, ]
  prob <- net$prob
  pval <- net$pval
  prob[pval > thresh] <- 0
  if (length(pairLR.name) > 1) {
    pairLR.name.use <- pairLR.name[apply(prob[, , pairLR.name], 
                                         3, sum) != 0]
  }
  else {
    pairLR.name.use <- pairLR.name[sum(prob[, , pairLR.name]) != 
                                     0]
  }
  if (length(pairLR.name.use) == 0) {
    stop(paste0("There is no significant communication of ", 
                signaling.name))
  }
  else {
    pairLR <- pairLR[pairLR.name.use, ]
  }
  nRow <- length(pairLR.name.use)
  prob <- prob[, , pairLR.name.use]
  pval <- pval[, , pairLR.name.use]
  if (length(dim(prob)) == 2) {
    prob <- replicate(1, prob, simplify = "array")
    pval <- replicate(1, pval, simplify = "array")
  }
  if (layout == "hierarchy") {
    prob.sum <- apply(prob, c(1, 2), sum)
    if (is.null(edge.weight.max)) {
      edge.weight.max = max(prob.sum)
    }
    par(mfrow = c(1, 2), ps = pt.title)
    netVisual_hierarchy1(prob.sum, vertex.receiver = vertex.receiver, 
                         sources.use = sources.use, targets.use = targets.use, 
                         remove.isolate = remove.isolate, top = top, color.use = color.use, 
                         vertex.weight = vertex.weight, vertex.weight.max = vertex.weight.max, 
                         vertex.size.max = vertex.size.max, weight.scale = weight.scale, 
                         edge.weight.max = edge.weight.max, edge.width.max = edge.width.max, 
                         title.name = NULL, vertex.label.cex = vertex.label.cex, 
                         ...)
    netVisual_hierarchy2(prob.sum, vertex.receiver = setdiff(1:nrow(prob.sum), 
                                                             vertex.receiver), sources.use = sources.use, targets.use = targets.use, 
                         remove.isolate = remove.isolate, top = top, color.use = color.use, 
                         vertex.weight = vertex.weight, vertex.weight.max = vertex.weight.max, 
                         vertex.size.max = vertex.size.max, weight.scale = weight.scale, 
                         edge.weight.max = edge.weight.max, edge.width.max = edge.width.max, 
                         title.name = NULL, vertex.label.cex = vertex.label.cex, 
                         ...)
    graphics::mtext(paste0(signaling.name, " signaling pathway network"), 
                    side = 3, outer = TRUE, cex = 1, line = -title.space)
    gg <- recordPlot()
  }
  else if (layout == "circle") {
    prob.sum <- apply(prob, c(1, 2), sum)
    gg <- netVisual_circle(prob.sum, sources.use = sources.use, 
                           targets.use = targets.use, idents.use = idents.use, 
                           remove.isolate = remove.isolate, top = top, color.use = color.use, 
                           vertex.weight = vertex.weight, vertex.weight.max = vertex.weight.max, 
                           vertex.size.max = vertex.size.max, weight.scale = weight.scale, 
                           edge.weight.max = edge.weight.max, edge.width.max = edge.width.max, 
                           title.name = paste0(signaling.name, " signaling pathway network"), 
                           vertex.label.cex = vertex.label.cex, ...)
  }
  else if (layout == "spatial") {
    prob.sum <- apply(prob, c(1, 2), sum)
    if (vertex.weight == "incoming") {
      if (length(slot(object, "netP")$centr) == 0) {
        stop("Please run `netAnalysis_computeCentrality` to compute the network centrality scores! ")
      }
      vertex.weight = object@netP$centr[[signaling]]$indeg
    }
    else if (vertex.weight == "outgoing") {
      if (length(slot(object, "netP")$centr) == 0) {
        stop("Please run `netAnalysis_computeCentrality` to compute the network centrality scores! ")
      }
      vertex.weight = object@netP$centr[[signaling]]$outdeg
    }
    coordinates <- object@images$coordinates
    labels <- object@idents
    meta.t <- object@meta
    meta.t$labels <- labels
    gg <- netVisual_spatial(prob.sum, coordinates = coordinates, 
                            meta = meta.t, sample.use = sample.use, alpha.image = alpha.image, 
                            point.size = point.size, sources.use = sources.use, 
                            targets.use = targets.use, idents.use = idents.use, 
                            remove.isolate = remove.isolate, top = top, color.use = color.use, 
                            vertex.weight = vertex.weight, vertex.weight.max = vertex.weight.max, 
                            vertex.size.max = vertex.size.max, weight.scale = weight.scale, 
                            edge.weight.max = edge.weight.max, edge.width.max = edge.width.max, 
                            title.name = paste0(signaling.name, " signaling pathway network"), 
                            vertex.label.cex = vertex.label.cex, ...)
  }
  else if (layout == "chord") {
    prob.sum <- apply(prob, c(1, 2), sum)
    gg <- netVisual_chord_cell_internal(prob.sum, color.use = color.use, 
                                        sources.use = sources.use, targets.use = targets.use, 
                                        remove.isolate = remove.isolate, group = group, 
                                        cell.order = cell.order, lab.cex = vertex.label.cex, 
                                        small.gap = small.gap, big.gap = big.gap, scale = scale, 
                                        reduce = reduce, title.name = paste0(signaling.name, 
                                                                             " signaling pathway network"), show.legend = show.legend, 
                                        legend.pos.x = legend.pos.x, legend.pos.y = legend.pos.y)
  }
  if(return_data){
    return(prob.sum)
  }else{
    return(gg)
  }
}
