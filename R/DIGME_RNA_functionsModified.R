

label_trueminus <- function(x){
  ifelse(sign(x) == 1, paste0( "\u2212", abs(x)), x)
}



# this is theme_clean but without weird border around facet
theme_clean_mod = function (base_size = 12, base_family = "sans") 
{
  (theme_foundation(base_size = base_size, base_family = base_family) + 
     theme(axis.line.x = element_line(colour = "black", size = 0.5, 
                                      linetype = "solid"), axis.line.y = element_line(colour = "black", 
                                                                                      size = 0.5, linetype = "solid"), axis.text = element_text(size = ceiling(base_size * 
                                                                                                                                                                 0.7), colour = "black"), axis.title = element_text(size = ceiling(base_size * 
                                                                                                                                                                                                                                     0.8)), panel.grid.minor = element_blank(), panel.grid.major.y = element_line(colour = "gray", 
                                                                                                                                                                                                                                                                                                                  linetype = "dotted"), panel.grid.major.x = element_blank(), 
           panel.background = element_blank(), panel.border = element_blank(), 
           strip.background = element_rect(linetype = 0), strip.text = element_text(), 
           strip.text.x = element_text(vjust = 0.5), strip.text.y = element_text(angle = -90), 
           legend.text = element_text(size = ceiling(base_size * 
                                                       0.9), family = "sans"), legend.title = element_text(size = base_size, 
                                                                                                           face = "bold", family = "sans"), legend.position = "right", 
           plot.background = element_rect(colour = "white"),
           plot.title = element_text(size = ceiling(base_size * 
                                                      1.1), face = "bold"), plot.subtitle = element_text(size = ceiling(base_size * 
                                                                                                                          1.05))))
}


theme_clean_mod_nodotlines = function (base_size = 12, base_family = "sans") 
{
  (theme_foundation(base_size = base_size, base_family = base_family) + 
     theme(axis.line.x = element_line(colour = "black", size = 0.5, 
                                      linetype = "solid"), axis.line.y = element_line(colour = "black", 
                                                                                      size = 0.5, linetype = "solid"), axis.text = element_text(size = ceiling(base_size * 
                                                                                                                                                                 0.7), colour = "black"), axis.title = element_text(size = ceiling(base_size * 
                                                                                                                                                                                                                                     0.8)), panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), panel.grid.major.x = element_blank(), 
           panel.background = element_blank(), panel.border = element_blank(), 
           strip.background = element_rect(linetype = 0), strip.text = element_text(), 
           strip.text.x = element_text(vjust = 0.5), strip.text.y = element_text(angle = -90), 
           legend.text = element_text(size = ceiling(base_size * 
                                                       0.9), family = "sans"), legend.title = element_text(size = base_size, 
                                                                                                           face = "bold", family = "sans"), legend.position = "right", 
           plot.background = element_rect(colour = "white"),
           plot.title = element_text(size = ceiling(base_size * 
                                                      1.1), face = "bold"), plot.subtitle = element_text(size = ceiling(base_size * 
                                                                                                                          1.05))))
}

# this is theme_clean but there is a panel border! 
theme_clean_mod2 = function (base_size = 12, base_family = "sans") 
{
  (theme_foundation(base_size = base_size, base_family = base_family) + 
     theme(axis.line.x = element_line(colour = "black", size = 0.5, 
                                      linetype = "solid"), axis.line.y = element_line(colour = "black", 
                                                                                      size = 0.5, linetype = "solid"), axis.text = element_text(size = ceiling(base_size * 
                                                                                                                                                                 0.7), colour = "black"), axis.title = element_text(size = ceiling(base_size * 
                                                                                                                                                                                                                                     0.8)), panel.grid.minor = element_blank(), panel.grid.major.y = element_line(colour = "gray", 
                                                                                                                                                                                                                                                                                                                  linetype = "dotted"), panel.grid.major.x = element_blank(), 
           panel.background = element_blank(), 
           strip.background = element_rect(linetype = 0), strip.text = element_text(), 
           strip.text.x = element_text(vjust = 0.5), strip.text.y = element_text(angle = -90), 
           legend.text = element_text(size = ceiling(base_size * 
                                                       0.9), family = "sans"), legend.title = element_text(size = base_size, 
                                                                                                           face = "bold", family = "sans"), legend.position = "right", 
           plot.background = element_rect(colour = "white"),
           plot.title = element_text(size = ceiling(base_size * 
                                                      1.1), face = "bold"), plot.subtitle = element_text(size = ceiling(base_size * 
                                                                                                                          1.05))))
}


# i for got what this is. 

theme_clean_mod3 = function (base_size = 12, base_family = "sans") 
{
  (theme_foundation(base_size = base_size, base_family = base_family) + 
     theme(axis.line.x = element_line(colour = "black", size = 0.5, 
                                      linetype = "solid"), axis.line.y = element_line(colour = "black", 
                                                                                      size = 0.5, linetype = "solid"), axis.text = element_text(size = ceiling(base_size * 
                                                                                                                                                                 0.7), colour = "black"), axis.title = element_text(size = ceiling(base_size * 
                                                                                                                                                                                                                                     0.8)), panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), panel.grid.major.x = element_blank(), 
           panel.background = element_blank(), panel.border = element_blank(), 
           strip.background = element_rect(linetype = 0), strip.text = element_text(), 
           strip.text.x = element_text(vjust = 0.5), strip.text.y = element_text(angle = -90), 
           legend.text = element_text(size = ceiling(base_size * 
                                                       0.9), family = "sans"), legend.title = element_text(size = base_size, 
                                                                                                           face = "bold", family = "sans"), legend.position = "right", 
           plot.background = element_rect(colour = "white"),
           plot.title = element_text(size = ceiling(base_size * 
                                                      1.1), face = "bold"), plot.subtitle = element_text(size = ceiling(base_size * 
                                                                                                                          1.05))))
}


# this is for volcano plot - smaller size gridlines, smaller plot margins
theme_clean_mod4 = function (base_size = 12, base_family = "sans") 
{
  (theme_foundation(base_size = base_size, base_family = base_family) + 
     theme(axis.line.x = element_line(colour = "black", size = 0.5, 
                    linetype = "solid"), axis.line.y = element_line(colour = "black", 
                               size = 0.5, linetype = "solid"), axis.text = element_text(size = ceiling(base_size *  0.7), colour = "black"), 
           axis.title = element_text(size = ceiling(base_size * 0.8)), 
           panel.grid.minor = element_blank(), 
           panel.grid.major.y = element_line(colour = "gray", size = 0.2, linetype = "dotted"), 
           panel.grid.major.x = element_blank(), 
           panel.background = element_blank(), panel.border = element_blank(), 
           strip.background = element_rect(linetype = 0), strip.text = element_text(), 
           strip.text.x = element_text(vjust = 0.5), strip.text.y = element_text(angle = -90), 
           legend.text = element_text(size = ceiling(base_size *  0.9), family = "sans"), 
            legend.title = element_text(size = base_size,    face = "bold", family = "sans"), 
           legend.position = "right", 
           plot.margin = margin(t = 0.5,  # Top margin
                                       r = 0.5,  # Right margin
                                       b = 0.5,  # Bottom margin
                                       l = 0.5) ,
           plot.background = element_rect(colour = "white"),
           plot.title = element_text(size = ceiling(base_size *   1.1), face = "bold"), 
           plot.subtitle = element_text(size = ceiling(base_size *   1.05))))
}







EnhancedVolcano2 = function (toptable, lab, x, y, selectLab = NULL, xlim = c(min(toptable[[x]], 
                                                                                 na.rm = TRUE) - 1.5, max(toptable[[x]], na.rm = TRUE) + 
                                                                               1.5), ylim = c(0, max(-log10(toptable[[y]]), na.rm = TRUE) + 
                                                                                                5), xlab = bquote(~Log[2] ~ "fold change"), ylab = bquote(~-Log[10] ~ 
                                                                                                                                                            italic(P)), axisLabSize = 18, title = "Volcano plot", subtitle = bquote(italic(EnhancedVolcano)), 
                             caption = paste0("total = ", nrow(toptable), " variables"), 
                             titleLabSize = 14, subtitleLabSize = 14, captionLabSize = 14, 
                             pCutoff = 1e-05, pCutoffCol = y, FCcutoff = 1, cutoffLineType = "longdash", 
                             cutoffLineCol = "black", cutoffLineWidth = 0.4, pointSize = 2, 
                             labSize = 5, labCol = "black", labFace = "plain", boxedLabels = FALSE, 
                             parseLabels = FALSE, shape = 19, shapeCustom = NULL, col = c("grey30", 
                                                                                          "forestgreen", "royalblue", "red2"), colCustom = NULL, 
                             colAlpha = 1/2, colGradient = NULL, colGradientBreaks = c(pCutoff, 
                                                                                       1), colGradientLabels = c("0", "1.0"), colGradientLimits = c(0, 
                                                                                                                                                    1), legendLabels = c("NS", expression(Log[2] ~ FC), 
                                                                                                                                                                         "p-value", expression(p - value ~ and ~ log[2] ~ FC)), 
                             legendPosition = "top", legendLabSize = 14, legendIconSize = 5, 
                             legendDropLevels = TRUE, encircle = NULL, encircleCol = "black", 
                             encircleFill = "pink", encircleAlpha = 3/4, encircleSize = 2.5, 
                             shade = NULL, shadeFill = "grey", shadeAlpha = 1/2, shadeSize = 0.01, 
                             shadeBins = 2, drawConnectors = FALSE, widthConnectors = 0.5, 
                             typeConnectors = "closed", endsConnectors = "first", lengthConnectors = unit(0.01, 
                                                                                                          "npc"), colConnectors = "grey10", max.overlaps = 15, 
                             maxoverlapsConnectors = NULL, min.segment.length = 0, directionConnectors = "both", 
                             arrowheads = TRUE, hline = NULL, hlineType = "longdash", 
                             hlineCol = "black", hlineWidth = 0.1, vline = NULL, vlineType = "longdash", 
                             vlineCol = "black", vlineWidth = 0.1, gridlines.major = FALSE, 
                             gridlines.minor = TRUE, border = "partial", borderWidth = 0.2, 
                             borderColour = "black", raster = FALSE) 
{
  if (!is.numeric(toptable[[x]])) {
    stop(paste(x, " is not numeric!", sep = ""))
  }
  if (!is.numeric(toptable[[pCutoffCol]])) {
    stop(paste(y, " is not numeric!", sep = ""))
  }
  if (raster) {
    has_ggrastr <- !is(try(find.package("ggrastr"), silent = TRUE), 
                       "try-error")
    if (has_ggrastr) {
      geom_point <- ggrastr::geom_point_rast
    }
    else {
      warning("raster disabled, required package \"ggrastr\" not installed")
    }
  }
  if (!is.null(maxoverlapsConnectors)) {
    max.overlaps <- maxoverlapsConnectors
  }
  i <- xvals <- yvals <- Sig <- NULL
  toptable <- as.data.frame(toptable)
  toptable$Sig <- "NS"
  toptable$Sig[(abs(toptable[[x]]) > FCcutoff)] <- "FC"
  toptable$Sig[(toptable[[pCutoffCol]] < pCutoff)] <- "P"
  toptable$Sig[(toptable[[pCutoffCol]] < pCutoff) & (abs(toptable[[x]]) > 
                                                       FCcutoff)] <- "FC_P"
  toptable$Sig <- factor(toptable$Sig, levels = c("NS", "FC", 
                                                  "P", "FC_P"))
  if (pCutoffCol != y) {
    pCutoff = max(toptable[which(toptable[pCutoffCol] <= 
                                   pCutoff), y])
  }
  if (min(toptable[[y]], na.rm = TRUE) == 0) {
    warning(paste("One or more p-values is 0.", "Converting to 10^-1 * current", 
                  "lowest non-zero p-value..."), call. = FALSE)
    toptable[which(toptable[[y]] == 0), y] <- min(toptable[which(toptable[[y]] != 
                                                                   0), y], na.rm = TRUE) * 10^-1
  }
  toptable$lab <- lab
  toptable$xvals <- toptable[[x]]
  toptable$yvals <- toptable[[y]]
  if (!is.null(selectLab)) {
    names.new <- rep(NA, length(toptable$lab))
    indices <- which(toptable$lab %in% selectLab)
    names.new[indices] <- toptable$lab[indices]
    toptable$lab <- names.new
  }
  th <- theme_clean_mod4(base_size = 15) + theme(legend.background = element_rect(), 
                                         plot.title = element_text(angle = 0, size = titleLabSize, margin=margin(t=40,b=-30, l=8) ,
                                                                   face = "bold", vjust = 1), plot.subtitle = element_text(angle = 0, margin=margin(t=40,b=-30, l=15),
                                                                                                                           size = subtitleLabSize, face = "plain", vjust = 1), 
                                         plot.caption = element_text(angle = 0, size = captionLabSize, 
                                                                     face = "plain", vjust = 1), axis.text.x = element_text(angle = 0, 
                                                                                                                            size = axisLabSize, vjust = 1), axis.text.y = element_text(angle = 0, 
                                                                                                                                                                                       size = axisLabSize, vjust = 0.5), axis.title = element_text(size = axisLabSize), 
                                         legend.position = legendPosition, legend.key = element_blank(), 
                                         legend.key.size = unit(0.5, "cm"), legend.text = element_text(size = legendLabSize), 
                                         title = element_text(size = legendLabSize), legend.title = element_blank())
  if (!is.null(colCustom) & !is.null(shapeCustom)) {
    plot <- ggplot(toptable, aes(x = xvals, y = -log10(yvals))) + 
      th + guides(colour = guide_legend(order = 1, override.aes = list(size = legendIconSize)), 
                  shape = guide_legend(order = 2, override.aes = list(size = legendIconSize))) + 
      geom_point(aes(color = factor(names(colCustom)), 
                     shape = factor(names(shapeCustom))), alpha = colAlpha, 
                 size = pointSize, na.rm = TRUE) + scale_color_manual(values = colCustom) + 
      scale_shape_manual(values = shapeCustom)
  }
  else if (!is.null(colCustom) & is.null(shapeCustom) & length(shape) == 
           1) {
    plot <- ggplot(toptable, aes(x = xvals, y = -log10(yvals))) + 
      th + guides(colour = guide_legend(order = 1, override.aes = list(size = legendIconSize)), 
                  shape = guide_legend(order = 2, override.aes = list(size = legendIconSize))) + 
      geom_point(aes(color = factor(names(colCustom))), 
                 alpha = colAlpha, shape = shape, size = pointSize, 
                 na.rm = TRUE) + scale_color_manual(values = colCustom) + 
      scale_shape_manual(guide = TRUE)
  }
  else if (!is.null(colCustom) & is.null(shapeCustom) & length(shape) == 
           4) {
    plot <- ggplot(toptable, aes(x = xvals, y = -log10(yvals))) + 
      th + guides(colour = guide_legend(order = 1, override.aes = list(size = legendIconSize)), 
                  shape = guide_legend(order = 2, override.aes = list(size = legendIconSize))) + 
      geom_point(aes(color = factor(names(colCustom)), 
                     shape = Sig), alpha = colAlpha, size = pointSize, 
                 na.rm = TRUE) + scale_color_manual(values = colCustom) + 
      scale_shape_manual(values = c(NS = shape[1], FC = shape[2], 
                                    P = shape[3], FC_P = shape[4]), labels = c(NS = legendLabels[1], 
                                                                               FC = legendLabels[2], P = legendLabels[3], FC_P = legendLabels[4]), 
                         guide = TRUE, drop = legendDropLevels)
  }
  else if (is.null(colCustom) & !is.null(shapeCustom)) {
    if (is.null(colGradient)) {
      plot <- ggplot(toptable, aes(x = xvals, y = -log10(yvals))) + 
        th + guides(colour = guide_legend(order = 1, 
                                          override.aes = list(size = legendIconSize)), 
                    shape = guide_legend(order = 2, override.aes = list(size = legendIconSize))) + 
        geom_point(aes(color = Sig, shape = factor(names(shapeCustom))), 
                   alpha = colAlpha, size = pointSize, na.rm = TRUE) + 
        scale_color_manual(values = c(NS = col[1], FC = col[2], 
                                      P = col[3], FC_P = col[4]), labels = c(NS = legendLabels[1], 
                                                                             FC = legendLabels[2], P = legendLabels[3], 
                                                                             FC_P = legendLabels[4]), drop = legendDropLevels) + 
        scale_shape_manual(values = shapeCustom)
    }
    else {
      plot <- ggplot(toptable, aes(x = xvals, y = -log10(yvals))) + 
        th + guides(shape = guide_legend(order = 2, 
                                         override.aes = list(size = legendIconSize))) + 
        geom_point(aes(color = Sig, shape = factor(names(shapeCustom))), 
                   alpha = colAlpha, size = pointSize, na.rm = TRUE) + 
        scale_colour_gradient(low = colGradient[1], 
                              high = colGradient[2], limits = colGradientLimits, 
                              breaks = colGradientBreaks, labels = colGradientLabels)
      scale_shape_manual(values = shapeCustom)
    }
  }
  else if (is.null(colCustom) & is.null(shapeCustom) & length(shape) == 
           1) {
    if (is.null(colGradient)) {
      plot <- ggplot(toptable, aes(x = xvals, y = -log10(yvals))) + 
        th + guides(colour = guide_legend(order = 1, 
                                          override.aes = list(shape = shape, size = legendIconSize))) + 
        geom_point(aes(color = Sig), alpha = colAlpha, 
                   shape = shape, size = pointSize, na.rm = TRUE) + 
        scale_color_manual(values = c(NS = col[1], FC = col[2], 
                                      P = col[3], FC_P = col[4]), labels = c(NS = legendLabels[1], 
                                                                             FC = legendLabels[2], P = legendLabels[3], 
                                                                             FC_P = legendLabels[4]), drop = legendDropLevels)
    }
    else {
      plot <- ggplot(toptable, aes(x = xvals, y = -log10(yvals))) + 
        th + geom_point(aes(color = yvals), alpha = colAlpha, 
                        shape = shape, size = pointSize, na.rm = TRUE) + 
        scale_colour_gradient(low = colGradient[1], 
                              high = colGradient[2], limits = colGradientLimits, 
                              breaks = colGradientBreaks, labels = colGradientLabels)
    }
  }
  else if (is.null(colCustom) & is.null(shapeCustom) & length(shape) == 
           4) {
    if (is.null(colGradient)) {
      plot <- ggplot(toptable, aes(x = xvals, y = -log10(yvals))) + 
        th + guides(colour = guide_legend(order = 1, 
                                          override.aes = list(shape = c(NS = shape[1], 
                                                                        FC = shape[2], P = shape[3], FC_P = shape[4]), 
                                                              size = legendIconSize))) + geom_point(aes(color = Sig, 
                                                                                                        shape = Sig), alpha = colAlpha, size = pointSize, 
                                                                                                    na.rm = TRUE) + scale_color_manual(values = c(NS = col[1], 
                                                                                                                                                  FC = col[2], P = col[3], FC_P = col[4]), labels = c(NS = legendLabels[1], 
                                                                                                                                                                                                      FC = legendLabels[2], P = legendLabels[3], FC_P = legendLabels[4]), 
                                                                                                                                       drop = legendDropLevels) + scale_shape_manual(values = c(NS = shape[1], 
                                                                                                                                                                                                FC = shape[2], P = shape[3], FC_P = shape[4]), 
                                                                                                                                                                                     guide = FALSE, drop = legendDropLevels)
    }
    else {
      plot <- ggplot(toptable, aes(x = xvals, y = -log10(yvals))) + 
        th + geom_point(aes(color = yvals, shape = Sig), 
                        alpha = colAlpha, size = pointSize, na.rm = TRUE) + 
        scale_colour_gradient(low = colGradient[1], 
                              high = colGradient[2], limits = colGradientLimits, 
                              breaks = colGradientBreaks, labels = colGradientLabels) + 
        scale_shape_manual(values = c(NS = shape[1], 
                                      FC = shape[2], P = shape[3], FC_P = shape[4]), 
                           guide = FALSE, drop = legendDropLevels)
    }
  }
  plot <- plot + xlab(xlab) + ylab(ylab) + xlim(xlim[1], xlim[2]) + 
    ylim(ylim[1], ylim[2]) + geom_vline(xintercept = c(-FCcutoff, 
                                                       FCcutoff), linetype = cutoffLineType, colour = cutoffLineCol, 
                                        size = cutoffLineWidth) + geom_hline(yintercept = -log10(pCutoff), 
                                                                             linetype = cutoffLineType, colour = cutoffLineCol, size = cutoffLineWidth)
  plot <- plot + labs(title = title, subtitle = subtitle, 
                      caption = caption)
  if (!is.null(vline)) {
    plot <- plot + geom_vline(xintercept = vline, linetype = vlineType, 
                              colour = vlineCol, size = vlineWidth)
  }
  if (!is.null(hline)) {
    plot <- plot + geom_hline(yintercept = -log10(hline), 
                              linetype = hlineType, colour = hlineCol, size = hlineWidth)
  }
  if (border == "full") {
    plot <- plot + theme(panel.border = element_rect(colour = borderColour, 
                                                     fill = NA, size = borderWidth))
  }
  else if (border == "partial") {
    plot <- plot + theme(axis.line = element_line(size = 1, 
                                                  colour = borderColour), panel.border = element_blank(), 
                         panel.background = element_blank())
  }
  else {
    stop("Unrecognised value passed to 'border'. Must be 'full' or 'partial'")
  }
  if (gridlines.major) {
    plot <- plot + theme(panel.grid.major = element_line(color = "gray", linetype = "dotted"))
  }
  else {
    plot <- plot + theme(panel.grid.major = element_blank())
  }
  if (gridlines.minor) {
    plot <- plot + theme(panel.grid.minor = element_line(color = "gray", linetype = "dotted"))
  }
  else {
    plot <- plot + theme(panel.grid.minor = element_blank())
  }
  if (!boxedLabels) {
    if (drawConnectors && is.null(selectLab)) {
      if (arrowheads) {
        arr <- arrow(length = lengthConnectors, type = typeConnectors, 
                     ends = endsConnectors)
      }
      else {
        arr <- NULL
      }
      plot <- plot + geom_text_repel(data = subset(toptable, 
                                                   toptable[[y]] < pCutoff & abs(toptable[[x]]) > 
                                                     FCcutoff), aes(label = subset(toptable, toptable[[y]] < 
                                                                                     pCutoff & abs(toptable[[x]]) > FCcutoff)[["lab"]]), 
                                     xlim = c(NA, NA), ylim = c(NA, NA), size = labSize, 
                                     segment.color = colConnectors, segment.size = widthConnectors, 
                                     arrow = arr, colour = labCol, fontface = labFace, 
                                     parse = parseLabels, na.rm = TRUE, direction = directionConnectors, 
                                     max.overlaps = max.overlaps, min.segment.length = min.segment.length)
    }
    else if (drawConnectors && !is.null(selectLab)) {
      if (arrowheads) {
        arr <- arrow(length = lengthConnectors, type = typeConnectors, 
                     ends = endsConnectors)
      }
      else {
        arr <- NULL
      }
      plot <- plot + geom_text_repel(data = subset(toptable, 
                                                   !is.na(toptable[["lab"]])), aes(label = subset(toptable, 
                                                                                                  !is.na(toptable[["lab"]]))[["lab"]]), xlim = c(NA, 
                                                                                                                                                 NA), ylim = c(NA, NA), size = labSize, segment.color = colConnectors, 
                                     segment.size = widthConnectors, arrow = arr, 
                                     colour = labCol, fontface = labFace, parse = parseLabels, 
                                     na.rm = TRUE, direction = directionConnectors, 
                                     max.overlaps = max.overlaps, min.segment.length = min.segment.length)
    }
    else if (!drawConnectors && !is.null(selectLab)) {
      plot <- plot + geom_text(data = subset(toptable, 
                                             !is.na(toptable[["lab"]])), aes(label = subset(toptable, 
                                                                                            !is.na(toptable[["lab"]]))[["lab"]]), size = labSize, 
                               check_overlap = TRUE, colour = labCol, fontface = labFace, 
                               parse = parseLabels, na.rm = TRUE)
    }
    else if (!drawConnectors && is.null(selectLab)) {
      plot <- plot + geom_text(data = subset(toptable, 
                                             toptable[[y]] < pCutoff & abs(toptable[[x]]) > 
                                               FCcutoff), aes(label = subset(toptable, toptable[[y]] < 
                                                                               pCutoff & abs(toptable[[x]]) > FCcutoff)[["lab"]]), 
                               size = labSize, check_overlap = TRUE, colour = labCol, 
                               fontface = labFace, parse = parseLabels, na.rm = TRUE)
    }
  }
  else {
    if (drawConnectors && is.null(selectLab)) {
      if (arrowheads) {
        arr <- arrow(length = lengthConnectors, type = typeConnectors, 
                     ends = endsConnectors)
      }
      else {
        arr <- NULL
      }
      plot <- plot + geom_label_repel(data = subset(toptable, 
                                                    toptable[[y]] < pCutoff & abs(toptable[[x]]) > 
                                                      FCcutoff), aes(label = subset(toptable, toptable[[y]] < 
                                                                                      pCutoff & abs(toptable[[x]]) > FCcutoff)[["lab"]]), 
                                      xlim = c(NA, NA), ylim = c(NA, NA), size = labSize, 
                                      segment.color = colConnectors, segment.size = widthConnectors, 
                                      arrow = arr, colour = labCol, fontface = labFace, 
                                      parse = parseLabels, na.rm = TRUE, direction = directionConnectors, 
                                      max.overlaps = max.overlaps, min.segment.length = min.segment.length)
    }
    else if (drawConnectors && !is.null(selectLab)) {
      if (arrowheads) {
        arr <- arrow(length = lengthConnectors, type = typeConnectors, 
                     ends = endsConnectors)
      }
      else {
        arr <- NULL
      }
      plot <- plot + geom_label_repel(data = subset(toptable, 
                                                    !is.na(toptable[["lab"]])), aes(label = subset(toptable, 
                                                                                                   !is.na(toptable[["lab"]]))[["lab"]]), xlim = c(NA, 
                                                                                                                                                  NA), ylim = c(NA, NA), size = labSize, segment.color = colConnectors, 
                                      segment.size = widthConnectors, arrow = arr, 
                                      colour = labCol, fontface = labFace, parse = parseLabels, 
                                      na.rm = TRUE, direction = directionConnectors, 
                                      max.overlaps = max.overlaps, min.segment.length = min.segment.length)
    }
    else if (!drawConnectors && !is.null(selectLab)) {
      plot <- plot + geom_label(data = subset(toptable, 
                                              !is.na(toptable[["lab"]])), aes(label = subset(toptable, 
                                                                                             !is.na(toptable[["lab"]]))[["lab"]]), size = labSize, 
                                colour = labCol, fontface = labFace, parse = parseLabels, 
                                na.rm = TRUE)
    }
    else if (!drawConnectors && is.null(selectLab)) {
      plot <- plot + geom_label(data = subset(toptable, 
                                              toptable[[y]] < pCutoff & abs(toptable[[x]]) > 
                                                FCcutoff), aes(label = subset(toptable, toptable[[y]] < 
                                                                                pCutoff & abs(toptable[[x]]) > FCcutoff)[["lab"]]), 
                                size = labSize, colour = labCol, fontface = labFace, 
                                parse = parseLabels, na.rm = TRUE)
    }
  }
  if (!is.null(encircle)) {
    if (is(try(find.package("ggalt"), silent = TRUE), "try-error")) {
      stop("Please install package \"ggalt\" to access the \"encircle\" features")
    }
    plot <- plot + ggalt::geom_encircle(data = subset(toptable, 
                                                      rownames(toptable) %in% encircle), colour = encircleCol, 
                                        fill = encircleFill, alpha = encircleAlpha, size = encircleSize, 
                                        show.legend = FALSE, na.rm = TRUE)
  }
  if (!is.null(shade)) {
    plot <- plot + stat_density2d(data = subset(toptable, 
                                                rownames(toptable) %in% shade), fill = shadeFill, 
                                  alpha = shadeAlpha, geom = "polygon", contour = TRUE, 
                                  size = shadeSize, bins = shadeBins, show.legend = FALSE, 
                                  na.rm = TRUE)
  }
  plot <- plot + coord_cartesian(clip = "off")
  return(plot)
}



