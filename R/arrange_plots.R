# Stacking panels under one shared legend, on cowplot rather than ggpubr.
#
# ggpubr was an Import for a single ggarrange() call, and it carries 33 packages
# and 60 MB of statistics machinery (car, lme4, quantreg, mgcv, forecast,
# rstatix and the rest) that nothing in GAMBLR.predict uses. cowplot does the
# panel layout; the only thing it has no notion of is a legend shared across
# panels, which is what the helper below adds.
#
# GAMBLR.viz carries its own fuller version of this: the two packages don't
# depend on each other, so neither can borrow the other's internals.

# The legend of the first panel that has one, drawn as it would sit on `side`
shared_legend <- function(plots, side = "right") {
    for (p in plots) {
        if (!inherits(p, "ggplot")) next
        g <- tryCatch(
            suppressWarnings(
                cowplot::get_legend(p + ggplot2::theme(legend.position = side))
            ),
            error = function(e) NULL
        )
        if (!is.null(g) && !inherits(g, "zeroGrob")) return(g)
    }
    NULL
}

arrange_plots <- function(plotlist,
                          ncol = NULL,
                          nrow = NULL,
                          heights = NULL,
                          widths = NULL,
                          align = "none",
                          common.legend = FALSE,
                          legend = "right") {

    plots <- plotlist[!vapply(plotlist, is.null, logical(1))]
    if (length(plots) == 0) return(NULL)

    legend_grob <- NULL
    if (isTRUE(common.legend)) {
        legend_grob <- shared_legend(plots, legend)
        plots <- lapply(plots, function(p) {
            if (inherits(p, "ggplot")) p + ggplot2::theme(legend.position = "none") else p
        })
    }

    panels <- cowplot::plot_grid(
        plotlist    = plots,
        ncol        = ncol,
        nrow        = nrow,
        rel_heights = if (is.null(heights)) 1 else heights,
        rel_widths  = if (is.null(widths)) 1 else widths,
        align       = align
    )
    if (is.null(legend_grob)) return(panels)

    # Give the legend exactly the space it asks for and the panels the rest, so
    # a shared legend doesn't scale with the number of panels beside it.
    full <- grid::unit(1, "npc")
    lh <- sum(legend_grob$height)
    lw <- sum(legend_grob$width)
    arranged <- switch(
        legend,
        top    = gridExtra::arrangeGrob(legend_grob, panels, ncol = 1,
                                        heights = grid::unit.c(lh, full - lh)),
        bottom = gridExtra::arrangeGrob(panels, legend_grob, ncol = 1,
                                        heights = grid::unit.c(full - lh, lh)),
        left   = gridExtra::arrangeGrob(legend_grob, panels, ncol = 2,
                                        widths  = grid::unit.c(lw, full - lw)),
        right  = gridExtra::arrangeGrob(panels, legend_grob, ncol = 2,
                                        widths  = grid::unit.c(full - lw, lw)),
        return(panels)
    )
    cowplot::ggdraw() + cowplot::draw_grob(grid::grobTree(arranged))
}
