# Figure S2

library(ggplot2); library(ggnewscale); library(cowplot)

# Data
gene_col <- c(Rep="red", Mob="navy", Fic="#FF7F00", YafQ="#FFAA33", "TA other"="#FFC000", precursor="#FF1493",
  ThiF="#00897B", MFS="#80CBC4", YcaO="#004D40", SagB="#26A69A", other="grey82")
pop_col <- c(HpAfrica2="#000000", HpAsia2="#FFD966", HpNEAfrica="#008041", hspAfrica1MiscAmerica="#B08958",
  hspAfrica1NAmerica="#947145", hspAfrica1SAfrica="#D9D9D9", hspAfrica1WAfrica="#7F7F7F", hspEAsia="#C93342",
  hspEurasia="#DB5ABC", hspIndigenousAmerica="#7B4BA0", hspNEurope="#d62fae", hspSWEurope="#E6A5D6",
  hspSWEuropeChile="#aacde3", hspSWEuropeLatinAmerica="#0096FF", hspUraI="#FAB778")
genes <- read.delim("FigS2/genes.tsv")
genes[c("Start", "End")] <- genes[c("Start", "End")] / 1000
sim <- as.matrix(read.csv("FigS2/similarity.csv", row.names=1, check.names=FALSE))
meta <- read.csv("plasmid_metadata.csv")

ordered <- rownames(sim)[hclust(as.dist(1 - sim), "average")$order]
n <- length(ordered)
yidx <- setNames(seq_len(n), rev(ordered))
genes$y <- yidx[genes$Plasmid]
YL <- c(0.2, n + 0.8)

# Gene arrows
operon <- genes[genes$Function %in% c("ThiF", "MFS", "YcaO", "SagB", "precursor"), ]
band <- c(quantile(operon$Start, 0.05), quantile(operon$End, 0.95))
g <- genes[genes$Function != "ori", ]
g <- g[order(g$Function == "precursor"), ]
arrow <- do.call(rbind, lapply(seq_len(nrow(g)), function(i){
  w <- if(g$Function[i] == "precursor") 0.35 else 0.30
  mid <- (g$Start[i] + g$End[i]) / 2
  xs <- min(g$Start[i], mid - w/2); xe <- max(g$End[i], mid + w/2)
  y <- g$y[i]; head <- min(0.5 * (xe - xs), 0.28)
  x <- c(xs, xe - head, xe - head, xe, xe - head, xe - head, xs)
  if(g$Strand[i] == "-") x <- xs + xe - x
  data.frame(x=x, y=y + c(-0.30, -0.30, -0.44, 0, 0.44, 0.30, 0.30), id=i, Function=g$Function[i])
}))
arrow$Function <- factor(arrow$Function, names(gene_col))
ori <- genes[genes$Function == "ori", ]

# Panel b
panel_b <- ggplot() +
  annotate("rect", xmin=band[1], xmax=band[2], ymin=YL[1], ymax=YL[2], fill="grey65", alpha=0.20) +
  geom_polygon(data=arrow, aes(x, y, group=id, fill=Function), color="grey20", linewidth=0.14) +
  scale_fill_manual(values=gene_col, breaks=intersect(names(gene_col), arrow$Function), name="Gene / element", drop=TRUE) +
  geom_segment(data=ori, aes((Start + End)/2, xend=(Start + End)/2, y=y - 0.45, yend=y + 0.45), linewidth=0.6) +
  geom_vline(xintercept=0, linetype="dashed", color="grey40", linewidth=0.4) +
  scale_x_continuous(expand=expansion(mult=c(0.004, 0.03))) +
  scale_y_continuous(breaks=unname(yidx), labels=names(yidx), limits=YL, expand=c(0, 0)) +
  labs(x="position relative to microcin operon (kb)", y=NULL) +
  theme_minimal(base_size=13) +
  theme(panel.grid=element_blank(), legend.position="bottom", plot.margin=margin(18, 3, 3, 0),
        axis.text.x=element_blank(), axis.ticks.x=element_blank(), axis.text.y=element_blank(),
        axis.ticks.y=element_blank(), axis.title.x=element_text(size=12),
        legend.title=element_text(size=14, face="bold"), legend.text=element_text(size=12),
        legend.key.size=unit(0.5, "cm"))

# Panel a
hm <- expand.grid(row=ordered, col=ordered, stringsAsFactors=FALSE)
hm$sim <- sim[cbind(hm$row, hm$col)]
hm$x <- yidx[hm$col]; hm$y <- yidx[hm$row]
sw <- 4.5; sx <- n + 1 + sw/2
strip <- data.frame(x=sx, y=unname(yidx), Population=meta$Population[match(names(yidx), meta$Plasmid)])

panel_a <- ggplot() +
  geom_tile(data=hm, aes(x, y, fill=sim), width=1, height=1) +
  scale_fill_gradient(low="white", high="#CB181D", limits=c(0, 1), breaks=c(0, 0.5, 1), name="k-mer similarity",
                      guide=guide_colorbar(title.position="top", barwidth=unit(4.6, "cm"), barheight=unit(0.5, "cm"))) +
  new_scale_fill() +
  geom_tile(data=strip, aes(x, y, fill=Population), width=sw, height=1) +
  scale_fill_manual(values=pop_col, name="Population (HpGP)", guide=guide_legend(ncol=4)) +
  scale_y_continuous(breaks=unname(yidx), labels=names(yidx), limits=YL, expand=c(0, 0)) +
  scale_x_continuous(limits=c(0.5, sx + sw/2 + 0.5), expand=c(0, 0)) +
  labs(x=NULL, y=NULL) +
  theme_minimal(base_size=13) +
  theme(panel.grid=element_blank(), legend.position="bottom", legend.box="horizontal", plot.margin=margin(18, 0, 3, 3),
        axis.text.x=element_blank(), axis.ticks.x=element_blank(), axis.ticks.y=element_blank(),
        axis.text.y=element_text(size=7.8, margin=margin(r=1)),
        legend.title=element_text(size=14, face="bold"), legend.text=element_text(size=12),
        legend.key.size=unit(0.5, "cm"))

# Assemble
leg_a <- get_plot_component(panel_a, "guide-box-bottom")
leg_b <- get_plot_component(panel_b, "guide-box-bottom")
top <- plot_grid(panel_a + theme(legend.position="none"), panel_b + theme(legend.position="none"),
                 align="h", axis="tb", rel_widths=c(1.55, 1.95), labels=c("a", "b"),
                 label_size=22, label_fontface="bold", label_x=0, label_y=1, hjust=0, vjust=1)
legends <- plot_grid(NULL, leg_a, leg_b, NULL, nrow=1, rel_widths=c(0.05, 2.0, 1.05, 0.03))
fig <- plot_grid(top, legends, ncol=1, rel_heights=c(1, 0.12))
ggsave("FigS2/FigS2.pdf", fig, width=19, height=14, device=cairo_pdf)
