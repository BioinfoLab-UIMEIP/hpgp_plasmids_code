# Figure 2.

library(pheatmap); library(ggplot2); library(cowplot); library(grid)


PH_FS   <- 13
LAB_SZ  <- 22
GG_BASE <- 15
ANI_PAL <- colorRampPalette(rev(RColorBrewer::brewer.pal(7, "RdYlBu")))(100)
PEARSON_LO <- "blue"; PEARSON_MID <- "white"; PEARSON_HI <- "red"

colors <- read.delim("Fig2/colors.tsv")
vcol <- function(cat){ z <- colors[colors$category == cat, ]; setNames(z$color, z$variant) }

# Panels a-d
make_ani <- function(mat_f, cat, dmetric, cmethod){
  ani <- read.table(mat_f, header=TRUE, check.names=FALSE, sep="\t", row.names=1)
  ann <- data.frame(Variant=ani$variant, row.names=rownames(ani))
  ani$variant <- NULL
  pheatmap(ani, color=ANI_PAL,
    clustering_distance_rows=dmetric, clustering_distance_cols=dmetric, clustering_method=cmethod,
    annotation_row=ann, annotation_col=ann, annotation_colors=list(Variant=vcol(cat)),
    annotation_names_row=FALSE, annotation_names_col=FALSE,
    show_rownames=FALSE, show_colnames=FALSE, border_color=NA,
    fontsize=PH_FS, treeheight_row=18, treeheight_col=18,
    legend=FALSE, annotation_legend=FALSE, silent=TRUE)$gtable
}

rasterize <- function(g, res=600, in_sz=4.4){
  tf <- tempfile(fileext=".png")
  png(tf, width=round(in_sz*res), height=round(in_sz*res), res=res, bg="white", type="cairo")
  grid.newpage(); grid.draw(g); dev.off()
  rasterGrob(png::readPNG(tf), interpolate=TRUE, width=unit(1, "npc"), height=unit(1, "npc"))
}

panel_a <- make_ani("Fig2/rep_ani_matrix.tsv", "rep", "manhattan", "complete")
panel_b <- make_ani("Fig2/mob_ani_matrix.tsv", "mob", "manhattan", "complete")
panel_c <- make_ani("Fig2/ta_toxin_ani_matrix.tsv", "ta_toxin", "manhattan", "complete")
panel_d <- make_ani("Fig2/c1_ani_matrix.tsv", "c1", "euclidean", "ward.D2")

# Panel e
cls <- read.delim("Fig2/plasmid_types.tsv", check.names=FALSE)
vord <- c("rep_a","rep_b","rep other","mob_a","mob_b","mob other","YafQ","Fic/DOC","TA other","C1")
pc <- as.data.frame(t(combn(vord, 2))); colnames(pc) <- c("Var1","Var2")
pc$Correlation <- mapply(function(x, y) cor(cls[[x]], cls[[y]]), pc$Var1, pc$Var2)
pc$p <- p.adjust(mapply(function(x, y) cor.test(cls[[x]], cls[[y]])$p.value, pc$Var1, pc$Var2), "BH")
pc$star <- cut(pc$p, c(-Inf, 0.001, 0.01, 0.05, Inf), labels=c("***","**","*",""), right=FALSE)
pc$Var1 <- factor(pc$Var1, levels=vord); pc$Var2 <- factor(pc$Var2, levels=vord)

panel_e <- ggplot(pc, aes(Var1, Var2, fill=Correlation)) +
  geom_tile(color="white", linewidth=0.5) +
  geom_text(aes(label=star), size=6, vjust=0.78) +
  scale_fill_gradient2(low=PEARSON_LO, mid=PEARSON_MID, high=PEARSON_HI, midpoint=0,
                       limits=c(-1, 1), guide="none") +
  scale_x_discrete(limits=setdiff(vord, "C1"), drop=FALSE) +
  scale_y_discrete(limits=setdiff(vord, "rep_a"), drop=FALSE) +
  coord_fixed(ratio=1) +
  labs(x=NULL, y=NULL, caption="FDR-adjusted: *** p<0.001  ** p<0.01  * p<0.05") +
  theme_minimal(base_size=GG_BASE) +
  theme(axis.text.x=element_text(angle=45, hjust=1, size=15),
        axis.text.y=element_text(size=15),
        plot.caption=element_text(size=13, hjust=0.5),
        panel.grid.major=element_line(color="grey90", linewidth=0.3),
        panel.grid.minor=element_blank(),
        plot.margin=margin(4, 4, 4, 4))

# Panel f
type_col <- c("Type 1"="#0072B2", "Type 2"="#E69F00", "Type 3"="#CC79A7", "Ambiguous"="#999999")
tt <- table(cls$Plasmid_type)
tt <- data.frame(Type=factor(names(tt), levels=rev(names(type_col))), pct=100*as.vector(tt)/sum(tt))

panel_f <- ggplot(tt, aes(Type, pct, fill=Type)) +
  geom_col(width=0.68, color=NA) +
  scale_fill_manual(values=type_col, guide="none") +
  coord_flip(clip="off") +
  scale_y_continuous(limits=c(0, 60), breaks=seq(0, 60, 10), expand=expansion(mult=c(0, 0.02))) +
  labs(x="Plasmid type", y="Percent of plasmids (%)") +
  theme_bw(base_size=GG_BASE) +
  theme(panel.border=element_blank(),
        axis.line=element_line(color="grey40", linewidth=0.3),
        panel.grid.major=element_line(color="grey88", linewidth=0.35),
        panel.grid.minor=element_blank(),
        axis.text=element_text(size=14), axis.title=element_text(size=15),
        plot.margin=margin(4, 12, 4, 4))

# Legends
colorbar <- function(scale, limits){
  get_legend(ggplot(data.frame(x=1, y=1, v=limits), aes(x, y, fill=v)) + geom_tile() + scale +
    theme_void() +
    theme(legend.title=element_text(size=13, face="bold", hjust=0.5), legend.text=element_text(size=12)))
}
cbar_guide <- guide_colorbar(direction="horizontal", title.position="top",
                             barwidth=unit(4.2, "cm"), barheight=unit(0.5, "cm"))
vkey <- function(cols, title){
  df <- data.frame(lab=factor(names(cols), levels=names(cols)))
  get_legend(ggplot(df, aes(1, seq_along(lab), fill=lab)) + geom_tile() +
    scale_fill_manual(values=cols, breaks=names(cols), name=title, guide=guide_legend(ncol=1)) +
    theme_void() +
    theme(legend.title=element_text(size=12.5, face="bold"),
          legend.text=element_text(size=11.5), legend.key.size=unit(0.42, "cm")))
}
ta_cols <- vcol("ta_toxin")
names(ta_cols)[names(ta_cols) == "Putative TA Toxin"] <- "Putative TA"

leg_ani  <- colorbar(scale_fill_gradientn(colours=ANI_PAL, limits=c(0, 100), breaks=c(0, 25, 50, 75, 100),
                                          name="ANI (%)", guide=cbar_guide), c(0, 100))
leg_pear <- colorbar(scale_fill_gradient2(low=PEARSON_LO, mid=PEARSON_MID, high=PEARSON_HI, midpoint=0,
                                          limits=c(-1, 1), breaks=c(-1, -0.5, 0, 0.5, 1),
                                          name="Pearson", guide=cbar_guide), c(-1, 1))
legends <- plot_grid(
  plot_grid(vkey(vcol("rep"), "rep"), vkey(vcol("mob"), "mob"), vkey(vcol("c1"), "C1"), nrow=1),
  plot_grid(vkey(ta_cols, "TA toxin"), leg_ani, nrow=1),
  leg_pear,
  ncol=1, rel_heights=c(1.25, 1.0, 0.55))

# Assemble
heatmaps <- plot_grid(rasterize(panel_a), rasterize(panel_b), rasterize(panel_c), rasterize(panel_d),
                      ncol=2, labels=c("a","b","c","d"), label_size=LAB_SZ, label_fontface="bold")
left <- plot_grid(heatmaps,
                  plot_grid(panel_f, legends, ncol=2, rel_widths=c(0.6, 0.4),
                            labels=c("f",""), label_size=LAB_SZ, label_fontface="bold"),
                  ncol=1, rel_heights=c(1.7, 1.0))
fig <- plot_grid(left, panel_e, ncol=2, rel_widths=c(1.0, 1.25),
                 labels=c("","e"), label_size=LAB_SZ, label_fontface="bold")
ggsave("Fig2/Fig2.pdf", fig, width=15, height=9, device=cairo_pdf)
