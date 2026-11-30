# Figure 1.

pdf(NULL)
library(ComplexHeatmap); library(circlize); library(ggplot2); library(cowplot)

# Colors
fun_col <- c(
  "Replication initiator"="#E31A1C",
  "Relaxase-Mobilization protein"="#08519C","Putative mob-related"="#4292C6","Plasmid partitioning"="#9ECAE1",
  "Fic/DOC"="#FF7F00","YafQ"="#FFAA33","Putative TA Toxin"="#FDBF6F","TA Antitoxin"="#B15928",
  "Putative TA Antitoxin"="#D9992B","TA other"="#FFC000","AbiEii"="#E6842A","C1"="#969696",
  "ThiF family"="#00897B","MFS transporter"="#80CBC4","YcaO-like ATPase"="#004D40",
  "Putative RiPP biosynthesis and modification"="#4DB6AC","RiPP biosynthesis and modification"="#26A69A",
  "Intramembrane CAAX protease"="#FFED6F",
  "RM-System"="#6A51A3","Transposase"="#BCBDDC","Tyrosine recombinase"="#807DBA","ABC transporter"="#54278F",
  "Endonuclease"="#F768A1","Oxidoreductase"="#DD3497","Isomerase-tautomerase family"="#FCC5C0",
  "Membrane protein-channel-structural-role"="#BDBDBD","Putative membrane protein"="#D9D9D9",
  "Effector-Host interaction"="#7A0177","Hypothetical proteins"="grey82")
fun_levels <- names(fun_col)

pop_col <- c(HpAfrica2="#000000",hspAfrica1SAfrica="#D9D9D9",hspAfrica1WAfrica="#7F7F7F",
  hspAfrica1NAmerica="#947145",hspAfrica1MiscAmerica="#B08958",HpNEAfrica="#008041",
  hspNEurope="#d62fae",hspEurasia="#DB5ABC",hspSWEuropeChile="#aacde3",hspSWEurope="#E6A5D6",
  hspSWEuropeLatinAmerica="#0096FF",HpAsia2="#FFD966",hspUraI="#FAB778",hspEAsia="#C93342",
  hspIndigenousAmerica="#7B4BA0")

feat_col <- c(Rep="red", Mob="navy", TA="#FF7F00", "Microcin operon"="#CC79A7")

# Data
tab  <- read.csv("Fig1/gene_presence_absence.csv", check.names=FALSE)
meta <- read.csv("plasmid_metadata.csv", check.names=FALSE)
meta <- meta[meta$Dataset == "HpGP" & meta$ori == 1, ]

allmat <- data.matrix(tab[, 14:ncol(tab)]); rownames(allmat) <- tab$Variant
allmat <- allmat[, colnames(allmat) %in% meta$Plasmid]
keep <- tab$Sample_count > 5
mat <- allmat[keep, ]
geneFun <- factor(tab$Function[keep], levels=fun_levels)
ord <- order(-rowSums(mat)); mat <- mat[ord, ]; geneFun <- geneFun[ord]
M <- meta[match(colnames(mat), meta$Plasmid), ]

col_df <- data.frame(
  "Microcin operon"=factor(M[["Microcin operon"]] %in% 1, levels=c(FALSE, TRUE), labels=c("0","1")),
  TA=factor(M[["Toxin-antitoxin"]]), Mob=factor(M$Mob), Rep=factor(M$Rep),
  "GC content"=M[["GC content"]], "Plasmid length"=M[["Plasmid length"]],
  Population=M$Population, check.names=FALSE)

# Panel a
ramp <- function(x, cols){ r <- range(x, na.rm=TRUE); colorRamp2(c(r[1], mean(r), r[2]), cols) }
len_fun <- ramp(col_df[["Plasmid length"]], c("#F7FBFF","#6BAED6","#08306B"))
gc_fun  <- ramp(col_df[["GC content"]],     c("#FFF7EC","#FDBB84","#7F0000"))
ann_col <- c(list(Population=pop_col, "Plasmid length"=len_fun, "GC content"=gc_fun),
             lapply(feat_col, function(x) c("1"=x, "0"="white")))
col_ha <- HeatmapAnnotation(df=col_df, col=ann_col, annotation_name_side="left",
  annotation_name_gp=gpar(fontsize=13), simple_anno_size=unit(4.5, "mm"), show_legend=FALSE)
row_ha <- rowAnnotation(Function=geneFun, col=list(Function=fun_col),
  show_annotation_name=FALSE, show_legend=FALSE, simple_anno_size=unit(4.5, "mm"))
ht <- Heatmap(apply(mat, c(1,2), as.character), col=c("0"="grey90","1"="darkred"),
  show_row_names=FALSE, show_column_names=FALSE, cluster_rows=FALSE,
  cluster_columns=hclust(dist(t(mat), method="binary"), method="ward.D2"),
  top_annotation=col_ha, left_annotation=row_ha, use_raster=FALSE, show_heatmap_legend=FALSE)
panel_a <- ggdraw() + draw_grob(grid.grabExpr(draw(ht, padding=unit(rep(2, 4), "mm"))))

# Panel b
fb <- data.frame(Function=fun_levels,
  prev=sapply(fun_levels, function(fn) mean(colSums(allmat[tab$Function == fn, , drop=FALSE]) > 0)))
fb <- fb[fb$prev > 0, ]; fb <- fb[order(fb$prev), ]
fb$Function <- factor(fb$Function, levels=fb$Function)

panel_b <- ggplot(fb, aes(Function, prev, fill=Function)) +
  geom_col(width=0.8, color="grey30", linewidth=0.15) +
  scale_fill_manual(values=fun_col, guide="none") +
  coord_flip(clip="off") +
  scale_y_continuous(limits=c(0, 1), breaks=seq(0, 1, 0.25), expand=expansion(mult=c(0, 0.02))) +
  labs(x="Function", y="Prevalence") + theme_bw(base_size=15) +
  theme(panel.grid.minor=element_blank(),
        axis.text.y=element_text(size=12.5), axis.text.x=element_text(size=12.5),
        axis.title=element_text(size=14), plot.margin=margin(6, 10, 6, 6))

# Legends
mk_leg <- function(values, title){
  get_legend(ggplot(data.frame(lab=factor(names(values), levels=names(values))),
                    aes(x=1, y=seq_along(lab), fill=lab)) + geom_tile() +
    scale_fill_manual(values=values, breaks=names(values), name=title, guide=guide_legend(ncol=1)) +
    theme_void() + theme(legend.title=element_text(size=14, face="bold"),
      legend.text=element_text(size=11.5), legend.key.size=unit(0.48, "cm")))
}
cont_leg <- function(fun, x, title){
  r <- range(x, na.rm=TRUE)
  get_legend(ggplot(data.frame(x=1, y=1, v=r[1]), aes(x, y, color=v)) + geom_point() +
    scale_color_gradientn(colours=fun(seq(r[1], r[2], length.out=20)), limits=r, name=title,
      guide=guide_colorbar(barheight=unit(2.2, "cm"), barwidth=unit(0.5, "cm"))) +
    theme_void() + theme(legend.title=element_text(size=14, face="bold"), legend.text=element_text(size=11.5)))
}
legends <- plot_grid(
  mk_leg(pop_col[names(pop_col) %in% M$Population], "Population"),
  mk_leg(feat_col, "Feature (present)"),
  plot_grid(cont_leg(gc_fun, col_df[["GC content"]], "GC content"),
            cont_leg(len_fun, col_df[["Plasmid length"]], "Plasmid length"), ncol=1),
  nrow=1, rel_widths=c(1.15, 1.05, 0.95))

# Assemble
right <- plot_grid(panel_b, legends, ncol=1, rel_heights=c(1.75, 1.25),
                   labels=c("b", ""), label_size=24, label_fontface="bold")
fig <- plot_grid(panel_a, right, nrow=1, rel_widths=c(0.91, 1.0),
                 labels=c("a", ""), label_size=24, label_fontface="bold")
ggsave("Fig1/Fig1.pdf", fig, width=13, height=9.5, device=cairo_pdf)
