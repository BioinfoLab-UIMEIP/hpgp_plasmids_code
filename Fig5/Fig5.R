# Figure 5

library(ggplot2); library(ggrepel); library(cowplot); library(grid)

# Colors and shapes
pop_col <- c("Different Population"="#7DAEA2", HpAfrica2="#000000", hspAfrica1SAfrica="#D9D9D9",
  hspAfrica1WAfrica="#7F7F7F", HpNEAfrica="#008041", hspAfrica1NAmerica="#947145",
  hspAfrica1MiscAmerica="#B08958", hspSWEuropeChile="#aacde3", hspSWEuropeLatinAmerica="#0096FF",
  hspSWEurope="#E6A5D6", hspNEurope="#d62fae", hspEurasia="#DB5ABC", HpAsia2="#FFD966",
  hpNorthAsia="#EB3D4F", hspUraI="#FAB778", hspEAsia="#C93342", hspIndigenousAmerica="#7B4BA0",
  hpSahul="#d5b7ed")
pop_index <- setNames(seq_len(length(pop_col) - 1), names(pop_col)[-1])
pop_labels <- c(names(pop_col)[1], paste0(pop_index, ". ", names(pop_index)))
types <- c("Within population, same country", "Within population, different country",
           "Between populations, same country", "Between populations, different country")
shapes <- setNames(c(16, 15, 17, 18), types)

# Data
sim <- as.matrix(read.csv("plasmid_similarity.csv", row.names=1, check.names=FALSE))
meta <- read.csv("plasmid_metadata.csv", check.names=FALSE)
meta <- meta[meta$Dataset == "HpGP" & meta$ori == 1, ]
chr <- read.delim("Fig5/chromosome_distance.tsv", row.names=1, check.names=FALSE)
chr_dist <- as.matrix(chr[, rownames(chr)])

# Plasmid pairs
pl <- rownames(sim)[rownames(sim) %in% meta$Plasmid]
sim <- sim[pl, pl]
idx <- which(lower.tri(sim), arr.ind=TRUE)
m1 <- meta[match(pl[idx[, 1]], meta$Plasmid), ]; m2 <- meta[match(pl[idx[, 2]], meta$Plasmid), ]
pairs_df <- data.frame(PlasmidDistance=1 - sim[idx]/100, ChrDistance=chr_dist[cbind(m1$Strain, m2$Strain)])
same_pop <- m1$Population == m2$Population
pairs_df$ColorGroup <- factor(ifelse(same_pop, m1$Population, "Different Population"), levels=names(pop_col))
pairs_df$PairType <- factor(types[1 + 2*(!same_pop) + (m1$Country != m2$Country)], levels=types)
pairs_df$label <- ifelse(same_pop, "", paste0(pmin(pop_index[m1$Population], pop_index[m2$Population]), ",",
                                              pmax(pop_index[m1$Population], pop_index[m2$Population])))
pairs_df <- pairs_df[!is.na(pairs_df$ChrDistance), ]
df_main <- pairs_df[pairs_df$PlasmidDistance <= 0.5, ]
df_inset <- pairs_df[pairs_df$PlasmidDistance >= 0.5, ]

# Mean chromosome distance per population
mean_dist <- function(strains){ m <- chr_dist[strains, strains]; mean(m[upper.tri(m)]) }
cats <- c("(i) Entire dataset", "(ii) Plasmid-free strains", "(iii) Plasmid-carrying strains")
avg <- do.call(rbind, lapply(unique(chr$Population[chr$ori %in% 1]), function(p){
  s <- rownames(chr)[chr$Population %in% p]
  data.frame(Population=p, ChrDistance=c(mean_dist(s), mean_dist(s[chr[s, "ori"] == 0]), mean_dist(s[chr[s, "ori"] == 1])),
             x=c(0.58, 0.61, 0.64), x_inset=c(1.03, 1.06, 1.09))
}))
avg <- avg[!is.na(avg$ChrDistance), ]
avg$Population <- factor(avg$Population, levels=names(pop_col))

# Inset
inset <- ggplot() +
  geom_point(data=df_inset[df_inset$ColorGroup == "Different Population", ], aes(PlasmidDistance, ChrDistance, shape=PairType),
             color=pop_col[["Different Population"]], size=0.8, alpha=0.22, show.legend=FALSE) +
  geom_point(data=df_inset[df_inset$ColorGroup != "Different Population", ], aes(PlasmidDistance, ChrDistance, color=ColorGroup, shape=PairType),
             size=1.2, alpha=0.75, show.legend=FALSE) +
  geom_vline(xintercept=1, linetype="dashed", color="grey60", linewidth=0.5) +
  geom_segment(data=avg, aes(x=x_inset - 0.007, xend=x_inset + 0.007, y=ChrDistance, yend=ChrDistance, color=Population),
               linewidth=1.3, lineend="round", show.legend=FALSE) +
  scale_color_manual(values=pop_col, drop=FALSE) + scale_shape_manual(values=shapes, drop=FALSE) +
  scale_x_continuous(breaks=seq(0.5, 1, 0.1), limits=c(0.5, 1.12)) +
  scale_y_continuous(breaks=seq(0, 1, 0.2)) +
  labs(x=NULL, y=NULL) + theme_classic(base_size=15) +
  theme(axis.text=element_text(size=12, color="black"), plot.background=element_rect(fill="white", color=NA),
        plot.margin=margin(2, 2, 2, 2))
tf <- tempfile(fileext=".png")
ggsave(tf, inset, width=3.8, height=2.8, units="in", dpi=600, bg="white")
inset_raster <- rasterGrob(png::readPNG(tf), interpolate=TRUE, width=unit(1, "npc"), height=unit(1, "npc"))

shape_leg <- get_legend(ggplot(data.frame(v=factor(types, levels=types)), aes(1, seq_along(v), shape=v)) +
  geom_point(size=4, color="black") + scale_shape_manual(values=shapes, name="Pair category") +
  theme_void() + theme(legend.title=element_text(size=14, face="bold"), legend.text=element_text(size=12),
    legend.key.size=unit(0.55, "cm"), legend.background=element_rect(fill=alpha("white", 0.9), color="grey70"),
    legend.margin=margin(5, 7, 5, 7)))

# Main panel
fig <- ggplot() +
  geom_point(data=data.frame(PlasmidDistance=0, ChrDistance=0, ColorGroup=factor(names(pop_col), levels=names(pop_col))),
             aes(PlasmidDistance, ChrDistance, color=ColorGroup), size=NA, na.rm=TRUE) +
  geom_point(data=df_main, aes(PlasmidDistance, ChrDistance, color=ColorGroup, shape=PairType), size=3.8, alpha=0.9) +
  geom_text_repel(data=df_main, aes(PlasmidDistance, ChrDistance, label=label), color=pop_col[["Different Population"]],
                  size=5, max.overlaps=Inf, box.padding=0.55, point.padding=0.35, force=3, force_pull=0.4,
                  min.segment.length=0.3, segment.size=0.3, segment.alpha=0.7, seed=42, show.legend=FALSE) +
  annotation_custom(inset_raster, xmin=0.05, xmax=0.35, ymin=0, ymax=0.25) +
  annotation_custom(shape_leg, xmin=0.30, xmax=0.50, ymin=0.25, ymax=0.47) +
  geom_vline(xintercept=0.55, linetype="dashed", color="grey60", linewidth=0.7) +
  geom_segment(data=avg, aes(x=x - 0.010, xend=x + 0.010, y=ChrDistance, yend=ChrDistance, color=Population),
               linewidth=1.6, lineend="round", show.legend=FALSE) +
  geom_text(data=data.frame(x=c(0.58, 0.61, 0.64), cats), aes(x, y=0, label=cats),
            angle=90, hjust=0, vjust=0.5, size=6.5, inherit.aes=FALSE) +
  scale_color_manual(values=pop_col, name="Pair population", drop=FALSE, labels=pop_labels) +
  scale_shape_manual(values=shapes, name="Pair category", drop=FALSE) +
  scale_x_continuous(breaks=seq(0, 0.5, 0.1), limits=c(0, 0.68), expand=expansion(mult=c(0, 0.03))) +
  scale_y_continuous(breaks=seq(0, 0.9, 0.1), minor_breaks=seq(0, 0.9, 0.05)) +
  coord_cartesian(ylim=c(-0.01, 0.9), clip="off") +
  labs(x="Pairwise plasmid distance", y="Pairwise chromosome distance") +
  theme_minimal(base_size=17) +
  theme(axis.text=element_text(size=17, color="black"), axis.title=element_text(size=19, color="black"),
        legend.title=element_text(size=17, face="bold"), legend.text=element_text(size=12),
        legend.key.size=unit(0.5, "cm"), legend.position="right",
        panel.grid.minor.y=element_line(color="grey90", linewidth=0.3), panel.grid.minor.x=element_blank(),
        plot.background=element_rect(fill="white", color=NA), panel.background=element_rect(fill="white", color=NA),
        plot.margin=margin(8, 8, 8, 8)) +
  guides(color=guide_legend(ncol=1, override.aes=list(size=4, shape=16)), shape="none")
ggsave("Fig5/Fig5.pdf", fig, width=12, height=9, device=cairo_pdf, bg="white")
