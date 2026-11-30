# Figure 4.

library(pheatmap); library(ggplot2); library(cowplot); library(grid)
library(geosphere); library(ggrepel); library(maps)

# Colors
pop_col <- c(HpAfrica2="#000000",hspAfrica1SAfrica="#D9D9D9",hspAfrica1WAfrica="#7F7F7F",
  hspAfrica1NAmerica="#947145",hspAfrica1MiscAmerica="#B08958",HpNEAfrica="#008041",
  hspNEurope="#d62fae",hspEurasia="#DB5ABC",hspSWEuropeChile="#aacde3",hspSWEurope="#E6A5D6",
  hspSWEuropeLatinAmerica="#0096FF",HpAsia2="#FFD966",hspUraI="#FAB778",hspEAsia="#C93342",
  hspIndigenousAmerica="#7B4BA0", "Between different populations"="steelblue")

# Data
sim_all <- as.matrix(read.csv("plasmid_similarity.csv", row.names=1, check.names=FALSE))
meta <- read.csv("plasmid_metadata.csv", check.names=FALSE)
mp <- meta[!is.na(meta$Group), ]
meta <- meta[meta$Dataset == "HpGP" & meta$ori == 1, ]
countries <- read.csv("Fig4/countries.csv")
ctry_col <- setNames(countries$Color, countries$Name)
sim <- sim_all[meta$Plasmid, meta$Plasmid]
diag(sim) <- NA

mk_leg <- function(values, title, ncol=1, labels=names(values), text=13, key=0.5, title_size=16){
  get_legend(ggplot(data.frame(v=factor(names(values), levels=names(values))), aes(1, seq_along(v), fill=v)) +
    geom_tile() +
    scale_fill_manual(values=values, breaks=names(values), labels=labels, name=title,
                      guide=guide_legend(ncol=ncol)) +
    theme_void() + theme(legend.title=element_text(size=title_size, face="bold"),
      legend.text=element_text(size=text), legend.key.size=unit(key, "cm")))
}

# Panel a
ann <- data.frame(Country=meta$Country, Population=meta$Population, row.names=meta$Plasmid)
hm_col <- c("yellow", rev(viridisLite::plasma(100)[1:93]), "black")
hm <- pheatmap(sim, clustering_distance_rows="euclidean", clustering_distance_cols="euclidean",
  clustering_method="complete", color=hm_col, annotation_row=ann, annotation_col=ann,
  annotation_colors=list(Population=pop_col, Country=ctry_col),
  show_rownames=FALSE, show_colnames=FALSE, fontsize=11, legend=FALSE, annotation_legend=FALSE,
  annotation_names_row=FALSE, annotation_names_col=FALSE, silent=TRUE)$gtable
tf <- tempfile(fileext=".png")
png(tf, width=7.4, height=7.2, units="in", res=600, type="cairo")
grid.newpage(); grid.draw(hm); invisible(dev.off())
panel_a <- ggdraw() + draw_grob(rasterGrob(png::readPNG(tf), interpolate=TRUE))

# Pairs (panels b-d)
lt <- which(lower.tri(sim), arr.ind=TRUE)
pair_df <- data.frame(sim=sim[lt], pop1=meta$Population[lt[, 1]], pop2=meta$Population[lt[, 2]],
                      ctry1=meta$Country[lt[, 1]], ctry2=meta$Country[lt[, 2]])
pair_df$pop_pair <- factor(ifelse(pair_df$pop1 == pair_df$pop2, pair_df$pop1, "Between different populations"),
                           levels=c("Between different populations", names(pop_col)[-length(pop_col)]))
int_labs <- c("50-60","60-70","70-80","80-90","90-100")
bars <- function(base=16, ...) list(geom_bar(width=0.85), ..., labs(x="Similarity (%)"),
  theme_minimal(base_size=base),
  theme(axis.text=element_text(size=14, color="black"), axis.title=element_text(size=14, color="black"),
        axis.text.x=element_text(angle=90, hjust=1, vjust=0.5), panel.grid.minor=element_blank(),
        plot.margin=margin(5.5, 5.5, 5.5, 32)))

# Panel b
pair_df$group <- cut(pair_df$sim, c(0, 20, 100), labels=c("0-20", "20-100"), include.lowest=TRUE)
totals <- as.data.frame(table(pair_df$group)); colnames(totals) <- c("group", "n")
panel_b <- ggplot(pair_df, aes(group, fill=pop_pair)) + bars(13) +
  geom_text(data=totals, aes(group, n, label=n), inherit.aes=FALSE, vjust=-0.35, size=5) +
  scale_fill_manual(values=pop_col, drop=FALSE, guide="none") +
  scale_y_continuous(expand=expansion(mult=c(0, 0.14)), labels=function(v) ifelse(v >= 1000, paste0(v/1000, "k"), v)) +
  labs(y="Pairs") + theme(plot.margin=margin(5.5, 5.5, 5.5, 5.5))

# Panel c
high <- pair_df[pair_df$sim > 50, ]
high$interval <- cut(high$sim, seq(50, 100, 10), labels=int_labs, include.lowest=TRUE)
panel_c <- ggplot(high, aes(interval, fill=pop_pair)) + bars() +
  scale_fill_manual(values=pop_col, drop=FALSE, guide="none") + labs(y=NULL)

# Panel d
high$country_pair <- ifelse(high$ctry1 == high$ctry2, high$ctry1, "Between different countries")
cp <- c("Between different countries", intersect(countries$Name, high$country_pair))
high$country_pair <- factor(high$country_pair, levels=cp)
cp_col <- c("Between different countries"="grey70", ctry_col)[cp]
panel_d <- ggplot(high, aes(interval, fill=country_pair)) + bars() +
  scale_fill_manual(values=cp_col, guide="none") + labs(y=NULL)

# Panel e
mp$key <- paste(mp$Country, mp$Population, mp$Group, sep="_")
pts <- unique(mp[c("key", "Country", "Population", "Group")])
pts$n <- as.vector(table(mp$key)[pts$key])
pts <- pts[order(pts$Country, pts$key, method="radix"), ]
k <- ave(seq_along(pts$key), pts$Country, FUN=seq_along)
cnt <- ave(seq_along(pts$key), pts$Country, FUN=length)
shift <- ifelse(cnt > 1, 3, 0)
i <- match(pts$Country, countries$Name)
pts$x <- countries$Long[i] + cos(2*pi*k/cnt)*shift
pts$y <- countries$Lat[i] + sin(2*pi*k/cnt)*shift
pts$Population <- factor(pts$Population, levels=names(pop_col))

ms <- sim_all[mp$Plasmid, mp$Plasmid]
lt <- which(lower.tri(ms) & ms > 49, arr.ind=TRUE)
a <- mp[lt[, 1], ]; b <- mp[lt[, 2], ]
arcs <- data.frame(a=a$key, b=b$key, sim=ms[lt], type=ifelse(a$Group == b$Group, a$Group, "Between plasmids"))
arcs <- arcs[!(a$Country == b$Country & a$Population == b$Population), ]
grp_types <- sort(setdiff(unique(arcs$type), "Between plasmids"))
line_col <- c("Between plasmids"="black", setNames(hcl.colors(length(grp_types), "Dark 3"), grp_types))
arc_xy <- do.call(rbind, lapply(seq_len(nrow(arcs)), function(r){
  p1 <- unlist(pts[match(arcs$a[r], pts$key), c("x", "y")]); p2 <- unlist(pts[match(arcs$b[r], pts$key), c("x", "y")])
  data.frame(gcIntermediate(p1, p2, n=50, addStartEnd=TRUE), id=r, type=arcs$type[r],
             linetype=if(arcs$sim[r] > 89) "solid" else "dashed")
}))
colnames(arc_xy)[1:2] <- c("long", "lat")

panel_e <- ggplot() +
  geom_polygon(data=map_data("world"), aes(long, lat, group=group), fill="grey94", color="white", linewidth=0.15) +
  geom_path(data=arc_xy, aes(long, lat, group=id, color=type, linetype=linetype), linewidth=0.45, alpha=0.85) +
  geom_point(data=pts, aes(x, y, fill=Population, size=n), alpha=0.7, shape=21, color="black", stroke=0.25) +
  geom_text_repel(data=pts, aes(x, y, label=Group), size=4.6, max.overlaps=10, min.segment.length=0, seed=42) +
  scale_fill_manual(values=pop_col, drop=FALSE, guide="none") +
  scale_color_manual(values=line_col, guide="none") +
  scale_linetype_manual(name="Similarity (%)", values=c(solid="solid", dashed="dashed"),
                        labels=c(solid="> 89%", dashed="49-89%"), guide=guide_legend(order=1)) +
  scale_size_area(name="n plasmids", breaks=c(1, 3, 5, 8, 16), max_size=7, guide=guide_legend(ncol=1, order=2)) +
  scale_x_continuous(breaks=seq(-180, 180, 60), labels=function(x) parse(text=paste0(x, "*degree"))) +
  scale_y_continuous(breaks=seq(-60, 60, 30), labels=function(y) parse(text=paste0(y, "*degree"))) +
  coord_quickmap(xlim=c(-180, 190), ylim=c(-60, 80)) +
  theme_minimal(base_size=15) +
  theme(axis.title=element_blank(), axis.text=element_text(size=13, color="grey30"),
        axis.ticks=element_line(color="grey60"),
        panel.grid.major=element_line(color="grey88", linewidth=0.3), panel.grid.minor=element_blank(),
        legend.position=c(0.005, 0.02), legend.justification=c(0, 0), legend.box="horizontal",
        legend.background=element_rect(fill=alpha("white", 0.6), color=NA),
        legend.text=element_text(size=14), legend.title=element_text(size=15),
        plot.background=element_rect(fill="white", color=NA), plot.margin=margin(4, 4, 4, 4))

# Legends
leg_between <- get_legend(ggplot(data.frame(x=1), aes(x, x, fill="Between different populations")) + geom_tile() +
  scale_fill_manual(values=c("Between different populations"="steelblue"), name=NULL,
                    guide=guide_legend(direction="horizontal")) +
  theme_void() + theme(legend.text=element_text(size=14), legend.key.size=unit(0.55, "cm")))
pops <- union(meta$Population, mp$Population)
leg_pop <- mk_leg(pop_col[names(pop_col) %in% pops], "Population", 3)
leg_grad <- get_legend(ggplot(data.frame(x=1, v=range(sim, na.rm=TRUE)), aes(x, x, fill=v)) + geom_tile() +
  scale_fill_gradientn(colors=hm_col, limits=range(sim, na.rm=TRUE), name=NULL,
    guide=guide_colorbar(barheight=unit(3.2, "cm"), barwidth=unit(0.5, "cm"))) +
  theme_void() + theme(legend.text=element_text(size=13)))
leg_country <- mk_leg(cp_col, "Country pair", 4, c("Between different\ncountries", cp[-1]), text=12.5, key=0.46)

# Assemble
bcd <- plot_grid(panel_b, panel_c, panel_d, ncol=3, rel_widths=c(1, 1, 1.15), align="h", axis="tb",
                 labels=c("b", "c", "d"), label_size=24, label_fontface="bold")
legends <- plot_grid(leg_between, leg_pop, plot_grid(leg_grad, leg_country, ncol=2, rel_widths=c(0.17, 1)),
                     ncol=1, rel_heights=c(0.28, 1, 1.4))
top <- plot_grid(panel_a, plot_grid(bcd, legends, ncol=1), ncol=2, labels=c("a", ""),
                 label_size=24, label_fontface="bold")
fig <- plot_grid(top, panel_e, ncol=1, rel_heights=c(1, 0.78), labels=c("", "e"),
                 label_size=24, label_fontface="bold")
ggsave("Fig4/Fig4.pdf", fig, width=13.8, height=12, device=cairo_pdf, bg="white")
