# Figure S1

library(ggplot2); library(cowplot)

# Data
pop_col <- c(hspEAsia="#C93342", hspIndigenousAmerica="#7B4BA0", HpAsia2="#FFD966", hspUraI="#FAB778",
  hspEurasia="#DB5ABC", hspNEurope="#d62fae", hspSWEurope="#E6A5D6", hspSWEuropeLatinAmerica="#0096FF",
  hspSWEuropeChile="#aacde3", hspAfrica1NAmerica="#947145", hspAfrica1MiscAmerica="#B08958",
  hspAfrica1WAfrica="#7F7F7F", hspAfrica1SAfrica="#D9D9D9", HpNEAfrica="#008041", HpAfrica2="#000000")
pl <- read.csv("plasmid_metadata.csv", check.names=FALSE)
pl <- pl[pl$Dataset == "HpGP" & pl$ori == 1, ]
pl$Population <- factor(pl$Population, names(pop_col))
names(pl)[names(pl) %in% c("GC content", "Plasmid length")] <- c("GC", "Length")

theme_s1 <- theme_classic(base_size=15) +
  theme(axis.text=element_text(size=13, color="black"), axis.title=element_text(size=15, color="black"),
        axis.text.x=element_text(angle=35, vjust=1, hjust=1), legend.position="none")

# Panels a-b
panel_a <- ggplot(pl, aes(Length, fill=Population)) +
  geom_histogram(binwidth=1250, center=0) +
  scale_fill_manual(values=pop_col, drop=FALSE) +
  scale_x_continuous(breaks=seq(0, 40000, 2500)) +
  scale_y_continuous(breaks=seq(0, 100, 10), expand=expansion(mult=c(0, 0.05))) +
  labs(x="Sequence length", y="count") + theme_s1

panel_b <- ggplot(pl, aes(GC, fill=Population)) +
  geom_histogram(binwidth=0.2) +
  scale_fill_manual(values=pop_col, drop=FALSE) +
  scale_x_continuous(breaks=31:40) +
  labs(x="Avg GC content", y="count") + theme_s1

# Panel c
gc_col <- "#D2691E"; cds_col <- "#1A3C6E"
fit <- function(y){
  ct <- cor.test(pl$Length, y)
  paste0("r = ", round(ct$estimate, 2), "\np = ", formatC(ct$p.value, format="e", digits=3))
}
lm_line <- function(y) geom_smooth(aes(y=y), method="lm", formula=y ~ x, color="black", fill="#8fc7b8")
xr <- max(pl$Length)

panel_c <- ggplot(pl, aes(Length)) +
  geom_point(aes(y=GC), color=gc_col, size=1.6, alpha=0.85) + lm_line(pl$GC) +
  geom_point(aes(y=CDS), color=cds_col, size=1.6, alpha=0.85) + lm_line(pl$CDS) +
  annotate("text", x=0.45*xr, y=41, label=fit(pl$GC), hjust=0, size=4.3, color=gc_col) +
  annotate("text", x=0.62*xr, y=16, label=fit(pl$CDS), hjust=0, size=4.3, color=cds_col) +
  scale_x_continuous(breaks=seq(0, 40000, 2500)) +
  labs(x="Plasmid length", y="G+C / Gene content") + theme_s1

# Panel d
gd <- read.delim("FigS1/gene_gc.tsv")
gd$Fraction <- factor(gd$Fraction, c("Chromosome core", "Chromosome accessory", "Panplasmidome"))
frac_col <- c("Chromosome core"="black", "Chromosome accessory"="grey65", "Panplasmidome"="#E1A100")
meds <- aggregate(GC ~ Fraction, gd[gd$Fraction != "Chromosome accessory", ], median)

panel_d <- ggplot(gd, aes(GC, fill=Fraction)) +
  geom_histogram(aes(y=after_stat(density)), position=position_dodge(preserve="single"), alpha=0.95, binwidth=1) +
  geom_vline(data=meds, aes(xintercept=GC, color=Fraction), linetype="dashed", linewidth=0.8, show.legend=FALSE) +
  scale_fill_manual(values=frac_col, name=NULL) + scale_color_manual(values=frac_col) +
  scale_x_continuous(breaks=seq(10, 65, 5)) +
  labs(x="% GC content", y="density") + theme_s1 +
  theme(axis.text.x=element_text(angle=0, hjust=0.5, vjust=1), legend.position="inside",
        legend.position.inside=c(0.01, 0.97), legend.justification=c(0, 1), legend.text=element_text(size=11))

# Assemble
pop_leg <- get_legend(ggplot(pl, aes(Length, fill=Population)) + geom_histogram(bins=5) +
  scale_fill_manual(values=pop_col, drop=FALSE, guide=guide_legend(ncol=1)) +
  theme_void() + theme(legend.title=element_text(size=14, face="bold"), legend.text=element_text(size=12),
                       legend.key.size=unit(0.5, "cm")))
panels <- plot_grid(panel_a, panel_b, panel_c, panel_d, ncol=2, labels=c("a", "b", "c", "d"),
                    label_size=22, label_fontface="bold", align="hv", axis="tblr")
fig <- plot_grid(panels, pop_leg, ncol=2, rel_widths=c(1, 0.22))

ggsave("FigS1/FigS1.pdf", fig, width=14.5, height=11, device=cairo_pdf, bg="white")
