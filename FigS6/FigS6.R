# Figure S6

library(ggplot2)

# Data
pop_col <- c(HpAfrica2="#000000", hspAfrica1SAfrica="#D9D9D9", hspAfrica1WAfrica="#7F7F7F", hspAfrica1NAmerica="#947145",
  hspAfrica1MiscAmerica="#B08958", hpNEAfrica="#008041", hspCNEAfrica="#A3D399", hspNEurope="#d62fae",
  hspEurasia="#DB5ABC", hspSWEuropeChile="#aacde3", hspSWEurope="#E6A5D6", hspSWEuropeLatinAmerica="#0096FF",
  HpAsia2="#FFD966", hspUraI="#FAB778", hpNorthAsia="#EB3D4F", hspEAsia="#C93342", hspIndigenousAmerica="#7B4BA0",
  hpSahul="#D5B7ED")
pca <- read.csv("FigS6/pca.csv")
var <- read.csv("FigS6/variance.csv")
pca$Plasmid <- factor(pca$Plasmid, c(0, 1), c("Plasmid-free (control)", "Plasmid-carrying (case)"))
pairs <- pca[!is.na(pca$Pair), ]

# Plot
fig <- ggplot(pca, aes(PC1, PC2, color=Population)) +
  geom_point(aes(shape=Plasmid), size=3, alpha=0.7) +
  geom_line(data=pairs, aes(group=Pair), linetype="dotted", color="black") +
  scale_color_manual(values=pop_col) +
  labs(x=sprintf("PC1 (%.1f%%)", var$Percent[1]), y=sprintf("PC2 (%.1f%%)", var$Percent[2]),
       color="Population stratification", shape="Case/Control") +
  theme_minimal() +
  theme(axis.title=element_text(size=14), axis.text=element_text(size=12),
        legend.title=element_text(size=14), legend.text=element_text(size=12))
ggsave("FigS6/FigS6.pdf", fig, width=8, height=6)
