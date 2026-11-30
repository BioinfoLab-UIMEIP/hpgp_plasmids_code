# Figure 6

library(ggplot2); library(ggrepel); library(cowplot)

# Panel a
gw <- read.delim("Fig6/gwas.tsv")
gw$Type <- factor(gw$Type, c("Unitigs", "SNPs", "Genes"))
type_col <- c(Genes="#B22222", SNPs="#B8860B", Unitigs="#36648B")
type_shape <- c(Genes=0, SNPs=1, Unitigs=2)

panel_a <- ggplot(gw, aes(Position, MinusLog10P, color=Type, shape=Type)) +
  geom_point(alpha=0.5, size=2.2) +
  geom_hline(yintercept=5, linetype="dashed", color="darkred") +
  geom_text_repel(data=gw[gw$Label != "", ], aes(label=Label), color="black", size=4, seed=42, ylim=c(5.6, 9), nudge_y=1, force=2, box.padding=0.5,
                  min.segment.length=0, max.overlaps=Inf, max.time=5, max.iter=1e5, show.legend=FALSE) +
  scale_color_manual(values=type_col, breaks=names(type_col), name="Variant type") +
  scale_shape_manual(values=type_shape, breaks=names(type_col), name="Variant type") +
  scale_y_continuous(breaks=c(4, 6, 8), limits=c(NA, 9)) +
  labs(x="Position on reference genome (bp)", y=expression(-log[10](lrt~pvalue))) +
  theme_classic(base_size=18) +
  theme(axis.text=element_text(color="grey30"), legend.text=element_text(size=14))

# Panel b
iv <- read.delim("Fig6/interactions.tsv", check.names=FALSE)
iv$Class <- ifelse(iv$MinusLog10P > 4, iv$Interaction, "Not Significant")
iv$Class <- factor(iv$Class, c("Co-occurrence", "Mutual Exclusion", "Not Significant"))
iv$Shape <- ifelse(iv$Class != "Mutual Exclusion", 16, ifelse(iv$Direction == "Chromosome > plasmid", 17, 6))
class_col <- c("Co-occurrence"="#1f78b4", "Mutual Exclusion"="#e31a1c", "Not Significant"="grey80")

gene <- function(x) ifelse(grepl("^[a-z]{3}[A-Z0-9]{0,2}$|^(rep|mob)_[ab]$", x), sprintf('italic("%s")', x), sprintf('"%s"', x))
iv$Label <- sprintf('%s~"|"~%s', gene(iv$Chromosome), gene(iv$Plasmid))
direct <- iv[is.na(iv$Number) & iv$Class != "Not Significant", ]
mid <- direct[direct$MinusLog10P < 9 & direct$Class != "Co-occurrence", ]
left <- mid[mid$Log2OR < -2.4, ]; right <- mid[mid$Log2OR >= -2.4, ]
numbered <- iv[!is.na(iv$Number), ]
numbered <- numbered[order(numbered$Number), ]

volcano <- ggplot(iv, aes(Log2OR, MinusLog10P, color=Class, shape=Shape)) +
  geom_hline(yintercept=4, linetype="dashed", color="grey60") +
  geom_vline(xintercept=c(-1, 1), linetype="dashed", color="grey60") +
  geom_point(size=4, alpha=0.8) +
  geom_text(data=direct[direct$MinusLog10P >= 9, ], aes(label=Label), parse=TRUE, hjust=0, nudge_x=0.15, size=4, color="black") +
  geom_text_repel(data=direct[direct$Class == "Co-occurrence", ], aes(label=Label), parse=TRUE,
                  color="black", size=4, seed=42, hjust=0, nudge_x=0.15, direction="y",
                  min.segment.length=0, segment.size=0.4, max.overlaps=Inf, show.legend=FALSE) +
  geom_text_repel(data=left, aes(label=Label), parse=TRUE, color="black", size=4, seed=42, hjust=1,
                  nudge_x=-0.2, direction="y", min.segment.length=0, segment.size=0.4, max.overlaps=Inf, show.legend=FALSE) +
  geom_text_repel(data=right, aes(label=Label), parse=TRUE, color="black", size=4, seed=42, hjust=0,
                  nudge_x=0.1 - right$Log2OR, ylim=c(7, NA), direction="y", min.segment.length=0, segment.size=0.4, max.overlaps=Inf,
                  show.legend=FALSE) +
  geom_text_repel(data=numbered, aes(label=Number), color="black", size=4, seed=42, force=3, box.padding=0.4,
                  min.segment.length=0, segment.size=0.4, max.overlaps=Inf, show.legend=FALSE) +
  scale_color_manual(values=class_col, guide="none") + scale_shape_identity() +
  scale_x_continuous(breaks=seq(-4, 0, 2), limits=c(-5.2, 3.2)) +
  scale_y_continuous(breaks=seq(4, 16, 4)) +
  labs(x="log2(OR) shrunk", y="-log10(p-value)") +
  theme_minimal(base_size=18) +
  theme(axis.text=element_text(color="black"), panel.grid.minor=element_blank())

# Legends
dummy <- data.frame(x=1, y=1, v=factor(names(class_col), names(class_col)))
leg_class <- get_legend(ggplot(dummy, aes(x, y, color=v)) + geom_point(size=4) +
  scale_color_manual(values=class_col, name="Interaction type") +
  theme_void() + theme(legend.title=element_text(size=16, face="bold"), legend.text=element_text(size=15)))
dirs <- c("Chromosome > plasmid", "Chromosome < plasmid")
leg_dir <- get_legend(ggplot(data.frame(x=1, y=1, v=factor(dirs, dirs)), aes(x, y, shape=v)) +
  geom_point(size=4, color=class_col[["Mutual Exclusion"]]) +
  scale_shape_manual(values=c(17, 6), name="Direction of mutual exclusion") +
  theme_void() + theme(legend.title=element_text(size=16, face="bold"), legend.text=element_text(size=15)))

key <- do.call(rbind, lapply(seq_along(dirs), function(i){
  n <- numbered[numbered$Direction == dirs[i], ]
  data.frame(x=i - 1, y=-seq_len(nrow(n)), label=sprintf('"%d: "~%s', n$Number, gene(n$Chromosome)) |>
    paste0(sprintf('~"|"~%s', gene(n$Plasmid))))
}))
key_heads <- data.frame(x=0:1, y=1, label=dirs)
key_plot <- ggplot() +
  geom_text(data=key_heads, aes(x, y, label=label), hjust=0, fontface="bold", size=4.2) +
  geom_text(data=key, aes(x, y, label=label), parse=TRUE, hjust=0, size=3.6) +
  scale_x_continuous(limits=c(0, 2)) + theme_void()

# Assemble
right <- plot_grid(plot_grid(leg_class, leg_dir, ncol=1), key_plot, ncol=1, rel_heights=c(1, 1.2))
panel_b <- plot_grid(volcano, right, nrow=1, rel_widths=c(1.75, 1.35))
fig <- plot_grid(panel_a, panel_b, ncol=1, rel_heights=c(1.15, 1.5), labels=c("a", "b"),
                 label_size=24, label_fontface="bold")

ggsave("Fig6/Fig6.pdf", fig, width=13, height=11.5, device=cairo_pdf, bg="white")
