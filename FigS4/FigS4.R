# Figure S4 (panels a-b: run FigS4/FigS4_structures.tcl with VMD first)

library(ggplot2); library(cowplot); library(grid)

# Panels a-b
read_tga <- function(f){
  r <- readBin(f, "raw", file.size(f))
  w <- sum(as.integer(r[13:14]) * c(1, 256)); h <- sum(as.integer(r[15:16]) * c(1, 256))
  img <- aperm(array(as.integer(r[-(1:18)])[seq_len(3*w*h)] / 255, c(3, w, h))[3:1, , if(bitwAnd(as.integer(r[18]), 32) > 0) seq_len(h) else h:1], c(3, 2, 1))
  used <- apply(img < 0.98, 1:2, any)
  rows <- range(which(rowSums(used) > 0)); cols <- range(which(colSums(used) > 0))
  img[rows[1]:rows[2], cols[1]:cols[2], ]
}
structure_panel <- function(f, cols, legend_y){
  img <- read_tga(f)
  box <- c(0.88, 0.80)
  fit <- min(box[1] * 4.22 / ncol(img), box[2] * 4.8 / nrow(img))
  w <- fit * ncol(img) / 4.22; h <- fit * nrow(img) / 4.8
  y0 <- if(legend_y < 0.5) 0.14 else 0.04
  p <- ggdraw() + draw_grob(rasterGrob(img, interpolate=TRUE), x=0.5 - w/2, y=y0 + (box[2] - h)/2 + 0.04, width=w, height=h)
  for(i in seq_along(cols)){
    x <- 0.2 + 0.4 * (i - 1)
    p <- p + draw_grob(rectGrob(x, legend_y, 0.05, 0.04, gp=gpar(fill=cols[[i]], col="black"))) +
      draw_label(names(cols)[i], x + 0.045, legend_y, hjust=0, fontface="bold", size=16)
  }
  p
}
panel_a <- structure_panel("FigS4/FigS4_a.tga", c(C1="#1892D0", TfiA="#F08C00"), 0.06)
panel_b <- structure_panel("FigS4/FigS4_b.tga", c(YafQ="#00BE00", TfiT="#F08C00"), 0.94)

# Panel c
tm <- read.delim("FigS4/tmscore.tsv", row.names=1, check.names=FALSE)
lv <- rownames(tm)
df <- expand.grid(row=lv, col=lv, stringsAsFactors=FALSE)
df$val <- tm[cbind(df$row, df$col)]
df <- df[match(df$row, lv) > match(df$col, lv), ]
df$col <- factor(df$col, lv[1:5])
df$row <- factor(df$row, rev(lv[2:6]))

panel_c <- ggplot(df, aes(col, row, fill=val)) +
  geom_tile(color="grey85", linewidth=1) +
  geom_text(aes(label=sprintf("%.2f", val), color=val > 0.5), fontface="bold", size=5, show.legend=FALSE) +
  scale_color_manual(values=c("TRUE"="white", "FALSE"="black")) +
  scale_fill_gradient(low="white", high="#B2182B", limits=c(0, 1), breaks=seq(0, 1, 0.25), name="TM-score") +
  annotate("segment", x=3.5, xend=3.5, y=0.5, yend=5.5, linewidth=1.2, color="grey20") +
  annotate("segment", x=0.5, xend=5.5, y=3.5, yend=3.5, linewidth=1.2, color="grey20") +
  coord_equal() + labs(x=NULL, y=NULL) +
  theme_minimal(base_size=14) +
  theme(axis.text.x=element_text(angle=45, hjust=1, face="bold", color="black"),
        axis.text.y=element_text(face="bold", color="black"), panel.grid=element_blank(),
        legend.key.height=unit(1.2, "cm"), legend.title=element_text(face="bold"))

# Assemble
fig <- plot_grid(panel_a, panel_b, panel_c, nrow=1, rel_widths=c(820, 820, 1080),
                 labels=c("a", "b", "c"), label_size=24, label_fontface="bold")
ggsave("FigS4/FigS4.pdf", fig, width=14, height=4.8, device=cairo_pdf, bg="white")
