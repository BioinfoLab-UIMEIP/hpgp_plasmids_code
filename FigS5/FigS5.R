# Figure S5 (panel c: run FigS5/FigS5_structure.tcl with VMD first)

library(ggplot2); library(cowplot); library(grid)

# Data
ts <- read.csv("FigS5/md_timeseries.csv")
col_t <- "#D7191C"; col_a <- "#2C7BB6"; col_cterm <- "#159FB8"; col_glu <- "#C9A000"
theme_md <- theme_bw(base_size=22) +
  theme(panel.grid.minor=element_blank(), axis.text=element_text(size=18), axis.title=element_text(size=22))

# Panel a
rmsd <- data.frame(t=ts$Time_ns, y=c(ts$RMSD_complex, ts$RMSD_FicT, ts$RMSD_FicA),
  s=factor(rep(c("Complex", "FicT (toxin)", "FicA (antitoxin)"), each=nrow(ts)),
           c("Complex", "FicT (toxin)", "FicA (antitoxin)")))
rmsd$y[rmsd$y > 15] <- NA

panel_a <- ggplot(rmsd, aes(t, y, color=s)) +
  geom_line(linewidth=0.5) +
  scale_color_manual(values=c("grey30", col_t, col_a)) +
  coord_cartesian(ylim=c(0, 9)) +
  labs(x="time (ns)", y=expression("RMSD ("*ring(A)*")")) + theme_md +
  theme(legend.position="inside", legend.position.inside=c(0.02, 0.98), legend.justification=c(0, 1),
        legend.title=element_blank(), legend.text=element_text(size=15), legend.key.size=unit(0.55, "cm"),
        legend.background=element_rect(fill=alpha("white", 0.85), color="grey80"), plot.margin=margin(5.5, 5.5, 5.5, 25))

# Panel b
panel_b <- ggplot(ts) +
  annotate("rect", xmin=-Inf, xmax=Inf, ymin=0, ymax=4, fill="#7fbf7b", alpha=0.30) +
  annotate("text", x=75, y=1.3, label="contact zone (< 4) - active site occluded", size=6, color="#2f7a2f") +
  geom_line(aes(Time_ns, Dist_Glu28_His31), color=col_glu, linewidth=0.5) +
  geom_line(aes(Time_ns, Dist_Cterm_His31), color=col_cterm, linewidth=0.5) +
  annotate("text", x=2, y=5.5, label="FicA C-terminus to His31", color=col_cterm, size=5, hjust=0, fontface="bold") +
  annotate("text", x=2, y=13.1, label="FicA Glu28 to His31 (not engaged)", color=col_glu, size=5, hjust=0, fontface="bold") +
  coord_cartesian(ylim=c(0, 13.6)) +
  labs(x="time (ns)", y=expression("min distance to His31 ("*ring(A)*")")) + theme_md +
  theme(plot.margin=margin(5.5, 5.5, 5.5, 25))

# Panel c
r <- readBin("FigS5/FigS5_c.tga", "raw", file.size("FigS5/FigS5_c.tga"))
w <- sum(as.integer(r[13:14]) * c(1, 256)); h <- sum(as.integer(r[15:16]) * c(1, 256))
img <- aperm(array(as.integer(r[-(1:18)])[seq_len(3*w*h)] / 255, c(3, w, h))[3:1, , if(bitwAnd(as.integer(r[18]), 32) > 0) seq_len(h) else h:1], c(3, 2, 1))
used <- apply(img < 0.98, 1:2, any)
rows <- range(which(rowSums(used) > 0)); cols <- range(which(colSums(used) > 0))
img <- img[rows[1]:rows[2], cols[1]:cols[2], ]
W <- ncol(img); H <- nrow(img)
key <- data.frame(
  lab=c("FicA (antitoxin)", "FicT (toxin)", "His31 (catalytic)", "FicA C-terminus (clamp)", "Glu28 (canonical inhibitory residue)"),
  col=c("#2C7BB6", "#D7191C", "#FFFFFF", "#17BECF", "#FFD500"), y=seq(-0.045, -0.275, length.out=5) * H)

panel_c <- ggplot() +
  annotation_custom(rasterGrob(img, interpolate=TRUE), xmin=0, xmax=W, ymin=0, ymax=H) +
  annotate("rect", xmin=0.01*W, xmax=0.75*W, ymin=-0.32*H, ymax=-0.005*H, fill="white", alpha=0.72, color="grey70", linewidth=0.3) +
  geom_point(data=key, aes(x=0.045*W, y=y), fill=key$col, shape=22, size=5, color="grey20", stroke=0.5) +
  geom_text(data=key, aes(x=0.085*W, y=y, label=lab), hjust=0, size=5, fontface="bold") +
  coord_fixed(xlim=c(0, W), ylim=c(-0.35*H, H), expand=FALSE, clip="off") +
  theme_void()

# Assemble
fig <- plot_grid(plot_grid(panel_a, panel_b, ncol=1, labels=c("a", "b"), label_size=32, label_fontface="bold"),
                 panel_c, nrow=1, rel_widths=c(1.25, 1), labels=c("", "c"), label_size=32, label_fontface="bold")
ggsave("FigS5/FigS5.pdf", fig, width=14, height=8.5, device=cairo_pdf, bg="white")
