# Figure S3 (panel a: run FigS3/FigS3_structure.tcl with VMD first)

library(ggplot2); library(cowplot); library(grid)

# Data
ts <- read.csv("FigS3/md_timeseries.csv")
rmsd <- data.frame(t=ts$Time_ns, y=c(ts$RMSD_YafQ, ts$RMSD_C1, ts$RMSD_Binding),
  Chain=factor(rep(c("YafQ", "C1", "Binding"), each=nrow(ts)), c("YafQ", "C1", "Binding")))
col <- c(YafQ="#E69F00", C1="#0072B2", Binding="#009E73")
theme_md <- theme_test(base_size=14) +
  theme(axis.text=element_text(color="grey30"), axis.title=element_text(color="black"), plot.margin=margin(5.5, 5.5, 5.5, 22))
no_x <- theme(axis.ticks.x=element_blank(), axis.text.x=element_blank(), axis.title.x=element_blank())

# Panels b-d
panel_b <- ggplot(rmsd, aes(t, y, color=Chain)) + geom_line() +
  scale_color_manual(values=col) + labs(y="RMSD (A)") + theme_md + no_x
panel_c <- panel_b + ylim(0, 2.5)
panel_d <- ggplot(ts, aes(Time_ns, Energy_Total)) + geom_line(color="#D55E00") +
  labs(x="Time (ns)", y="Energy Kcal/mol") + theme_md

# Panel a
r <- readBin("FigS3/FigS3_a.tga", "raw", file.size("FigS3/FigS3_a.tga"))
w <- sum(as.integer(r[13:14]) * c(1, 256)); h <- sum(as.integer(r[15:16]) * c(1, 256))
img <- aperm(array(as.integer(r[-(1:18)])[seq_len(3*w*h)] / 255, c(3, w, h))[3:1, , if(bitwAnd(as.integer(r[18]), 32) > 0) seq_len(h) else h:1], c(3, 2, 1))
used <- apply(img < 0.98, 1:2, any)
rows <- range(which(rowSums(used) > 0)); cols <- range(which(colSums(used) > 0))
img <- img[rows[1]:rows[2], cols[1]:cols[2], ]
panel_a <- ggplot() + annotation_custom(rasterGrob(img, interpolate=TRUE), xmin=0, xmax=1, ymin=0, ymax=1) +
  annotate("text", x=c(0.2, 0.7), y=c(0.6, 0.62), label=c("YafQ", "C1"), color=col[c("YafQ", "C1")], size=7, fontface="bold") +
  coord_fixed(ratio=nrow(img) / ncol(img), xlim=c(-0.03, 1.02), ylim=c(-0.02, 1.03), expand=FALSE) + theme_void()

# Assemble
leg <- get_legend(panel_b + theme(legend.title=element_text(size=14), legend.text=element_text(size=12)))
no_leg <- theme(legend.position="none")
plots <- plot_grid(panel_b + no_leg, panel_c + no_leg, panel_d, ncol=1, align="v", axis="lr",
                   labels=c("b)", "c)", "d)"), label_size=20, label_fontface="plain", label_x=0,
                   rel_heights=c(1, 1, 1.15))
right <- plot_grid(plots, plot_grid(leg, NULL, ncol=1, rel_heights=c(1, 2.15)), nrow=1, rel_widths=c(1, 0.16))
fig <- plot_grid(panel_a, right, nrow=1, rel_widths=c(0.7, 1), labels=c("a)", ""), label_size=20, label_fontface="plain")
ggsave("FigS3/FigS3.pdf", fig, width=17, height=8, device=cairo_pdf, bg="white")
