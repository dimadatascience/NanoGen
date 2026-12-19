# PROTOTYPE (#173): slide-3 schematic of the difference-in-differences design. No data read.
suppressPackageStartupMessages(library(ggplot2))
out <- "/beegfs/scratch/ieo6129/scmseq/peds_isoform_explore/q173_figures"

box <- data.frame(
  x = c(1, 4.4, 1, 4.4), y = c(3, 3, 1, 1),
  lab = c("Patient blasts\ntierI HSC_MPP + Early myeloid",
          "Patient mature myeloid\nnon-tierI Late myeloid + Mono",
          "Healthy donor immature\nHSC_MPP + Early myeloid",
          "Healthy donor mature\nLate myeloid + Mono"),
  who = c("patient", "patient", "donor", "donor"))
fill <- c(patient = "#257de0", donor = "#7a7a7a")
w <- 1.1; h <- 0.5

p <- ggplot() +
  geom_rect(data = box, aes(xmin = x - w, xmax = x + w, ymin = y - h, ymax = y + h, fill = who),
            alpha = 0.14, colour = NA) +
  geom_rect(data = box, aes(xmin = x - w, xmax = x + w, ymin = y - h, ymax = y + h, colour = who),
            fill = NA, linewidth = 0.6) +
  geom_text(data = box, aes(x, y, label = lab), size = 4, lineheight = 0.95, colour = "grey15") +
  # within-stage differences (vertical arrows)
  annotate("segment", x = 1, xend = 1, y = 1 + h + 0.05, yend = 3 - h - 0.05,
           arrow = arrow(length = unit(0.18, "cm"), ends = "both"), colour = "grey25") +
  annotate("segment", x = 4.4, xend = 4.4, y = 1 + h + 0.05, yend = 3 - h - 0.05,
           arrow = arrow(length = unit(0.18, "cm"), ends = "both"), colour = "grey25") +
  annotate("text", x = 0.92, y = 2, label = "Δ immature", size = 4, hjust = 1, colour = "grey15") +
  annotate("text", x = 4.48, y = 2, label = "Δ mature", size = 4, hjust = 0, colour = "grey15") +
  # DiD
  annotate("text", x = 2.7, y = 2.12, label = "DiD = Δ immature − Δ mature", size = 4.6, fontface = "bold", colour = "grey10") +
  annotate("text", x = 2.7, y = 1.82, size = 3.4, colour = "grey30", lineheight = 0.95,
           label = "per gene, on the share of each 3′-end class") +
  # column / row headers
  annotate("text", x = c(1, 4.4), y = 3.75, label = c("Immature stage", "Mature stage"), size = 4.2, fontface = "bold", colour = "grey20") +
  annotate("text", x = -0.75, y = c(3, 1), label = c("Same\npatient", "3 healthy\ndonors"), size = 4, fontface = "bold",
           colour = c("#257de0", "grey35"), lineheight = 0.95) +
  # what cancels
  annotate("text", x = 5.8, y = 3.15, hjust = 0, size = 3.6, colour = "grey20", lineheight = 1.05,
           label = "Cancels\n• germline (e.g. CD33 splice SNP)\n• library / batch of that patient\n   (shared by both of their compartments)\n• maturation (each Δ within one stage)") +
  annotate("text", x = 5.8, y = 1.35, hjust = 0, size = 3.6, colour = "grey20", lineheight = 1.05,
           label = "Leaves\n• what is specific to blasts") +
  # bottom: model + result
  annotate("text", x = -1.1, y = -0.1, hjust = 0, size = 3.5, colour = "grey25", lineheight = 1.05,
           label = paste0("Unit: isoforms grouped by 3′ end (alternative last exon / tandem 3′ UTR); quasibinomial GLM ~ individual + stage + blast term.\n",
                          "12 AML diagnosis samples + 3 donors; 2,811 genes tested. Hit = BH < 0.05, |DiD| ≥ 0.10, same sign in ≥ 75% of patients.")) +
  annotate("text", x = -1.1, y = -0.62, hjust = 0, size = 4.2, fontface = "bold", colour = "grey10",
           label = "Result: 0 hits.  Fake-donor nulls (20 runs): median 0.  Top near-misses (PADI4, NUP98) fail a read-end check.") +
  scale_fill_manual(values = fill, guide = "none") + scale_colour_manual(values = fill, guide = "none") +
  coord_cartesian(xlim = c(-1.2, 8.8), ylim = c(-0.8, 3.95), clip = "off") +
  labs(title = "Is any 3′-end isoform shift specific to blasts?",
       subtitle = "Difference-in-differences against healthy donors, controlled within each patient") +
  theme_void(base_size = 13) +
  theme(plot.title = element_text(face = "bold", size = 16), plot.subtitle = element_text(colour = "grey30"),
        plot.title.position = "plot", plot.margin = margin(12, 16, 12, 12))

ggsave(file.path(out, "fig_slide3_did_schematic.png"), p, width = 13, height = 6.4, dpi = 150, bg = "white")
Sys.chmod(file.path(out, "fig_slide3_did_schematic.png"), "600")
