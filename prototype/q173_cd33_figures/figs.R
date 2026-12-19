# PROTOTYPE (#173): rough lab-meeting figure variants, throwaway.
suppressPackageStartupMessages({library(ggplot2); library(data.table)})
b <- "/beegfs/scratch/ieo6129/scmseq/peds_isoform_explore"
out <- file.path(b, "q173_figures"); dir.create(out, showWarnings = FALSE); Sys.chmod(out, "700")

g <- fread(file.path(b, "q172_rs12459419/per_sample_rs12459419.tsv"))
m <- fread(file.path(b, "q169_cd33_junctions/meta.tsv.gz"))
cat("meta cols:", paste(names(m), collapse = ","), "\n")
sm <- unique(m[, .(orig.ident, condition, classification)])
# per_sample uses raw names; donors raw = PALM_DON*
g <- merge(g, sm, by.x = "sample", by.y = "orig.ident", all.x = TRUE)
cat("unmatched:", g[is.na(condition), sample], "\n")
g[, genotype := factor(genotype, c("CC", "CT", "TT"))]
g[, condition := factor(condition, c("AML", "APL", "MDS", "healthy"))]
g[, patient := sub("_[ER]$", "", sample)]
g[, timepoint := fifelse(grepl("_R$", sample), "relapse", "diagnosis")]

MIN <- 20
cond_cols <- c(AML = "#257de0", APL = "#f47230", MDS = "#00b894", healthy = "#7a7a7a")
geno_cols <- c(CC = "#9dc8f7", CT = "#2370cd", TT = "#0e3d7e")
th <- theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        axis.title = element_text(colour = "grey25"), legend.position = "top", plot.title.position = "plot")
ylab_d2 <- "D2-CD33 fraction\n(exon 1→3 / informative junction UMIs)"
save <- function(p, f, w = 6, h = 5) ggsave(file.path(out, f), p, width = w, height = h, dpi = 150, bg = "white")

## Fig 1a: blast D2 by genotype, dot per sample, colour = condition
d1 <- g[n_inf_blast >= MIN]
med <- d1[, .(m = median(D2_blast), n = .N), by = genotype]
r <- d1[, cor(D2_blast, as.integer(genotype) - 1)]
p1a <- ggplot(d1, aes(genotype, D2_blast)) +
  geom_crossbar(data = med, aes(y = m, ymin = m, ymax = m), width = 0.5, colour = "grey30", linewidth = 0.4) +
  geom_point(aes(fill = condition), shape = 21, size = 3.2, colour = "grey25", stroke = 0.35,
             position = position_jitter(width = 0.12, seed = 1)) +
  geom_text(data = med, aes(y = 0.05, label = paste0("n=", n)), colour = "grey40", size = 3.5) +
  scale_fill_manual(values = cond_cols, drop = TRUE, name = NULL) +
  scale_y_continuous(limits = c(0, 0.85)) +
  labs(x = "rs12459419 genotype", y = ylab_d2,
       title = "Blast CD33 exon-2 skipping follows\nthe germline splice SNP rs12459419",
       subtitle = sprintf("one dot per sample, blasts (tierI), ≥%d informative UMIs\nPearson r with T-allele dosage = %.2f", MIN, r)) + th
save(p1a, "fig1a_blastD2_by_genotype.png")

## Fig 1b: same, blasts vs normal myeloid side by side
d1b <- rbind(
  g[n_inf_blast >= MIN, .(sample, genotype, condition, comp = "blasts", D2 = D2_blast)],
  g[n_inf_nonblast_myeloid >= MIN, .(sample, genotype, condition, comp = ifelse(condition == "healthy", "healthy donor myeloid", "normal myeloid (same patient)"), D2 = D2_nonblast_myeloid)])
d1b[, comp := factor(comp, c("blasts", "normal myeloid (same patient)", "healthy donor myeloid"))]
p1b <- ggplot(d1b, aes(genotype, D2, fill = comp)) +
  geom_point(shape = 21, size = 3, colour = "grey25", stroke = 0.35,
             position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.7, seed = 1)) +
  scale_fill_manual(values = c("#257de0", "#f47230", "#7a7a7a"), name = NULL) +
  scale_y_continuous(limits = c(0, 0.85)) +
  labs(x = "rs12459419 genotype", y = ylab_d2, title = "Same genotype effect in blasts and normal myeloid cells",
       subtitle = sprintf("one dot per sample × compartment, ≥%d informative UMIs", MIN)) + th
save(p1b, "fig1b_D2_by_genotype_compartments.png", w = 7.5)

## Fig 2: blast vs own normal myeloid, colour = genotype
d2 <- g[n_inf_blast >= MIN & n_inf_nonblast_myeloid >= MIN]
rho <- d2[, cor(D2_blast, D2_nonblast_myeloid, method = "spearman")]
don <- g[condition == "healthy" & n_inf_nonblast_myeloid >= MIN]
p2 <- ggplot(d2, aes(D2_nonblast_myeloid, D2_blast)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey70", linetype = 2) +
  geom_point(aes(fill = genotype), shape = 21, size = 3.4, colour = "grey25", stroke = 0.35) +
  geom_rug(data = don, aes(x = D2_nonblast_myeloid), inherit.aes = FALSE, sides = "b", colour = "grey30", linewidth = 0.8, length = unit(0.04, "npc")) +
  annotate("text", x = 0.05, y = 0.02, label = "ticks: healthy donors", hjust = 0, size = 3.3, colour = "grey35") +
  scale_fill_manual(values = geno_cols, name = "rs12459419") +
  coord_equal(xlim = c(0, 0.85), ylim = c(0, 0.85)) +
  labs(x = "D2 fraction, normal myeloid (same patient)", y = "D2 fraction, blasts",
       title = "Blasts look like their own normal myeloid cells",
       subtitle = sprintf("one dot per sample, ≥%d informative UMIs in both (n=%d)\nSpearman ρ = %.2f", MIN, nrow(d2), rho)) + th
save(p2, "fig2_blast_vs_normal.png", w = 6.2, h = 6.2)

## Fig 3a: blast D2 by clinical group, colour = genotype, E→R pairs connected
cls_order <- c("cured", "potentially_cured", "follow_up", "onset_relapse", "relapse")
d3 <- g[n_inf_blast >= MIN & classification %in% cls_order]
d3[, classification := factor(classification, cls_order)]
d3[, x := as.integer(classification) + (as.integer(genotype) - 2) * 0.18]
pairs <- d3[, if (.N == 2) .SD, by = patient]
p3a <- ggplot(d3, aes(x, D2_blast)) +
  geom_line(data = pairs, aes(group = patient), colour = "grey55", linewidth = 0.5) +
  geom_point(aes(fill = genotype), shape = 21, size = 3.2, colour = "grey25", stroke = 0.35) +
  scale_x_continuous(breaks = seq_along(cls_order), labels = sub("_", "\n", cls_order)) +
  scale_fill_manual(values = geno_cols, name = "rs12459419") + scale_y_continuous(limits = c(0, 0.85)) +
  labs(x = NULL, y = ylab_d2, title = "Clinical groups: genotype, not outcome, drives the spread",
       subtitle = "descriptive only; lines join diagnosis→relapse of the same patient") + th
save(p3a, "fig3a_blastD2_by_group.png", w = 7.5)

## Fig 3b: genotype-adjusted (D2 minus genotype median), same layout
d3[, resid := D2_blast - median(D2_blast), by = genotype]
pairs <- d3[, if (.N == 2) .SD, by = patient]
p3b <- ggplot(d3, aes(x, resid)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_line(data = pairs, aes(group = patient), colour = "grey55", linewidth = 0.5) +
  geom_point(aes(fill = genotype), shape = 21, size = 3.2, colour = "grey25", stroke = 0.35) +
  scale_x_continuous(breaks = seq_along(cls_order), labels = sub("_", "\n", cls_order)) +
  scale_fill_manual(values = geno_cols, name = "rs12459419") +
  labs(x = NULL, y = "blast D2 minus genotype median", title = "After removing genotype: little left by outcome",
       subtitle = "descriptive only; lines join diagnosis→relapse of the same patient") + th
save(p3b, "fig3b_blastD2_resid_by_group.png", w = 7.5)

fwrite(g[, .(sample, genotype, condition, classification, D2_blast, n_inf_blast, D2_nonblast_myeloid, n_inf_nonblast_myeloid)],
       file.path(out, "fig_input_per_sample.tsv"), sep = "\t")
print(med); cat("r =", r, " rho =", rho, " n2 =", nrow(d2), "\n")
print(d3[, .(n = .N, med_resid = round(median(resid), 3)), by = classification])
Sys.chmod(list.files(out, full.names = TRUE), "600")
