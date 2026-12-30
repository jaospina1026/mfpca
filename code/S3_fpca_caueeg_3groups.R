# Supplementary Code S3. FPCA application to CAUEEG (Section 4).
# Input: export_R_3groups/ (Part A of the notebook). Steps: normative age
# adjustment, penalized B-spline smoothing (GCV), univariate FPCA, MFPCA
# (Happ-Greven), ANCOVA group tests and band-power reference.
# Packages: fda, ggplot2, splines. Outputs: cfg$output_dir.

suppressPackageStartupMessages({
  library(fda)
  library(ggplot2)
  library(splines)
})

# =============================================================================
# 0. Configuration
# =============================================================================
cfg <- list(
  data_dir      = "export_R_3groups",
  output_dir    = "outputs_fpca_3groups",
  level         = "region",      # "region" (3 curves per subject) or "channel" (19)
  freq_range_hz = c(2, 30),      # analysed frequency range (1-2 Hz attenuated by the 1 Hz filter)
  adjust_age    = TRUE,
  age_method    = "spline",      # normative age curve: "spline" (natural cubic, 3 df) or "linear"
  fit_on        = "all",         # "all" or "train"
  nbasis        = 30,            # cubic B-splines
  log_lambdas   = seq(-6, 2, by = 0.5),
  pve_uni       = 0.99,          # variance retained by each univariate FPCA
  max_pc_uni    = 10,
  n_pc_multi    = 6,             # multivariate components reported
  n_pc_plot     = 3,             # components plotted
  plot_channels = c("Fz", "Cz", "Pz", "O1"),  # if level = "channel"
  sign_band     = c(8, 13),      # sign convention: positive mean loading in this band
  bands         = list(delta = c(1, 4), theta = c(4, 8), alpha = c(8, 13), beta = c(13, 30)),
  show_plots    = FALSE          # TRUE: also draw each figure in the notebook / plot window
)
# cfg_user (e.g., from the notebook) overrides the defaults
if (exists("cfg_user", envir = globalenv())) {
  cfg <- modifyList(cfg, get("cfg_user", envir = globalenv()))
  rm("cfg_user", envir = globalenv())
}
if (!dir.exists(cfg$data_dir) && dir.exists("export_R_3grupos")) cfg$data_dir <- "export_R_3grupos"
dir.create(cfg$output_dir, showWarnings = FALSE)
options(width = 160)

group_levels <- c(Normal = "Normal", MCI = "MCI", Dementia = "Dementia")
group_col <- c(Normal = "#2a78d6", MCI = "#eb6834", Dementia = "#1baf7a")
regions   <- c("anterior", "central", "posterior")
channels  <- c("Fp1","F3","C3","P3","O1","Fp2","F4","C4","P4","O2",
               "F7","T3","T5","F8","T4","T6","Fz","Cz","Pz")
channel_order <- c("Fp1","Fp2","F7","F3","Fz","F4","F8","T3","C3","Cz","C4","T4",
                   "T5","P3","Pz","P4","T6","O1","O2")

# Figure style (revision): Helvetica-type font and sizes that stay legible at print width
if (!exists("save_fig")) {
  FIG_FAMILY <- local({
    fams <- tryCatch(suppressWarnings(system("fc-list : family", intern = TRUE)), error = function(e) character(0))
    if (any(grepl("Nimbus Sans", fams))) "Nimbus Sans" else if (any(grepl("Liberation Sans", fams))) "Liberation Sans" else "sans"
  })
  ggplot2::update_geom_defaults("text", list(family = FIG_FAMILY))
  save_fig <- function(path, p, w = 9, h = 5) {
    W <- if (w >= 8) 13.7 / 2.54 else 11.4 / 2.54     # print width in inches: MDPI text width or narrower
    H <- h * W / w                                     # same aspect ratio as the original layout
    png_cairo <- function(filename, width, height, ...)          # cairo renders plotmath symbols (eta, psi) correctly
      grDevices::png(filename, width = width, height = height, units = "in", res = 600, type = "cairo", bg = "white")
    ggplot2::ggsave(path, p, width = W, height = H, device = png_cairo)
    ggplot2::ggsave(sub("\\.png$", ".pdf", path), p, width = W, height = H, bg = "white", device = grDevices::cairo_pdf)
    invisible(path)
  }
}
theme_paper <- theme_minimal(base_size = 9, base_family = FIG_FAMILY) +
  theme(panel.grid.minor = element_blank(), plot.title = element_blank(), plot.subtitle = element_blank(),
        axis.text = element_text(size = rel(0.9), colour = "grey15"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(3, "pt"),
        panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
        strip.text = element_text(face = "bold"),
        legend.position = "top")
save_plot <- function(p, name, w = 9, h = 5) {
  if (isTRUE(cfg$show_plots)) print(p)
  save_fig(file.path(cfg$output_dir, name), p, w, h)
}

# =============================================================================
# 1. Data
# =============================================================================
find_file <- function(...) {                      # English names first, Spanish names as fallback
  cand <- file.path(cfg$data_dir, c(...))
  f <- cand[file.exists(cand)][1]
  if (is.na(f)) stop("File not found in ", cfg$data_dir, ": ", paste(c(...), collapse = " / "))
  f
}
read_csv_serial <- function(path, ...) read.csv(path, colClasses = c(serial = "character"), ...)
meta  <- read_csv_serial(find_file("metadata.csv", "metadatos.csv"))
freqs <- read.csv(find_file("frequencies.csv", "frecuencias.csv"))$freq_hz
n <- nrow(meta); n_f <- length(freqs)

meta$group <- factor(group_levels[meta$class_name], levels = group_levels)
stopifnot(!anyNA(meta$group))
meta$group <- droplevels(meta$group)
if (nlevels(meta$group) < 3)
  warning(sprintf("The data only contain %s. For the three groups use the export from section 14 of the data-loading notebook (export_R_3groups).",
                  paste(levels(meta$group), collapse = " and ")), call. = FALSE)
meta$fit <- if (cfg$fit_on == "all") TRUE else meta$split == cfg$fit_on

if (cfg$level == "region") {
  Y <- lapply(regions, function(r) {
    d <- read_csv_serial(find_file(sprintf("logpsd_%s_mean.csv", r), sprintf("logpsd_%s_media.csv", r)))
    stopifnot(identical(d$serial, meta$serial), ncol(d) == n_f + 1)
    unname(as.matrix(d[, -1]))
  })
  names(Y) <- regions
  plot_elements <- regions
} else {
  long <- read.csv(find_file("logpsd_channels_long.csv", "logpsd_canales_largo.csv"),
                   colClasses = c(serial = "character"))
  names(long)[names(long) == "canal"] <- "channel"
  n_ch <- length(channels)
  stopifnot(nrow(long) == n * n_ch * n_f,
            identical(long$serial[(seq_len(n) - 1) * n_ch * n_f + 1], meta$serial),
            identical(as.character(long$channel[(seq_len(n_ch) - 1) * n_f + 1]), channels),
            isTRUE(all.equal(long$freq_hz[seq_len(n_f)], freqs)))
  A <- array(long$logpsd, dim = c(n_f, n_ch, n))
  Y <- lapply(seq_len(n_ch), function(c) t(A[, c, ]))
  names(Y) <- channels
  rm(long, A)
  plot_elements <- cfg$plot_channels
}
elements <- names(Y)

# Analysed frequency range
sel_f <- freqs >= cfg$freq_range_hz[1] - 1e-9 & freqs <= cfg$freq_range_hz[2] + 1e-9
freqs <- freqs[sel_f]; n_f <- length(freqs)
Y <- lapply(Y, function(M) M[, sel_f, drop = FALSE])
Y_raw <- Y

cat(sprintf("%d subjects | %d curves per subject (%s) | %d frequencies (%.1f-%.1f Hz)\n",
            n, length(Y), cfg$level, n_f, min(freqs), max(freqs)))
print(table(meta$group, meta$split))
cat(sprintf("Model fitted on: %s (%d subjects)\n", cfg$fit_on, sum(meta$fit)))

# =============================================================================
# 2. Normative age adjustment (fitted in normals; ages clamped to their range)
# =============================================================================
ref <- meta$group == "Normal" & meta$fit
age_ref <- mean(meta$age[ref])
age_design <- function(a) {
  if (cfg$age_method == "linear") return(cbind(1, a - age_ref))
  cbind(1, predict(age_basis, pmin(pmax(a, min(meta$age[ref])), max(meta$age[ref]))))
}
if (cfg$age_method != "linear") age_basis <- ns(meta$age[ref], df = 3)
age_effect <- function(M) {                     # subjects x frequencies: m(age) - m(age_ref)
  Xr <- age_design(meta$age[ref])
  coef <- solve(crossprod(Xr), crossprod(Xr, M[ref, , drop = FALSE]))
  age_design(meta$age) %*% coef - matrix(age_design(age_ref) %*% coef, nrow(M), ncol(M), byrow = TRUE)
}
age_curve <- NULL
if (cfg$adjust_age) {
  eff <- lapply(Y, age_effect)
  for (e in elements) Y[[e]] <- Y[[e]] - eff[[e]]
  # Normative age effect at 55, 65, 75 and 85 years relative to the reference age
  ages_show <- c(55, 65, 75, 85)
  age_curve <- do.call(rbind, lapply(elements, function(e) {
    Xr <- age_design(meta$age[ref])
    coef <- solve(crossprod(Xr), crossprod(Xr, Y_raw[[e]][ref, , drop = FALSE]))
    d <- age_design(ages_show) %*% coef - matrix(age_design(age_ref) %*% coef, length(ages_show), n_f, byrow = TRUE)
    data.frame(element = e, age = rep(ages_show, n_f), f = rep(freqs, each = length(ages_show)), effect = as.vector(d))
  }))
  cat(sprintf("Age adjustment (%s): reference %.1f years (%d normal subjects, ages %.0f-%.0f)\n",
              cfg$age_method, age_ref, sum(ref), min(meta$age[ref]), max(meta$age[ref])))
}

# =============================================================================
# 3. Penalized B-spline smoothing (lambda by GCV in the fitting set)
# =============================================================================
basis_bs <- create.bspline.basis(range(freqs), nbasis = cfg$nbasis, norder = 4)
W <- inprod(basis_bs, basis_bs)                               # Gram matrix

smooth_curves <- function(M) {                                # M: subjects x frequencies
  gcv <- sapply(cfg$log_lambdas, function(ll)
    sum(smooth.basis(freqs, t(M[meta$fit, ]), fdPar(basis_bs, 2, 10^ll))$gcv))
  ll <- cfg$log_lambdas[which.min(gcv)]
  sb <- smooth.basis(freqs, t(M), fdPar(basis_bs, 2, 10^ll))
  list(fd = sb$fd, log_lambda = ll, df = sb$df,
       rmse = sqrt(mean((t(eval.fd(freqs, sb$fd)) - M)^2)))
}
smooth <- lapply(Y, smooth_curves)
tab_smooth <- data.frame(element = elements,
                         log10_lambda = sapply(smooth, `[[`, "log_lambda"),
                         effective_df = round(sapply(smooth, `[[`, "df"), 2),
                         rmse = signif(sapply(smooth, `[[`, "rmse"), 3))
print(tab_smooth, row.names = FALSE)

# =============================================================================
# 4. Univariate FPCA (estimated in the fitting set, all subjects projected)
# =============================================================================
fpca_uni <- function(fdobj) {
  coef_fit <- fdobj$coefs[, meta$fit]
  mean_coef <- rowMeans(coef_fit)
  Cc        <- cov(t(coef_fit))
  total_var <- sum(diag(Cc %*% W))
  p <- pca.fd(fd(coef_fit, basis_bs), nharm = cfg$max_pc_uni)
  lam <- apply(t(p$harmonics$coefs) %*% W %*% (coef_fit - mean_coef), 1, var)
  K <- unname(which(cumsum(lam) / total_var >= cfg$pve_uni)[1])
  if (is.na(K)) K <- cfg$max_pc_uni
  H <- p$harmonics$coefs[, seq_len(K), drop = FALSE]
  # Sign: the maximum absolute value of each eigenfunction is positive
  phi <- eval.fd(freqs, fd(H, basis_bs))
  s <- sign(phi[cbind(apply(abs(phi), 2, which.max), seq_len(K))])
  H <- sweep(H, 2, s, `*`)
  scores <- t(fdobj$coefs - mean_coef) %*% W %*% H
  colnames(scores) <- paste0("PC", seq_len(K))
  list(mean = mean_coef, H = H, K = K, scores = scores, total_var = total_var,
       values = apply(scores[meta$fit, , drop = FALSE], 2, var),
       pve = apply(scores[meta$fit, , drop = FALSE], 2, var) / total_var)
}
uni <- lapply(smooth, function(s) fpca_uni(s$fd))
tab_var_uni <- do.call(rbind, lapply(elements, function(e)
  data.frame(element = e, K = uni[[e]]$K,
             PC1 = 100 * uni[[e]]$pve[1], PC2 = 100 * uni[[e]]$pve[2],
             PC3 = 100 * uni[[e]]$pve[3], cumulative_K = 100 * sum(uni[[e]]$pve))))
cat("\nUnivariate FPCA (% of variance):\n")
print(transform(tab_var_uni, PC1 = round(PC1, 1), PC2 = round(PC2, 1),
                PC3 = round(PC3, 1), cumulative_K = round(cumulative_K, 1)), row.names = FALSE)

# =============================================================================
# 5. Multivariate FPCA (Happ and Greven, 2018): eigen(cov(Z)), rho = Z c
# =============================================================================
Z <- do.call(cbind, lapply(uni, `[[`, "scores"))
block <- rep(elements, sapply(uni, `[[`, "K"))
eig <- eigen(cov(Z[meta$fit, ]), symmetric = TRUE)
M <- min(cfg$n_pc_multi, ncol(Z))
Cm <- eig$vectors[, seq_len(M), drop = FALSE]
total_var_multi <- sum(sapply(uni, `[[`, "total_var"))

psi_coef <- lapply(elements, function(e) uni[[e]]$H %*% Cm[block == e, , drop = FALSE])
names(psi_coef) <- elements
# Sign: positive mean loading in the alpha band
band <- freqs >= cfg$sign_band[1] & freqs <= cfg$sign_band[2]
s <- sign(colMeans(do.call(rbind, lapply(psi_coef, function(B)
  eval.fd(freqs, fd(B, basis_bs))[band, , drop = FALSE]))))
s[s == 0] <- 1
Cm <- sweep(Cm, 2, s, `*`)
psi_coef <- lapply(psi_coef, function(B) sweep(B, 2, s, `*`))

rho <- Z %*% Cm
colnames(rho) <- paste0("MPC", seq_len(M))
nu  <- eig$values[seq_len(M)]
pve_multi <- 100 * nu / total_var_multi

# Checks: orthonormal eigenfunctions and var(rho) = nu in the fitting set
G <- Reduce(`+`, lapply(psi_coef, function(B) t(B) %*% W %*% B))
stopifnot(max(abs(G - diag(M))) < 1e-3,   # tolerance of the numerical integration in inprod
          max(abs(apply(rho[meta$fit, , drop = FALSE], 2, var) / nu - 1)) < 1e-6)
cat("\nMFPCA: % of total variability per component:",
    paste(sprintf("%.1f", pve_multi), collapse = ", "),
    sprintf("(cumulative %.1f %%)\n", sum(pve_multi)))

# =============================================================================
# 6. Group comparisons: Kruskal-Wallis (descriptive) and ANCOVA with ns(age, 3)
# =============================================================================
A_age <- ns(meta$age, df = 3)
pair_names <- c(Normal_MCI = "MCI", Normal_Dementia = "Dementia")
compare_groups <- function(S) {
  res <- do.call(rbind, lapply(colnames(S), function(v) {
    x <- S[, v]
    kw <- kruskal.test(x ~ meta$group)
    m0 <- lm(x ~ A_age); m1 <- lm(x ~ A_age + meta$group)
    an <- anova(m0, m1)
    g <- as.character(meta$group)
    med <- sapply(c("Normal", "MCI", "Dementia"), function(k) if (any(g == k)) median(x[g == k]) else NA)
    # Pairwise contrasts (MCI vs Dementia by releveling)
    ct <- summary(m1)$coefficients
    p_c <- function(k) { r <- paste0("meta$group", k); if (r %in% rownames(ct)) ct[r, 4] else NA }
    p_md <- if (all(c("MCI", "Dementia") %in% g)) {
      gg <- relevel(meta$group, "MCI"); ct2 <- summary(lm(x ~ A_age + gg))$coefficients
      ct2["ggDementia", 4] } else NA
    data.frame(component = v,
               median_Normal = med[["Normal"]], median_MCI = med[["MCI"]],
               median_Dementia = med[["Dementia"]],
               KW_H = unname(kw$statistic), KW_p = kw$p.value,
               epsilon2 = unname(kw$statistic) / (length(x) - 1),
               ANCOVA_F = an$F[2], ANCOVA_p = an$`Pr(>F)`[2],
               partial_eta2 = an$`Sum of Sq`[2] / (an$`Sum of Sq`[2] + an$RSS[2]),
               p_Normal_MCI = p_c("MCI"), p_Normal_Dementia = p_c("Dementia"), p_MCI_Dementia = p_md,
               rho_age_normals = cor(x[meta$group == "Normal"],
                                     meta$age[meta$group == "Normal"], method = "spearman"))
  }))
  res$KW_p_BH <- p.adjust(res$KW_p, "BH")
  res$ANCOVA_p_BH <- p.adjust(res$ANCOVA_p, "BH")
  pcols <- c("p_Normal_MCI", "p_Normal_Dementia", "p_MCI_Dementia")
  res[pcols] <- matrix(p.adjust(unlist(res[pcols]), "BH"), ncol = 3)
  res
}
print_comparison <- function(tab, extra = NULL) {
  out <- with(tab, data.frame(component, H = round(KW_H, 1), eps2 = round(epsilon2, 3),
                              F = round(ANCOVA_F, 1), p_ANCOVA = signif(ANCOVA_p_BH, 2),
                              eta2_p = round(partial_eta2, 3), N_MCI = signif(p_Normal_MCI, 2),
                              N_Dem = signif(p_Normal_Dementia, 2), MCI_Dem = signif(p_MCI_Dementia, 2),
                              rho_age = round(rho_age_normals, 2)))
  if (!is.null(extra)) out <- cbind(out[1], extra, out[-1])
  print(out, row.names = FALSE)
}
tab_multi <- compare_groups(rho)
scores_uni <- do.call(cbind, lapply(elements, function(e) {
  S <- uni[[e]]$scores[, seq_len(min(3, uni[[e]]$K)), drop = FALSE]
  colnames(S) <- paste0(e, "_", colnames(S)); S
}))
tab_uni <- cbind(element = sub("_PC.*", "", colnames(scores_uni)), compare_groups(scores_uni))

cat("\nGroup comparison, MFPCA scores (BH-adjusted p-values; ANCOVA with a spline in age):\n")
print_comparison(tab_multi, data.frame(PVE = round(pve_multi, 1)))

# Reference method: relative band log-power, age-adjusted like the curves
band_power <- function(M) {
  P <- 10^M
  trap <- function(sel) { f <- freqs[sel]; Q <- P[, sel, drop = FALSE]
    as.vector((Q[, -1, drop = FALSE] + Q[, -ncol(Q), drop = FALSE]) %*% diff(f) / 2) }
  tot <- trap(rep(TRUE, n_f))
  sapply(cfg$bands, function(b) log10(trap(freqs >= max(b[1], min(freqs)) & freqs <= b[2]) / tot))
}
if (cfg$level == "region") {
  bands_raw <- do.call(cbind, lapply(elements, function(e) {
    X <- band_power(Y_raw[[e]]); colnames(X) <- paste(e, names(cfg$bands), sep = "_"); X }))
  bands_adj <- if (cfg$adjust_age) bands_raw - age_effect(bands_raw) else bands_raw
  tab_bands <- compare_groups(bands_adj)
  cat("\nGroup comparison, relative band log-power (same tests):\n")
  print_comparison(tab_bands)
}

# =============================================================================
# 7. Figures
# =============================================================================
fgrid <- seq(min(freqs), max(freqs), by = 0.1)
eval_coef <- function(B) eval.fd(fgrid, fd(B, basis_bs))
k_plot <- seq_len(min(cfg$n_pc_plot, M))

# Fig. 1: mean log-PSD by group (95 % CI), unadjusted and age-adjusted
group_summary <- function(L, label) do.call(rbind, lapply(plot_elements, function(e)
  do.call(rbind, lapply(levels(meta$group), function(g) {
    m <- L[[e]][meta$group == g, , drop = FALSE]
    data.frame(version = label, element = e, group = g, f = freqs,
               mean = colMeans(m), se = apply(m, 2, sd) / sqrt(nrow(m)))
  }))))
df1 <- group_summary(Y_raw, "Not age-adjusted")
if (cfg$adjust_age) df1 <- rbind(df1, group_summary(Y, "Age-adjusted"))
df1$version <- factor(df1$version, levels = unique(df1$version))
df1$group   <- factor(df1$group, levels = levels(meta$group))
df1$element <- factor(df1$element, levels = plot_elements)
n_group <- table(meta$group)
save_plot(ggplot(df1, aes(f, mean, colour = group, fill = group)) +
            geom_ribbon(aes(ymin = mean - 1.96 * se, ymax = mean + 1.96 * se),
                        alpha = 0.2, colour = NA) +
            geom_line(linewidth = 0.7) +
            facet_grid(version ~ element) +
            scale_colour_manual(values = group_col, name = NULL,
                                labels = sprintf("%s (n = %d)", names(n_group), n_group)) +
            scale_fill_manual(values = group_col, guide = "none") +
            labs(x = "Frequency (Hz)", y = expression(log[10]*" PSD ("*mu*V^2*"/Hz)"),
                 title = "Mean eyes-closed log-PSD by group (95 % CI)") + theme_paper,
          "fig1_logpsd_groups.png", 3.3 * length(plot_elements) + 1, if (cfg$adjust_age) 6.5 else 4)

# Perturbation of the mean: mu(f) +/- 2 sqrt(lambda) phi(f)
perturbation <- function(mean_coef, B, lam, lab) do.call(rbind, lapply(seq_along(lam), function(k) {
  mu <- as.vector(eval_coef(matrix(mean_coef)))
  d  <- 2 * sqrt(lam[k]) * as.vector(eval_coef(B[, k, drop = FALSE]))
  data.frame(pc = lab[k], f = rep(fgrid, 3),
             curve = factor(rep(c("Mean", "+", "-"), each = length(fgrid)),
                            levels = c("Mean", "+", "-")),
             y = c(mu, mu + d, mu - d))
}))
pert_scales <- list(
  scale_colour_manual(values = c(Mean = "grey20", `+` = "#eb6834", `-` = "#2a78d6"),
                      labels = c("Mean", expression("+2"*sqrt(lambda)*phi), expression("-2"*sqrt(lambda)*phi)),
                      name = NULL),
  scale_linetype_manual(values = c(Mean = "solid", `+` = "dashed", `-` = "dotted"),
                        labels = c("Mean", expression("+2"*sqrt(lambda)*phi), expression("-2"*sqrt(lambda)*phi)),
                        name = NULL))

# Fig. 2: univariate FPCA
df2 <- do.call(rbind, lapply(plot_elements, function(e) {
  u <- uni[[e]]; k <- seq_len(min(cfg$n_pc_plot, u$K))
  cbind(element = e, perturbation(u$mean, u$H[, k, drop = FALSE], u$values[k],
                                  sprintf("PC%d (%.1f %%)", k, 100 * u$pve[k])))
}))
df2$pc_n <- sub(" .*", "", df2$pc)
df2$element <- factor(df2$element, levels = plot_elements)
lab2 <- unique(df2[, c("element", "pc_n", "pc")])
save_plot(ggplot(df2, aes(f, y, colour = curve, linetype = curve)) +
            geom_line(linewidth = 0.6) +
            geom_text(data = lab2, aes(x = Inf, y = Inf, label = pc), inherit.aes = FALSE,
                      hjust = 1.05, vjust = 1.5, size = 3, colour = "grey30") +
            facet_grid(element ~ pc_n) + pert_scales +
            labs(x = "Frequency (Hz)", y = expression(log[10]*" PSD"),
                 title = "Univariate FPCA: effect of each component on the mean") + theme_paper,
          "fig2_fpca_univariate.png", 10, 2.4 * length(plot_elements) + 1.2)

# Fig. 3: multivariate FPCA
mpc_lab <- sprintf("MPC%d (%.1f %%)", seq_len(M), pve_multi)
if (cfg$level == "region") {
  df3 <- do.call(rbind, lapply(elements, function(e)
    cbind(element = e, perturbation(uni[[e]]$mean, psi_coef[[e]][, k_plot, drop = FALSE],
                                    nu[k_plot], mpc_lab[k_plot]))))
  df3$element <- factor(df3$element, levels = elements)
  p3 <- ggplot(df3, aes(f, y, colour = curve, linetype = curve)) +
    geom_line(linewidth = 0.6) + facet_grid(pc ~ element) + pert_scales +
    labs(x = "Frequency (Hz)", y = expression(log[10]*" PSD"),
         title = "Multivariate FPCA: joint effect of each component across the three regions") + theme_paper
  save_plot(p3, "fig3_fpca_multivariate.png", 10, 2.4 * length(k_plot) + 1.2)
} else {
  df3 <- do.call(rbind, lapply(elements, function(e) do.call(rbind, lapply(k_plot, function(k)
    data.frame(pc = mpc_lab[k], channel = e, f = fgrid,
               loading = as.vector(eval_coef(psi_coef[[e]][, k, drop = FALSE])))))))
  df3$channel <- factor(df3$channel, levels = rev(channel_order))
  lim <- max(abs(df3$loading))
  save_plot(ggplot(df3, aes(f, channel, fill = loading)) + geom_raster() + facet_wrap(~ pc, nrow = 1) +
              scale_fill_gradient2(low = "#2a78d6", mid = "#e8e8e3", high = "#eb6834",
                                   midpoint = 0, limits = c(-lim, lim), name = "Loading") +
              labs(x = "Frequency (Hz)", y = NULL,
                   title = "Multivariate eigenfunctions: loading by channel and frequency") +
              theme_paper + theme(legend.position = "right", panel.grid = element_blank()),
            "fig3_fpca_multivariate.png", 11, 5)
}

# Fig. 4: MFPCA scores by group
k4 <- seq_len(min(4, M))
df4 <- data.frame(group = rep(meta$group, length(k4)),
                  pc = factor(rep(mpc_lab[k4], each = n), levels = mpc_lab[k4]),
                  score = as.vector(rho[, k4]))
save_plot(ggplot(df4, aes(group, score, fill = group)) +
            geom_boxplot(width = 0.6, outlier.size = 0.5, colour = "grey25", linewidth = 0.3) +
            facet_wrap(~ pc, nrow = 2, scales = "free_y") +
            scale_fill_manual(values = group_col, guide = "none") +
            labs(x = NULL, y = "Score", title = "Multivariate FPCA scores by group") + theme_paper,
          "fig4_mfpca_scores.png", 9, 6)

# Fig. 5: plane of the two most discriminative components (largest Kruskal-Wallis H)
top2 <- order(-tab_multi$KW_H)[1:2]
df5 <- data.frame(meta[, c("group")], rho[, top2])
names(df5) <- c("group", "a", "b")
cen <- aggregate(cbind(a, b) ~ group, df5, mean)
save_plot(ggplot(df5, aes(a, b, colour = group)) +
            geom_point(size = 1, alpha = 0.45) +
            stat_ellipse(level = 0.68, linewidth = 0.8) +
            geom_point(data = cen, aes(fill = group), size = 3.5, shape = 21, colour = "white", stroke = 1) +
            scale_colour_manual(values = group_col, name = NULL) +
            scale_fill_manual(values = group_col, guide = "none") +
            labs(x = mpc_lab[top2[1]], y = mpc_lab[top2[2]],
                 title = "Subjects in the plane of the two most discriminative components",
                 subtitle = "Ellipses: 68 % of each group; circles: centroids") + theme_paper,
          "fig5_mfpca_plane.png", 7, 6)

# Fig. 6: variance explained by the MFPCA
df6 <- data.frame(pc = factor(colnames(rho), levels = colnames(rho)), pve = pve_multi)
save_plot(ggplot(df6, aes(pc, pve)) +
            geom_col(width = 0.6, fill = "#2a78d6") +
            geom_text(aes(label = sprintf("%.1f", pve)), vjust = -0.4, size = 3.2) +
            labs(x = NULL, y = "% of total variability",
                 title = "Variance explained by the multivariate FPCA") + theme_paper,
          "fig6_mfpca_variance.png", 6.5, 4)

# Fig. 7: effect sizes (partial eta^2, ANCOVA with age) of the MFPCA scores and band power
if (cfg$level == "region") {
  df7 <- rbind(data.frame(method = "MFPCA scores", feature = tab_multi$component, eta2 = tab_multi$partial_eta2),
               data.frame(method = "Univariate FPCA scores", feature = tab_uni$component, eta2 = tab_uni$partial_eta2),
               data.frame(method = "Relative band power", feature = tab_bands$component, eta2 = tab_bands$partial_eta2))
  df7$method <- factor(df7$method, levels = c("MFPCA scores", "Univariate FPCA scores", "Relative band power"))
  df7 <- df7[order(df7$method, -df7$eta2), ]
  df7$feature <- factor(paste(df7$method, df7$feature), levels = rev(paste(df7$method, df7$feature)))
  save_plot(ggplot(df7, aes(eta2, feature, fill = method)) + geom_col(width = 0.7) +
              facet_grid(method ~ ., scales = "free_y", space = "free_y") +
              scale_y_discrete(labels = function(x) sub("^(MFPCA scores|Univariate FPCA scores|Relative band power) ", "", x)) +
              scale_fill_manual(values = c("#2a78d6", "#8fb8ea", "#eb6834"), guide = "none") +
              labs(x = expression("Partial "*eta^2*" of group (ANCOVA with a spline in age)"), y = NULL,
                   title = "Group separation by feature") + theme_paper +
              theme(strip.text.y = element_text(angle = 0, hjust = 0)),
            "fig7_effect_sizes.png", 9, 8)
}

# Fig. 8: normative age effect estimated in the normal subjects
if (!is.null(age_curve)) {
  df8 <- subset(age_curve, element %in% plot_elements)
  df8$element <- factor(df8$element, levels = plot_elements)
  save_plot(ggplot(df8, aes(f, effect, colour = factor(age))) +
              geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) + geom_line(linewidth = 0.7) +
              facet_wrap(~ element, nrow = 1) +
              scale_colour_manual(values = c("#9ec5f0", "#5b9be0", "#2a63b0", "#163a6b"), name = "Age (years)") +
              labs(x = "Frequency (Hz)", y = expression(m(age*","*f) - m(age[ref]*","*f)),
                   title = sprintf("Normative age effect on the log-PSD (normal subjects, %s fit, reference %.1f years)",
                                   cfg$age_method, age_ref)) + theme_paper,
            "fig8_age_effect.png", 3.3 * length(plot_elements) + 1, 4)
}

# =============================================================================
# 8. Tables and objects
# =============================================================================
meta_cols <- intersect(c("serial", "class_name", "group", "age", "split", "fit"), names(meta))
write_table <- function(x, name) write.csv(x, file.path(cfg$output_dir, name), row.names = FALSE)
write_table(tab_smooth, "smoothing_gcv.csv")
write_table(tab_var_uni, "variance_fpca_univariate.csv")
write_table(data.frame(component = colnames(rho), eigenvalue = nu, pve = pve_multi,
                       pve_cumulative = cumsum(pve_multi)), "variance_mfpca.csv")
write_table(cbind(meta[meta_cols], rho), "scores_mfpca.csv")
write_table(cbind(meta[meta_cols], scores_uni), "scores_fpca_univariate.csv")
write_table(tab_multi, "group_comparison_mfpca.csv")
write_table(tab_uni, "group_comparison_univariate.csv")
write_table(do.call(rbind, lapply(elements, function(e)
  data.frame(element = e, f = fgrid, eval_coef(psi_coef[[e]]),
             check.names = FALSE) |> setNames(c("element", "freq_hz", colnames(rho))))),
  "eigenfunctions_mfpca.csv")
if (cfg$level == "region") {
  write_table(tab_bands, "group_comparison_bands.csv")
  write_table(cbind(meta[meta_cols], bands_adj), "band_power_adjusted.csv")
}
if (!is.null(age_curve)) write_table(age_curve, "age_effect_normative.csv")

saveRDS(list(cfg = cfg, meta = meta, freqs = freqs, basis = basis_bs, age_ref = age_ref,
             age_curve = age_curve, smoothing = smooth, fpca_uni = uni,
             curves = list(raw = Y_raw, analysis = Y),
             mfpca = list(C = Cm, eigenvalues = nu, pve = pve_multi, psi_coef = psi_coef,
                          scores = rho, Z = Z, block = block, eigen = eig,
                          total_var = total_var_multi)),
        file.path(cfg$output_dir, "fpca_objects.rds"))
cat("\nOutputs in:", normalizePath(cfg$output_dir), "\n")
