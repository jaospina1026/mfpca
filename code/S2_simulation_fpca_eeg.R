# Supplementary Code S2. Simulation study (Section 3).
# Age-adjusted MFPCA of EEG log-spectra: type I error (Q1), eigenfunction
# recovery (Q2), power vs. band power (Q3-Q4) and filter edge (Q5).
# Packages: fda, ggplot2, splines. Outputs: outputs_simulation/.

suppressPackageStartupMessages({
  library(fda)
  library(ggplot2)
  library(splines)
})

# =============================================================================
# 0. Configuration
# =============================================================================
sim_cfg <- list(
  seed        = 2026,
  n_rep       = 200,                        # replicates per scenario and sample size
  n_full      = c(Normal = 392, MCI = 315, Dementia = 247),   # included CAUEEG subjects
  age_mean    = c(Normal = 65.3, MCI = 73.8, Dementia = 76.8),
  age_sd      = c(Normal = 9.4,  MCI = 7.9,  Dementia = 8.1),
  n_scale     = c(0.25, 0.5, 1),            # fractions of the CAUEEG sample size
  freqs       = seq(1, 30, by = 0.5),       # Welch grid of the real data (59 frequencies)
  range_main  = c(2, 30),
  epochs      = c(15, 120),                 # range of clean 4-s epochs per subject
  nbasis      = 30,
  log_lambdas = seq(-6, 2, by = 0.5),
  pve_uni     = 0.99,
  max_pc_uni  = 10,
  K_test      = 6,                          # MFPCA components tested (as in the application)
  K_test_uni  = 3,                          # components tested per region in the univariate FPCA
  age_adjust  = "spline",                   # normative curve: "linear" or "spline" (natural cubic spline, 3 df)
  strategy    = "spline_ancova",            # inferential strategy for Q3-Q5 (see `strategies`)
  strategy_compare = "none_ancova",         # also analysed in Q3: ANCOVA without normative adjustment
  n_oracle    = 20000,                      # sample size of the noise-free reference
  bands       = list(delta = c(1, 4), theta = c(4, 8), alpha = c(8, 13), beta = c(13, 30)),
  mci_fraction = 0.4,                       # MCI effect as a fraction of the dementia effect
  # Between-subject SDs (calibrated to the CAUEEG variance profile, ~52/20/8 %)
  sd = list(a0 = 0.165, chi = 0.35, paf = 1.0, alpha = 0.30, theta = 0.15, beta = 0.08, region = 0.10),
  output_dir  = "outputs_simulation",
  show_plots  = TRUE,
  n_cores     = parallel::detectCores()     # replicates run in parallel (forked processes; 1 = sequential)
)
if (exists("sim_cfg_user", envir = globalenv())) {
  sim_cfg <- modifyList(sim_cfg, get("sim_cfg_user", envir = globalenv()))
  rm("sim_cfg_user", envir = globalenv())
}
dir.create(sim_cfg$output_dir, showWarnings = FALSE)
options(width = 160)
RNGkind("L'Ecuyer-CMRG")                  # reproducible parallel random streams
set.seed(sim_cfg$seed)

# Monte Carlo replicates (socket workers; forking is unsafe under rpy2)
run_reps <- function(R, f) {
  if (sim_cfg$n_cores <= 1) return(lapply(seq_len(R), function(i) f()))
  cl <- parallel::makePSOCKcluster(sim_cfg$n_cores)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, ls(globalenv()), envir = globalenv())
  parallel::clusterEvalQ(cl, suppressPackageStartupMessages({ library(fda); library(splines) }))
  parallel::clusterSetRNGStream(cl, sample.int(.Machine$integer.max, 1))
  parallel::parLapply(cl, seq_len(R), function(i, rep_fun) rep_fun(), rep_fun = f)
}

regions <- c("anterior", "central", "posterior")
w_alpha <- c(anterior = 0.45, central = 0.65, posterior = 1.00)
w_theta <- c(anterior = 1.00, central = 0.85, posterior = 0.65)
group_col <- c(Normal = "#2a78d6", MCI = "#eb6834", Dementia = "#1baf7a")
method_col <- c("MFPCA" = "#e34948", "Univariate FPCA" = "#008300", "Bands" = "#4a3aa7")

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
        strip.text = element_text(face = "bold"), legend.position = "top")
save_plot <- function(p, name, w = 9, h = 5) {
  if (isTRUE(sim_cfg$show_plots)) print(p)
  save_fig(file.path(sim_cfg$output_dir, name), p, w, h)
}
write_table <- function(x, name) write.csv(x, file.path(sim_cfg$output_dir, name), row.names = FALSE)

# =============================================================================
# 1. Data-generating model
# =============================================================================
# Scenarios: dementia effects (MCI = mci_fraction x dementia)
scenarios <- list(
  "Null (age only)"       = list(),
  "Theta increase"        = list(theta = 0.07),
  "Alpha-peak slowing"    = list(paf = 0.55),
  "Aperiodic slope"       = list(chi = 0.09),
  "Posterior alpha loss"  = list(alpha = 0.16, alpha_regions = c(0, 0, 1)),
  "Combined (CAUEEG-like)" = list(theta = 0.035, paf = 0.3, alpha = 0.07, beta = 0.015)
)

# Zero-phase 4th-order Butterworth high-pass at 1 Hz: PSD x |H(f)|^4
filter_log10_gain <- function(f) 2 * log10(1 / (1 + (1 / f)^8))

simulate_curves <- function(n_group, effect = list(), freqs = sim_cfg$freqs, noise = TRUE,
                            filter = TRUE, epochs = sim_cfg$epochs) {
  grp <- factor(rep(names(n_group), n_group), levels = names(sim_cfg$n_full))
  n <- length(grp)
  age <- rnorm(n, sim_cfg$age_mean[as.character(grp)], sim_cfg$age_sd[as.character(grp)])
  age <- pmin(pmax(age, 45), 95)
  sev <- c(Normal = 0, MCI = sim_cfg$mci_fraction, Dementia = 1)[as.character(grp)]
  eff <- function(k) if (is.null(effect[[k]])) 0 else effect[[k]]
  de <- age - 70
  sdp <- sim_cfg$sd
  a0    <- rnorm(n, 0.1, sdp$a0)                  # log-power at 10 Hz (pivot of the 1/f slope)
  chi   <- rnorm(n, 1.5 + 0.004 * de + sev * eff("chi"), sdp$chi)
  paf   <- rnorm(n, 10.2 - 0.04 * de - sev * eff("paf"), sdp$paf)
  h_alp <- rnorm(n, 0.85 - 0.004 * de, sdp$alpha)
  h_the <- rnorm(n, 0.20 + 0.002 * de + sev * eff("theta"), sdp$theta)
  h_bet <- rnorm(n, 0.15 - sev * eff("beta"), sdp$beta)
  a_reg <- if (is.null(effect$alpha_regions)) c(1, 1, 1) else effect$alpha_regions
  lf <- log10(freqs / 10)
  g_alpha <- function(p) exp(-outer(p, freqs, "-")^2 / (2 * 1.1^2))
  G_alpha <- g_alpha(paf)
  g_theta <- exp(-(freqs - 6)^2 / (2 * 1.5^2)); g_beta <- exp(-(freqs - 20)^2 / (2 * 4^2))
  n_ep <- round(runif(n, epochs[1], epochs[2]))
  Y <- lapply(seq_along(regions), function(r) {
    h_a <- h_alp - sev * eff("alpha") * a_reg[r]
    M <- (a0 + rnorm(n, 0, sdp$region)) - outer(chi, lf) +
      (h_a * w_alpha[r]) * G_alpha + outer(h_the * w_theta[r], g_theta) + outer(h_bet, g_beta)
    if (filter) M <- sweep(M, 2, filter_log10_gain(freqs), `+`)
    if (noise) {                     # Welch: mean of 3 x n_epochs periodograms (chi-square on 2 x 3 x n_ep df)
      dfree <- 2 * 3 * n_ep
      M <- M + log10(matrix(rchisq(n * length(freqs), rep(dfree, length(freqs))), n) / dfree)
    }
    M
  })
  names(Y) <- regions
  list(Y = Y, group = grp, age = age, freqs = freqs)
}

# =============================================================================
# 2. Estimation pipeline (matrix form of fpca_caueeg_3groups.R)
# =============================================================================
make_basis <- function(freqs) {
  b <- create.bspline.basis(range(freqs), nbasis = sim_cfg$nbasis, norder = 4)
  Phi <- eval.basis(freqs, b); P <- bsplinepen(b, 2); W <- inprod(b, b)
  e <- eigen(W, symmetric = TRUE)
  list(basis = b, Phi = Phi, P = P, W = W,
       W_half = e$vectors %*% diag(sqrt(e$values)) %*% t(e$vectors),
       W_ihalf = e$vectors %*% diag(1 / sqrt(e$values)) %*% t(e$vectors),
       smoothers = lapply(sim_cfg$log_lambdas, function(ll) {
         A <- solve(crossprod(Phi) + 10^ll * P, t(Phi))           # nbasis x n_f
         S <- Phi %*% A                                            # hat matrix (n_f x n_f)
         list(A = A, S = S, df = sum(diag(S)))
       }))
}

smooth_gcv <- function(M, B, fixed_log_lambda = NULL) {          # M: subjects x frequencies
  nf <- ncol(M)
  idx <- if (is.null(fixed_log_lambda)) seq_along(B$smoothers) else
    which.min(abs(sim_cfg$log_lambdas - fixed_log_lambda))
  gcv <- sapply(idx, function(i) {
    s <- B$smoothers[[i]]; R <- M - M %*% t(s$S)
    sum(rowSums(R^2) / nf / ((nf - s$df) / nf)^2)
  })
  i <- idx[which.min(gcv)]
  structure(B$smoothers[[i]]$A %*% t(M),                            # nbasis x subjects
            log_lambda = sim_cfg$log_lambdas[i], df = B$smoothers[[i]]$df)
}

fpca_uni <- function(Cf, B) {
  mu <- rowMeans(Cf); Cc <- cov(t(Cf))
  e <- eigen(B$W_half %*% Cc %*% B$W_half, symmetric = TRUE)
  lam <- pmax(e$values, 0); total <- sum(lam)
  K <- min(which(cumsum(lam) / total >= sim_cfg$pve_uni)[1], sim_cfg$max_pc_uni, na.rm = TRUE)
  H <- B$W_ihalf %*% e$vectors[, seq_len(K), drop = FALSE]        # orthonormal in L2
  phi <- B$Phi %*% H
  s <- sign(phi[cbind(apply(abs(phi), 2, which.max), seq_len(K))])
  H <- sweep(H, 2, s, `*`)
  list(mu = mu, H = H, K = K, total = total, scores = t(Cf - mu) %*% B$W %*% H)
}

mfpca <- function(uni, B, freqs) {
  Z <- do.call(cbind, lapply(uni, `[[`, "scores"))
  block <- rep(seq_along(uni), sapply(uni, `[[`, "K"))
  e <- eigen(cov(Z), symmetric = TRUE)
  M <- min(sim_cfg$max_pc_uni, ncol(Z))
  C <- e$vectors[, seq_len(M), drop = FALSE]
  psi <- lapply(seq_along(uni), function(j) uni[[j]]$H %*% C[block == j, , drop = FALSE])
  band <- freqs >= 8 & freqs <= 13
  s <- sign(colMeans(do.call(rbind, lapply(psi, function(Hj) (B$Phi %*% Hj)[band, , drop = FALSE]))))
  s[s == 0] <- 1
  C <- sweep(C, 2, s, `*`); psi <- lapply(psi, function(Hj) sweep(Hj, 2, s, `*`))
  list(scores = Z %*% C, psi = psi, values = e$values[seq_len(M)],
       pve = e$values[seq_len(M)] / sum(sapply(uni, `[[`, "total")))
}

# Normative age adjustment fitted in normals (linear or ns(age, 3))
age_adjust <- function(M, age, ref, method = sim_cfg$age_adjust) {
  a0 <- mean(age[ref])
  if (method == "linear") {
    X <- cbind(1, age[ref] - a0)
    b <- solve(crossprod(X), crossprod(X, M[ref, , drop = FALSE]))[2, ]
    return(M - outer(age - a0, b))
  }
  basis <- ns(age[ref], df = 3)
  X <- cbind(1, basis)
  coef <- solve(crossprod(X), crossprod(X, M[ref, , drop = FALSE]))
  pred <- function(a) cbind(1, predict(basis, pmin(pmax(a, min(age[ref])), max(age[ref])))) %*% coef
  M - (pred(age) - matrix(pred(a0), length(age), ncol(M), byrow = TRUE))
}

band_features <- function(Y, freqs) {
  trap <- function(P, sel) { f <- freqs[sel]; P <- P[, sel, drop = FALSE]
    as.vector((P[, -1, drop = FALSE] + P[, -ncol(P), drop = FALSE]) %*% diff(f) / 2) }
  do.call(cbind, lapply(names(Y), function(r) {
    P <- 10^Y[[r]]; tot <- trap(P, rep(TRUE, length(freqs)))
    X <- sapply(sim_cfg$bands, function(b) log10(trap(P, freqs >= b[1] & freqs <= b[2]) / tot))
    colnames(X) <- paste(r, names(sim_cfg$bands), sep = "_"); X
  }))
}

# Group test per column ("kw" or "ancova" with ns(age, 3)); BH; reject if any p < 0.05
group_test <- function(S, grp, age = NULL, test = "kw") {
  if (test == "kw") {
    st <- apply(S, 2, function(x) { k <- kruskal.test(x, grp); c(k$p.value, k$statistic / (nrow(S) - 1)) })
  } else {
    A <- ns(age, df = 3)
    st <- apply(S, 2, function(x) {
      a <- anova(lm(x ~ A), lm(x ~ A + grp))
      c(a$`Pr(>F)`[2], a$`Sum of Sq`[2] / (a$`Sum of Sq`[2] + a$RSS[2]))
    })
  }
  c(reject = any(p.adjust(st[1, ], "BH") < 0.05), min_p = min(st[1, ]), max_eff = max(st[2, ]))
}

# Inferential strategies compared in Q1. The default for Q3-Q5 is "spline_ancova".
strategies <- list(
  none          = list(adjust = "none",   test = "kw"),
  none_ancova   = list(adjust = "none",   test = "ancova"),
  linear        = list(adjust = "linear", test = "kw"),
  spline        = list(adjust = "spline", test = "kw"),
  spline_ancova = list(adjust = "spline", test = "ancova")
)
strategy_labels <- c(none = "No adjustment + KW", none_ancova = "No adjustment + ANCOVA",
                     linear = "Linear normative + KW", spline = "Spline normative + KW",
                     spline_ancova = "Spline normative + ANCOVA")

analyse <- function(sim, range = sim_cfg$range_main, strategy = "spline_ancova", B = NULL,
                    fixed_log_lambda = NULL, keep = FALSE) {
  st <- strategies[[strategy]]; adjust_age <- st$adjust != "none"; adjust_method <- st$adjust
  sel <- sim$freqs >= range[1] - 1e-9 & sim$freqs <= range[2] + 1e-9
  f <- sim$freqs[sel]
  if (is.null(B)) B <- make_basis(f)
  Y <- lapply(sim$Y, function(M) M[, sel, drop = FALSE])
  ref <- sim$group == "Normal"
  if (adjust_age) Y <- lapply(Y, age_adjust, age = sim$age, ref = ref, method = adjust_method)
  uni <- lapply(Y, function(M) fpca_uni(smooth_gcv(M, B, fixed_log_lambda), B))
  mf <- mfpca(uni, B, f)
  K <- min(sim_cfg$K_test, ncol(mf$scores)); Ku <- sim_cfg$K_test_uni
  Xb <- band_features(lapply(sim$Y, function(M) M[, sel, drop = FALSE]), f)
  if (adjust_age) Xb <- age_adjust(Xb, sim$age, ref, method = adjust_method)
  S_uni <- do.call(cbind, lapply(uni, function(u) u$scores[, seq_len(min(Ku, u$K)), drop = FALSE]))
  tst <- function(S) group_test(S, sim$group, sim$age, st$test)
  out <- rbind(MFPCA = tst(mf$scores[, seq_len(K), drop = FALSE]),
               "Univariate FPCA" = tst(S_uni),
               Bands = tst(Xb))
  if (keep) attr(out, "fit") <- list(mf = mf, uni = uni, B = B, freqs = f)
  out
}

# Inner product of multivariate eigenfunctions: sum over regions of int psi_a psi_b
mf_inner <- function(psi_a, psi_b, B) Reduce(`+`, lapply(seq_along(psi_a), function(j)
  t(psi_a[[j]]) %*% B$W %*% psi_b[[j]]))

# Check: the matrix pipeline is reproducible and its eigenfunctions are orthonormal
chk <- simulate_curves(round(sim_cfg$n_full * 0.25), scenarios[["Combined (CAUEEG-like)"]])
fit_chk <- attr(analyse(chk, keep = TRUE), "fit")
G <- mf_inner(fit_chk$mf$psi, fit_chk$mf$psi, fit_chk$B)
stopifnot(max(abs(G - diag(ncol(G)))) < 1e-6)
cat("Pipeline check: multivariate eigenfunctions orthonormal (max deviation",
    signif(max(abs(G - diag(ncol(G)))), 2), ")\n")

# =============================================================================
# 3. Illustration of the data-generating model and of the filter edge (Q5)
# =============================================================================
ill <- simulate_curves(sim_cfg$n_full, scenarios[["Combined (CAUEEG-like)"]])
ill_nf <- simulate_curves(sim_cfg$n_full, scenarios[["Combined (CAUEEG-like)"]], filter = FALSE)
df_ill <- do.call(rbind, lapply(list(list(ill, "With 1 Hz high-pass filter"),
                                     list(ill_nf, "Without filter")), function(z)
  do.call(rbind, lapply(regions, function(r) do.call(rbind, lapply(levels(z[[1]]$group), function(g) {
    m <- z[[1]]$Y[[r]][z[[1]]$group == g, ]
    data.frame(version = z[[2]], region = r, group = g, f = z[[1]]$freqs,
               mean = colMeans(m), se = apply(m, 2, sd) / sqrt(nrow(m)))
  }))))))
df_ill$group <- factor(df_ill$group, levels = names(group_col))
df_ill$region <- factor(df_ill$region, levels = regions)
df_ill$version <- factor(df_ill$version, levels = c("Without filter", "With 1 Hz high-pass filter"))
save_plot(ggplot(df_ill, aes(f, mean, colour = group, fill = group)) +
            annotate("rect", xmin = 1, xmax = 2, ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.5) +
            geom_ribbon(aes(ymin = mean - 1.96 * se, ymax = mean + 1.96 * se), alpha = 0.2, colour = NA) +
            geom_line(linewidth = 0.7) + facet_grid(version ~ region) +
            scale_colour_manual(values = group_col, name = NULL) + scale_fill_manual(values = group_col, guide = "none") +
            labs(x = "Frequency (Hz)", y = expression(log[10]*" PSD"),
                 title = "Simulated mean log-PSD by group (combined CAUEEG-like scenario, full sample size)",
                 subtitle = "Shaded band: 1-2 Hz, where the 1 Hz high-pass filter attenuates the spectrum") + theme_paper,
          "simfig1_model.png", 11, 6.5)

# =============================================================================
# 4. Q1 and Q3: type I error and power (MFPCA, univariate FPCA, bands)
# =============================================================================
t0 <- Sys.time()
grid <- expand.grid(scenario = names(scenarios), n_scale = sim_cfg$n_scale, stringsAsFactors = FALSE)
B_main <- make_basis(sim_cfg$freqs[sim_cfg$freqs >= sim_cfg$range_main[1]])
power_rows <- list()
for (g in seq_len(nrow(grid))) {
  sc <- grid$scenario[g]; ns <- grid$n_scale[g]
  n_group <- round(sim_cfg$n_full * ns)
  adj_levels <- if (sc == "Null (age only)") names(strategies) else unique(c(sim_cfg$strategy, sim_cfg$strategy_compare))
  res <- run_reps(sim_cfg$n_rep, function() {
    sim <- simulate_curves(n_group, scenarios[[sc]])
    do.call(rbind, lapply(adj_levels, function(a) {
      r <- analyse(sim, strategy = a, B = B_main)
      data.frame(method = rownames(r), strategy = a, reject = r[, "reject"], max_eff = r[, "max_eff"])
    }))
  })
  res <- do.call(rbind, res)
  agg <- aggregate(cbind(reject, max_eff) ~ method + strategy, res, mean)
  power_rows[[g]] <- cbind(scenario = sc, n_scale = ns, n_total = sum(n_group), agg)
  cat(sprintf("%-24s n = %4d | %s\n", sc, sum(n_group),
              paste(sprintf("%s [%s] %.3f", agg$method, agg$strategy, agg$reject), collapse = " | ")))
}
tab_power <- do.call(rbind, power_rows)
tab_power$mc_se <- sqrt(tab_power$reject * (1 - tab_power$reject) / sim_cfg$n_rep)   # Monte Carlo SE
cat(sprintf("\nQ1/Q3 time: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

tab_type1 <- subset(tab_power, scenario == "Null (age only)")
cat("\nQ1. Type I error (nominal 0.05), groups differing only in age:\n")
print(transform(tab_type1[, c("n_total", "strategy", "method", "reject", "mc_se")],
                reject = round(reject, 3), mc_se = round(mc_se, 3)), row.names = FALSE)

tab_pow_all <- subset(tab_power, scenario != "Null (age only)")
tab_pow <- subset(tab_pow_all, strategy == sim_cfg$strategy)
cat("\nQ3/Q4. Power (age-adjusted analyses):\n")
wide_pow <- reshape(tab_pow[, c("scenario", "n_total", "method", "reject")], idvar = c("scenario", "n_total"),
                    timevar = "method", direction = "wide")
names(wide_pow) <- sub("^reject\\.", "", names(wide_pow))
print(format(wide_pow[order(match(wide_pow$scenario, names(scenarios)), wide_pow$n_total), ], digits = 3),
      row.names = FALSE)

d_t1 <- transform(tab_type1, adjustment = factor(strategy_labels[strategy], levels = strategy_labels))
save_plot(ggplot(d_t1, aes(factor(n_total), reject, fill = method)) +
            geom_col(position = position_dodge(width = 0.8), width = 0.7) +
            geom_errorbar(aes(ymin = pmax(reject - 1.96 * mc_se, 0), ymax = reject + 1.96 * mc_se),
                          position = position_dodge(width = 0.8), width = 0.2, linewidth = 0.3) +
            geom_hline(yintercept = 0.05, linetype = "dashed", colour = "grey30") +
            facet_wrap(~ adjustment, ncol = 3) + scale_fill_manual(values = method_col, name = NULL) +
            scale_y_continuous(limits = c(0, 1)) +
            labs(x = "Total sample size", y = "Rejection rate",
                 title = "Q1. Type I error when the groups differ only in age",
                 subtitle = "Dashed line: nominal level 0.05; bars: 95 % Monte Carlo interval") + theme_paper,
          "simfig2_type1_error.png", 9, 6.2)

d_pw <- tab_pow; d_pw$scenario <- factor(d_pw$scenario, levels = names(scenarios)[-1])
save_plot(ggplot(d_pw, aes(n_total, reject, colour = method, shape = method)) +
            geom_line(linewidth = 0.7) + geom_point(size = 2.2) +
            geom_linerange(aes(ymin = pmax(reject - 1.96 * mc_se, 0), ymax = pmin(reject + 1.96 * mc_se, 1)),
                           linewidth = 0.4) +
            facet_wrap(~ scenario, ncol = 3) + scale_colour_manual(values = method_col, name = NULL) +
            scale_shape_manual(values = c(16, 17, 15), name = NULL) + ylim(0, 1) +
            labs(x = "Total sample size", y = "Power",
                 title = "Q3/Q4. Power to detect group differences by type of spectral change") + theme_paper,
          "simfig3_power.png", 9, 6.2)

# Q3b. Is the normative adjustment needed when age is in the ANCOVA?
d_cmp <- subset(tab_pow_all, strategy %in% c(sim_cfg$strategy, sim_cfg$strategy_compare))
d_cmp$strategy <- factor(strategy_labels[d_cmp$strategy], levels = strategy_labels[c(sim_cfg$strategy, sim_cfg$strategy_compare)])
d_cmp$scenario <- factor(d_cmp$scenario, levels = names(scenarios)[-1])
cat("\nQ3b. Power with and without normative adjustment (both ANCOVA with ns(age, 3)):\n")
w_cmp <- reshape(d_cmp[, c("scenario", "n_total", "method", "strategy", "reject")],
                 idvar = c("scenario", "n_total", "method"), timevar = "strategy", direction = "wide")
names(w_cmp) <- sub("^reject\\.", "", names(w_cmp))
print(format(w_cmp[order(w_cmp$scenario, w_cmp$method, w_cmp$n_total), ], digits = 3), row.names = FALSE)
save_plot(ggplot(d_cmp, aes(n_total, reject, colour = method, linetype = strategy)) +
            geom_line(linewidth = 0.7) + geom_point(size = 1.8) +
            facet_wrap(~ scenario, ncol = 3) + scale_colour_manual(values = method_col, name = NULL) +
            scale_linetype_manual(values = c("solid", "dashed"), name = NULL) + ylim(0, 1) +
            labs(x = "Total sample size", y = "Power",
                 title = "Q3b. Power with (solid) and without (dashed) normative age adjustment") + theme_paper,
          "simfig6_normative_vs_ancova.png", 9, 6.2)

# =============================================================================
# 5. Q2: recovery of the multivariate eigenfunctions
# =============================================================================
t0 <- Sys.time()
oracle_sim <- simulate_curves(round(sim_cfg$n_full / sum(sim_cfg$n_full) * sim_cfg$n_oracle),
                              scenarios[["Combined (CAUEEG-like)"]], noise = FALSE)
oracle <- attr(analyse(oracle_sim, B = B_main, keep = TRUE), "fit")
K <- 3                                   # components whose recovery is evaluated
cat("\nOracle MFPCA (noise-free, n =", length(oracle_sim$group), "): PVE of MPC1-3 =",
    paste(sprintf("%.1f %%", 100 * oracle$mf$pve[1:K]), collapse = ", "), "\n")
rm(oracle_sim)                                # large object: not sent to the parallel workers

# Recovery: 1 - |cos| per component and subspace error 1 - ||G||_F^2 / K
recovery_error <- function(fit) {
  G <- mf_inner(fit$mf$psi, oracle$mf$psi, B_main)[seq_len(K), seq_len(K)]
  c(1 - abs(diag(G)), 1 - sum(G^2) / K)
}
rec_grid <- rbind(
  expand.grid(n_scale = sim_cfg$n_scale, epochs = "15-120 (CAUEEG-like)", smoothing = "GCV", stringsAsFactors = FALSE),
  expand.grid(n_scale = 1, epochs = c("15-30 (short recordings)", "100-120 (long recordings)"),
              smoothing = "GCV", stringsAsFactors = FALSE),
  expand.grid(n_scale = 1, epochs = "15-120 (CAUEEG-like)",
              smoothing = c("Under-smoothed (lambda = 1e-6)", "Over-smoothed (lambda = 1e2)"), stringsAsFactors = FALSE))
ep_map <- list("15-120 (CAUEEG-like)" = c(15, 120), "15-30 (short recordings)" = c(15, 30),
               "100-120 (long recordings)" = c(100, 120))
ll_map <- c("GCV" = NA, "Under-smoothed (lambda = 1e-6)" = -6, "Over-smoothed (lambda = 1e2)" = 2)
rec_rows <- list()
for (g in seq_len(nrow(rec_grid))) {
  rg <- rec_grid[g, ]
  n_group <- round(sim_cfg$n_full * rg$n_scale)
  fll <- if (is.na(ll_map[[rg$smoothing]])) NULL else ll_map[[rg$smoothing]]
  err <- simplify2array(run_reps(sim_cfg$n_rep, function() {
    sim <- simulate_curves(n_group, scenarios[["Combined (CAUEEG-like)"]], epochs = ep_map[[rg$epochs]])
    recovery_error(attr(analyse(sim, B = B_main, keep = TRUE, fixed_log_lambda = fll), "fit"))
  }))
  rec_rows[[g]] <- data.frame(n_total = sum(n_group), epochs = rg$epochs, smoothing = rg$smoothing,
                              component = c(paste0("MPC", seq_len(K)), sprintf("Span(MPC1-%d)", K)),
                              median_error = apply(err, 1, median),
                              q90_error = apply(err, 1, quantile, 0.9))
}
tab_recovery <- do.call(rbind, rec_rows)
cat("\nQ2. Recovery error 1 - |cos(psi_hat, psi)| (median over replicates):\n")
rw <- reshape(tab_recovery[, c("n_total", "epochs", "smoothing", "component", "median_error")],
              idvar = c("n_total", "epochs", "smoothing"), timevar = "component", direction = "wide")
names(rw) <- sub("^median_error\\.", "", names(rw))
print(format(rw, digits = 3), row.names = FALSE)
cat(sprintf("Q2 time: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

d_rec <- subset(tab_recovery, epochs == "15-120 (CAUEEG-like)" & smoothing == "GCV")
save_plot(ggplot(d_rec, aes(n_total, median_error, colour = component)) +
            geom_line(linewidth = 0.7) + geom_point(size = 2) +
            geom_linerange(aes(ymin = 0, ymax = q90_error), linewidth = 0.3, alpha = 0.6) +
            scale_colour_manual(values = c(MPC1 = "#2a78d6", MPC2 = "#eb6834", MPC3 = "#1baf7a",
                                           "Span(MPC1-3)" = "grey25"), name = NULL) +
            labs(x = "Total sample size", y = expression(1 - "|cos("*hat(psi)*", "*psi*")|"),
                 title = "Q2. Recovery of the multivariate eigenfunctions",
                 subtitle = "Points: median over replicates; vertical lines: up to the 90th percentile") + theme_paper,
          "simfig4_recovery.png", 7.5, 4.8)

# Oracle eigenfunctions (reference for the interpretation of the components)
df_or <- do.call(rbind, lapply(seq_along(regions), function(j) do.call(rbind, lapply(seq_len(K), function(k)
  data.frame(region = regions[j], component = sprintf("MPC%d (%.1f %%)", k, 100 * oracle$mf$pve[k]),
             f = oracle$freqs, psi = as.vector(B_main$Phi %*% oracle$mf$psi[[j]][, k]))))))
df_or$region <- factor(df_or$region, levels = regions)
save_plot(ggplot(df_or, aes(f, psi, colour = region)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
            geom_line(linewidth = 0.8) + facet_wrap(~ component, nrow = 1) +
            scale_colour_manual(values = c(anterior = "#4a3aa7", central = "#eda100", posterior = "#e34948"), name = NULL) +
            labs(x = "Frequency (Hz)", y = expression(psi(f)),
                 title = "Population (oracle) multivariate eigenfunctions of the simulation model") + theme_paper,
          "simfig5_oracle_eigenfunctions.png", 11, 4.2)

# =============================================================================
# 6. Q5: frequency range near the filter edge (1-30 vs 2-30 Hz)
# =============================================================================
B_full <- make_basis(sim_cfg$freqs)
edge <- simplify2array(run_reps(min(sim_cfg$n_rep, 100), function() {
  sim <- simulate_curves(round(sim_cfg$n_full * 0.5), scenarios[["Combined (CAUEEG-like)"]])
  sapply(list(full = list(B_full, c(1, 30)), main = list(B_main, c(2, 30))), function(z) {
    sel <- sim$freqs >= z[[2]][1] - 1e-9
    M <- age_adjust(sim$Y$posterior[, sel], sim$age, sim$group == "Normal")
    C <- smooth_gcv(M, z[[1]]); fitted <- t(z[[1]]$Phi %*% C)
    lowf <- sim$freqs[sel] < 3
    c(rmse_low = sqrt(mean((M - fitted)[, lowf]^2)), rmse_rest = sqrt(mean((M - fitted)[, !lowf]^2)),
      log_lambda = attr(C, "log_lambda"), df = attr(C, "df"))
  })
}))
tab_edge <- data.frame(range = c("1-30 Hz", "2-30 Hz"),
                       log10_lambda = c(median(edge["log_lambda", "full", ]), median(edge["log_lambda", "main", ])),
                       effective_df = c(median(edge["df", "full", ]), median(edge["df", "main", ])),
                       rmse_below_3Hz = c(median(edge["rmse_low", "full", ]), median(edge["rmse_low", "main", ])),
                       rmse_3_30Hz = c(median(edge["rmse_rest", "full", ]), median(edge["rmse_rest", "main", ])))
cat("\nQ5. Smoothing residual RMSE (posterior region, median over replicates):\n")
print(format(tab_edge, digits = 3), row.names = FALSE)

# =============================================================================
# 7. Tables
# =============================================================================
write_table(tab_power, "sim_power_type1.csv")
write_table(tab_recovery, "sim_recovery.csv")
write_table(tab_edge, "sim_filter_edge.csv")
write_table(do.call(rbind, lapply(names(scenarios), function(s) {
  e <- scenarios[[s]]
  data.frame(scenario = s, theta = if (is.null(e$theta)) 0 else e$theta, paf = if (is.null(e$paf)) 0 else e$paf,
             chi = if (is.null(e$chi)) 0 else e$chi, alpha = if (is.null(e$alpha)) 0 else e$alpha,
             beta = if (is.null(e$beta)) 0 else e$beta,
             alpha_regions = if (is.null(e$alpha_regions)) "all" else paste(e$alpha_regions, collapse = "/"))
})), "sim_scenarios.csv")
saveRDS(list(cfg = sim_cfg, scenarios = scenarios, power = tab_power, recovery = tab_recovery,
             edge = tab_edge, oracle_pve = oracle$mf$pve),
        file.path(sim_cfg$output_dir, "simulation_results.rds"))
cat("\nOutputs in:", normalizePath(sim_cfg$output_dir), "\n")
