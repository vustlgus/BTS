# Setup
DATA_FILE = "data/azov_l3_monthly_buffered_v3.RData"
TIME_DIR  = "time"
RDS_DIR   = "RDS"
PLT_DIR   = "plt/realdata_multi"
TAG       = "realdata_multi"

for(dir in c(TIME_DIR, RDS_DIR, PLT_DIR)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)

library(ggplot2)
library(viridisLite)

source("codes/R_functions/BirthDeathMCMC_new.R")
source("codes/R_functions/MultiChain.R")
print("Source codes are loaded")

# Arguments: n_chains, cores, n_mcmc_sample, nburnin
args          = commandArgs(trailingOnly = TRUE)
n_chains      = if(length(args) >= 1) as.integer(args[1]) else 4L
cores         = if(length(args) >= 2) as.integer(args[2]) else n_chains
n_mcmc_sample = if(length(args) >= 3) as.integer(args[3]) else 20000L
nburnin       = if(length(args) >= 4) as.integer(args[4]) else 15000L
cat(sprintf(">>> chains = %d, cores = %d, n_mcmc_sample = %d, nburnin = %d\n",
            n_chains, cores, n_mcmc_sample, nburnin))

# Load data (coordinates already scaled to [0, 1])
load(file = DATA_FILE)
traindata = Simulation[['traindata']]; testdata = Simulation[['testdata']]
Polygon = Simulation[['domain']]; segments = Simulation[['segments']]

y = traindata[,ncol(traindata)]; Z = as.matrix(traindata[,c(1,2)]); Z_pred = as.matrix(testdata[,c(1,2)])

# Back to map coordinates
x.min = Simulation$scaling[1]; x.max = Simulation$scaling[2]
y.min = Simulation$scaling[3]; y.max = Simulation$scaling[4]
rx = function(x) x.min + x*(x.max - x.min)
ry = function(y) y.min + y*(y.max - y.min)

cat(sprintf("n_train = %d, n_test = %d\n", nrow(Z), nrow(Z_pred)))

# Initial values and hyperparameters
inits = list("n_b_init" = 5, "n_i_init" = 5, "sigma2_init" = 0.5, "g_init" = 10, "tau_init" = 0.5, "eta_init" = 0)
prior = list("c_g" = 1, "a_sigma" = 0.001, "b_sigma" = 0.001, "delta" = 1000, "c_B" = 1, "c_I" = 1)
init_ranges = list(n_b = c(0, 10), n_i = c(0, 30))
info = list("type" = "azov", "noise" = "real", "datsize" = 3)

# Fit multiple chains
fit = fitABT_multi(y = y, Z = Z, Z_pred = Z_pred, Polygon = Polygon, segments = segments,
                   inits = inits, prior = prior, n_mcmc_sample = n_mcmc_sample, nburnin = nburnin,
                   d = 5, r = 1, h_B = 0.1, r_I = 0.1,
                   n_chains = n_chains, cores = cores, seed = 111, init_ranges = init_ranges,
                   info = info, verbose = FALSE)
fit$scaling = Simulation$scaling
saveRDS(fit, file.path(RDS_DIR, paste0(TAG, ".RDS")))

# Save summaries
ok = which(fit$chains_ok)
keep = (nburnin + 1):n_mcmc_sample
avg.predictions = fit$pred_mean
lmse_result = NA

chain_time = sapply(fit$chains[ok], `[[`, "elapsed_seconds")
write.csv(data.frame(chain = c("total", ok), elapsed_sec = c(fit$elapsed_seconds, chain_time)),
          file.path(TIME_DIR, paste0("timelog_", TAG, ".csv")), row.names = FALSE)

dg = fit$diagnostics; pd = fit$pred_diagnostics
summary_out = data.frame(
  time_elapsed = fit$elapsed_seconds, lmse = lmse_result,
  mean_tau = mean(fit$draws$tau), mean_lambda = mean(fit$draws$lambda),
  mean_sigma = mean(fit$draws$sigma2), mean_k = mean(fit$draws$k),
  n_chains_ok = length(ok),
  max_rhat_param = if(is.null(dg)) NA else max(dg$rhat, na.rm = TRUE),
  mean_rhat_pred = if(is.null(pd)) NA else pd$mean_rhat,
  max_rhat_pred  = if(is.null(pd)) NA else pd$max_rhat,
  mean_ess_pred  = if(is.null(pd)) NA else pd$mean_ess_bulk)
write.csv(summary_out, file.path(RDS_DIR, paste0("Summary_", TAG, ".csv")), row.names = FALSE)

chain_tab = data.frame(
  chain = ok,
  n_b_init = sapply(fit$inits[ok], `[[`, "n_b_init"), n_i_init = sapply(fit$inits[ok], `[[`, "n_i_init"),
  g_init = sapply(fit$inits[ok], `[[`, "g_init"), tau_init = sapply(fit$inits[ok], `[[`, "tau_init"),
  mean_tau = colMeans(fit$draws$tau), mean_lambda = colMeans(fit$draws$lambda),
  mean_sigma = colMeans(fit$draws$sigma2), mean_k = colMeans(fit$draws$k),
  accept_rate = sapply(fit$chains[ok], function(f) mean(grepl("^accepted", f$movetypes))),
  elapsed_sec = chain_time)
write.csv(chain_tab, file.path(RDS_DIR, paste0("Chains_", TAG, ".csv")), row.names = FALSE)

if(!is.null(dg)) write.csv(dg, file.path(RDS_DIR, paste0("Diagnostics_", TAG, ".csv")), row.names = FALSE)

print(summary_out, digits = 4, row.names = FALSE)
print(chain_tab, digits = 4, row.names = FALSE)
if(!is.null(dg)) print(dg, digits = 3, row.names = FALSE)

# Plotting
chain_series = function(name, idx = NULL){
  do.call(rbind, lapply(ok, function(ch){
    v = fit$chains[[ch]][[name]]; i = if(is.null(idx)) seq_along(v) else idx
    data.frame(iter = i, value = v[i], chain = factor(ch))
  }))
}
chain_cols = scale_colour_brewer(palette = "Set1")

# plt1: log-likelihood and log-posterior traces
c1 = rbind(cbind(chain_series("logevitracker"), panel = "log-likelihood"),
           cbind(chain_series("logpost"), panel = "log-posterior"),
           cbind(chain_series("logevitracker", keep), panel = "logevi after burn-in"),
           cbind(chain_series("logpost", keep), panel = "logpost after burn-in"))
c1$panel = factor(c1$panel, levels = c("log-likelihood", "log-posterior", "logevi after burn-in", "logpost after burn-in"))
p1 = ggplot(c1, aes(iter, value, colour = chain)) + geom_line(linewidth = 0.3) +
  facet_wrap(~ panel, scales = "free", ncol = 2) + chain_cols + theme_bw() + labs(x = "iteration", y = NULL)
ggsave(file.path(PLT_DIR, "plt1.png"), p1, width = 8, height = 6, dpi = 100)

# plt2: parameter traces and histograms
pars = c(k = "ksamples", sigma2 = "sigma_2samples", tau = "tausamples", lambda = "gsamples")
c2 = do.call(rbind, lapply(names(pars), function(p) cbind(chain_series(pars[[p]]), parameter = p)))
c2$parameter = factor(c2$parameter, levels = names(pars))
p2a = ggplot(c2, aes(iter, value, colour = chain)) + geom_line(linewidth = 0.3) +
  geom_vline(xintercept = nburnin, linetype = 2, colour = "grey40") +
  facet_wrap(~ parameter, scales = "free_y", nrow = 1) + chain_cols + theme_bw() +
  labs(x = "iteration", y = NULL, title = "Traces (dashed: end of burn-in)")
h2 = c2[c2$iter > nburnin, ]
p2b = ggplot(h2, aes(value, fill = chain)) + geom_histogram(bins = 30, position = "identity", alpha = 0.45) +
  facet_wrap(~ parameter, scales = "free", nrow = 1) + scale_fill_brewer(palette = "Set1") + theme_bw() +
  labs(x = NULL, y = NULL, title = "After burn-in")
png(file.path(PLT_DIR, "plt2.png"), width = 1200, height = 700)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1)))
print(p2a, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p2b, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
invisible(dev.off())

# plt3: posterior mean prediction (scaled coordinates)
pred_df = data.frame(s1 = testdata[,1], s2 = testdata[,2], r1 = rx(testdata[,1]), r2 = ry(testdata[,2]),
                     z = avg.predictions)
p3 = ggplot(pred_df, aes(s1, s2)) + geom_point(aes(col = z)) +
  scale_color_viridis_c(option = "turbo", name = "Chl-a (mg/m³)", na.value = "white") +
  labs(title = sprintf("Proposed model_original prediction (%d chains pooled)", length(ok))) + theme_bw()
ggsave(file.path(PLT_DIR, "plt3.png"), p3, width = 6, height = 4.5, dpi = 100)

# plt4: posterior mean prediction (map coordinates)
p4 = ggplot(pred_df, aes(r1, r2)) + geom_point(aes(col = z)) +
  scale_color_viridis_c(option = "turbo", name = "Chl-a (mg/m³)", na.value = "white") +
  coord_equal() + labs(x = "s1", y = "s2", title = "Proposed model_reverse-scaled") + theme_minimal()
ggsave(file.path(PLT_DIR, "plt4.png"), p4, width = 6, height = 4.5, dpi = 100)

# plt5: last triangulation of each chain
loadNamespace("RTriangle")
test_col = viridis(20, alpha = .22)[as.numeric(cut(avg.predictions, breaks = 20))]
nr = ceiling(length(ok)/2); nc = min(length(ok), 2)
png(file.path(PLT_DIR, "plt5.png"), width = 600*nc, height = 450*nr)
par(mfrow = c(nr, nc), mar = c(2, 2, 3, 1))
for(ch in ok){
  tri = fit$chains[[ch]]$lastTri; P = cbind(rx(tri$P[,1]), ry(tri$P[,2]))
  lp = fit$chains[[ch]]$logpost[keep]; le = fit$chains[[ch]]$logevitracker[keep]
  plot(P, type = "n", asp = 1, xlab = "", ylab = "",
       main = sprintf("chain %d: Ntriangle = %d, logpost = %.3f, logevi = %.3f", ch, nrow(tri$T), mean(lp), mean(le)))
  points(rx(testdata[,1]), ry(testdata[,2]), col = test_col, pch = 16, cex = 0.5)
  for(t in seq_len(nrow(tri$T))) polygon(P[tri$T[t,], ], border = "grey30")
  polygon(rx(Polygon[,1]), ry(Polygon[,2]), border = "red", lwd = 2)
  points(P, pch = 1, cex = 0.7)
}
invisible(dev.off())

# plt6: posterior mean prediction of each chain
per_chain = do.call(rbind, lapply(ok, function(ch)
  data.frame(r1 = pred_df$r1, r2 = pred_df$r2, z = rowMeans(fit$chains[[ch]]$testpredictions), chain = paste("chain", ch))))
p6 = ggplot(per_chain, aes(r1, r2)) + geom_point(aes(col = z), size = 0.6) +
  scale_color_viridis_c(option = "turbo", name = "Chl-a (mg/m³)") + facet_wrap(~ chain) +
  coord_equal() + labs(x = "s1", y = "s2", title = "Posterior mean prediction by chain") + theme_minimal()
ggsave(file.path(PLT_DIR, "plt6.png"), p6, width = 9, height = 3.5*nr, dpi = 100)

# plt7: R-hat of predictions
if(!is.null(pd)){
  rh = data.frame(r1 = pred_df$r1, r2 = pred_df$r2, rhat = pd$per_location[, "rhat"])
  p7 = ggplot(rh, aes(r1, r2)) + geom_point(aes(col = rhat), size = 0.6) +
    scale_color_viridis_c(option = "magma", name = "R-hat") + coord_equal() +
    labs(x = "s1", y = "s2", title = sprintf("R-hat of predictions (mean %.3f, max %.3f)", pd$mean_rhat, pd$max_rhat)) +
    theme_minimal()
  ggsave(file.path(PLT_DIR, "plt7.png"), p7, width = 6, height = 4.5, dpi = 100)
}

cat(sprintf("\nSaved to:\n  %s\n  %s\n  %s\n", RDS_DIR, TIME_DIR, PLT_DIR))
