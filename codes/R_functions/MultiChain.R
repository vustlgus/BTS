# ----- Overdispersed initial values -----
abt_random_inits = function(inits, n_chains, tau_grid, init_ranges = list()){
  defaults = list(n_b = c(0, 2*inits$n_b_init + 2),
                  n_i = c(0, 2*inits$n_i_init + 2))
  rg = utils::modifyList(defaults, init_ranges)
  rint = function(a, b) a + sample.int(b - a + 1, 1) - 1

  out = vector("list", n_chains)
  out[[1]] = inits
  for(ch in seq_len(n_chains)[-1]){
    x = inits
    x$n_b_init = rint(rg$n_b[1], rg$n_b[2])
    x$n_i_init = rint(rg$n_i[1], rg$n_i[2])
    if(!is.null(rg$g)) x$g_init = exp(runif(1, log(rg$g[1]), log(rg$g[2])))
    if(!is.null(rg$tau)) x$tau_init = runif(1, rg$tau[1], rg$tau[2])
    out[[ch]] = x
  }
  out
}

# ----- Main function -----

fitABT_multi = function(y, Z, Z_pred, Polygon, segments, inits, prior, n_mcmc_sample, nburnin, d, r, h_B, r_I,
                        n_chains = 4, cores = n_chains, seed = 1, init_ranges = list(),
                        info = NULL, verbose = FALSE, control = list()){

  # (1) chain seeds and initial values (drawn once from the master seed)
  set.seed(seed)
  seeds = sample.int(.Machine$integer.max, n_chains)
  tau_grid = if(is.null(control$tau_grid)) seq(.05, .95, .01) else control$tau_grid
  chain_inits = abt_random_inits(inits, n_chains, tau_grid, init_ranges)

  # (2) run chains; an error in one chain does not stop the others
  run = function(ch){
    tryCatch(fitABT(y = y, Z = Z, Z_pred = Z_pred, Polygon = Polygon, segments = segments,
                    inits = chain_inits[[ch]], prior = prior,
                    n_mcmc_sample = n_mcmc_sample, nburnin = nburnin, d = d, r = r, h_B = h_B, r_I = r_I,
                    info = info, verbose = verbose, seed = seeds[ch], control = control),
             error = function(e) structure(list(message = conditionMessage(e)), class = "abt_chain_error"))
  }
  start = proc.time()[3]
  fits = if(cores > 1){
    parallel::mclapply(seq_len(n_chains), run, mc.cores = cores, mc.preschedule = FALSE)
  } else {
    lapply(seq_len(n_chains), run)
  }
  elapsed = unname(proc.time()[3] - start)

  ok = vapply(fits, function(f) is.list(f) && !inherits(f, "abt_chain_error") && !is.null(f$tausamples), logical(1))
  for(ch in which(!ok)){
    msg = if(inherits(fits[[ch]], "abt_chain_error")) fits[[ch]]$message else as.character(fits[[ch]])
    warning(sprintf("Chain %d failed: %s", ch, msg))
  }
  if(!any(ok)) stop("All chains failed")
  fits_ok = fits[ok]

  # (3) combine post-burnin draws (iterations x chains)
  keep = (nburnin + 1):n_mcmc_sample
  params = c(tau = "tausamples", lambda = "gsamples", sigma2 = "sigma_2samples",
             eta = "etasamples", k = "ksamples", logpost = "logpost")
  draws = lapply(params, function(nm) do.call(cbind, lapply(fits_ok, function(f) f[[nm]][keep])))

  pred_mean = Reduce(`+`, lapply(fits_ok, function(f) rowMeans(f$testpredictions)))/length(fits_ok)

  # (4) convergence diagnostics (posterior package)
  diagnostics = NULL; pred_diagnostics = NULL
  if(requireNamespace("posterior", quietly = TRUE)){
    diagnostics = data.frame(parameter = names(draws),
                             rhat     = vapply(draws, posterior::rhat, numeric(1)),
                             ess_bulk = vapply(draws, posterior::ess_bulk, numeric(1)),
                             ess_tail = vapply(draws, posterior::ess_tail, numeric(1)),
                             row.names = NULL)
    if(nrow(as.matrix(Z_pred)) && length(keep) > 1){
      P = lapply(fits_ok, `[[`, "testpredictions")
      per_loc = t(vapply(seq_len(nrow(P[[1]])), function(i){
        m = do.call(cbind, lapply(P, function(p) p[i, ]))
        c(rhat = posterior::rhat(m), ess_bulk = posterior::ess_bulk(m))
      }, numeric(2)))
      pred_diagnostics = list(per_location  = per_loc,
                              mean_rhat     = mean(per_loc[, "rhat"], na.rm = TRUE),
                              max_rhat      = max(per_loc[, "rhat"], na.rm = TRUE),
                              mean_ess_bulk = mean(per_loc[, "ess_bulk"], na.rm = TRUE))
    }
  } else {
    message("Package 'posterior' not installed: R-hat / ESS are not computed")
  }

  list(chains = fits, chains_ok = ok, seeds = seeds, inits = chain_inits,
       draws = draws, pred_mean = pred_mean,
       diagnostics = diagnostics, pred_diagnostics = pred_diagnostics,
       n_mcmc_sample = n_mcmc_sample, nburnin = nburnin, elapsed_seconds = elapsed)
}
