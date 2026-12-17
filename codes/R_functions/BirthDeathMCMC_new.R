# ----- Load Functions and Packages -----
Rcpp::sourceCpp('codes/C_functions/FastMatrices.cpp')
Rcpp::sourceCpp('codes/C_functions/FastNull.cpp')

source('codes/R_functions/H_matrix.R')
source('codes/R_functions/FastEngine.R')
source('codes/R_functions/FastPrediction.R')
source('codes/R_functions/Geometry.R')
source('codes/R_functions/plot_triangulation.R')

# ----- Helper: dense prediction design -----
abt_prediction_design = function(model, X, d){
  Q = model$space$Q
  if(nrow(X) == 0) return(matrix(numeric(), 0, ncol(Q) + 1))

  m = (d+1)*(d+2)/2
  W = matrix(0, nrow(X), ncol(Q) + 1); W[,1] = 1
  owned = rep(FALSE, nrow(X))

  for(t in seq_len(nrow(model$tri$T))){
    block = abt_triangle_basis_cpp(model$tri$P[model$tri$T[t,], , drop = FALSE], X, d, which(!owned))
    ids = block$ids
    if(length(ids)){
      W[ids, -1] = block$B %*% Q[(t-1)*m + seq_len(m), , drop = FALSE]
      owned[ids] = TRUE
    }
  }
  if(any(!owned)) stop("Prediction locations outside triangulated domain")
  W
}

# Fit Bayesian triangulation splines by birth-death-move MCMC
#   y, Z: training responses and coordinates; Z_pred: prediction coordinates
#   Polygon, segments: vertices and edges of the domain boundary (a single simple polygon)
#   inits, prior: named lists of initial values and hyperparameters
#   d, r: spline degree and smoothness; h_B, r_I: boundary / interior move radii
#   control: optional engine settings (defaults in abt_workspace)

fitABT = function(y, Z, Z_pred, Polygon, segments, inits, prior, n_mcmc_sample, nburnin, d, r, h_B, r_I,
                  info = NULL, verbose = FALSE, seed, control = list()){

  set.seed(seed)
  Timestart = proc.time()[3]

  # Setting
  Z = as.matrix(Z); Z_pred = as.matrix(Z_pred); y = as.numeric(y)
  domain = abt_domain(Polygon, segments)
  ws = abt_workspace(Z, y, d, r, control)

  g = inits$g_init
  tau = inits$tau_init

  niter = as.integer(n_mcmc_sample)
  tausamples = numeric(niter)
  gsamples = numeric(niter)
  sigma_2samples = numeric(niter)
  etasamples = numeric(niter)
  ksamples = numeric(niter)
  logevitracker = numeric(niter)
  logpost = numeric(niter)
  k_Bsamples = integer(niter); k_Isamples = integer(niter); dimensions = integer(niter)
  logacceptance = rep(-Inf, niter)
  movetypes = character(niter); proposal_types = character(niter)
  testpredictions = matrix(NA_real_, nrow(Z_pred), niter - nburnin)
  invalid = 0L

  # Initialize triangulation
  min_angle = ws$control$min_angle; min_edge = ws$control$min_edge
  state = ws$control$initial_state
  if(is.null(state)){
    for(try in 1:1000){
      state = abt_initial_state(domain, inits$n_b_init, inits$n_i_init)
      tri = abt_triangulate(state, domain)
      if(abt_admissible(tri, min_angle, min_edge)) break
      if(try == 1000) stop("No admissible initial triangulation found")
    }
  } else {
    tri = abt_triangulate(state, domain)
    if(!abt_admissible(tri, min_angle, min_edge)) stop("Initial state is not admissible")
  }

  model = abt_model(tri, ws)
  post = abt_posterior(model, prior, g, tau)
  cat("Initialization Completed", "\n")

  # Prediction setting
  prediction = NULL
  prediction_method = ws$control$prediction_method
  if(prediction_method == "auto") prediction_method = ifelse(nrow(Z_pred) <= 1000L, "dense", "direct")

  pred_ws = NULL
  if(prediction_method == "direct" && nrow(Z_pred) > 0 && nburnin < niter){
    pred_ws = abt_prediction_workspace(Z_pred, d, ws$control$prediction_cache_mb)
    if(identical(as.vector(Z), as.vector(Z_pred))) pred_ws$source_cache = ws$triangles
  }

  # MCMC loop
  for(iter in seq_len(niter)){

    # (1) Proposal: B/I birth, death, move
    prop = abt_propose(state, domain, h_B, r_I, prior, ws$control$proposal_weights)
    proposal_types[iter] = abt_families[prop$family]
    kind = c("birth", "birth", "death", "death", "move", "move")[prop$family]
    accepted = FALSE

    # (2) Metropolis-Hastings step
    valid = prop$valid
    if(valid){
      tri_prop = abt_triangulate(prop$state, domain)
      valid = abt_admissible(tri_prop, min_angle, min_edge)
    }

    if(valid){
      proposed = abt_model(tri_prop, ws, model,
                           cache_store = prop$family %in% c(3L, 4L), defer_eigen = ws$control$defer_eigen)
      pp = abt_posterior(proposed, prior, g, tau, use_spectrum = !ws$control$defer_eigen)

      logacceptance[iter] = pp$logevi - post$logevi + prop$log_ratio
      accepted = log(runif(1)) <= logacceptance[iter]

      if(accepted){
        state = prop$state
        model = abt_complete_model(proposed, ws)
        post = pp
        prediction = NULL
        abt_store_model(model, ws)
      }
    } else {
      invalid = invalid + 1L
    }
    movetypes[iter] = paste(ifelse(accepted, "accepted", "rejected"), kind)

    # (3) Sampling parameters: sigma^2, (eta, theta), tau, lambda
    update = abt_refresh(model, prior, post, g)
    g = update$g; tau = update$tau; post = update$post

    # (4) Save updated values
    tausamples[iter] = tau
    gsamples[iter] = g
    sigma_2samples[iter] = update$sigma2
    etasamples[iter] = update$beta[1]
    k_Bsamples[iter] = nrow(state$boundary)
    k_Isamples[iter] = nrow(state$interior)
    ksamples[iter] = k_Bsamples[iter] + k_Isamples[iter]
    dimensions[iter] = length(update$beta)

    logevitracker[iter] = post$logevi
    grid_id = which.min(abs(model$grid - tau))
    logpost[iter] = post$logevi + abt_log_vertex_prior(state, domain, prior) +
      dexp(g, rate = prior$c_g, log = TRUE) + model$logweights[grid_id]

    # (5) Prediction (after burn-in)
    if(iter > nburnin && nrow(Z_pred) > 0){
      if(is.null(prediction)){
        if(is.null(pred_ws)){
          prediction = abt_prediction_design(model, Z_pred, d)
        } else {
          prediction = abt_prediction_prepare(model, pred_ws)
        }
        abt_increment(ws, "prediction_builds")
      }

      if(is.null(pred_ws)){
        testpredictions[, iter - nburnin] = prediction %*% update$beta
      } else {
        testpredictions[, iter - nburnin] = abt_prediction_evaluate(model, prediction, update$beta)
      }
    }

    if(verbose && ws$control$progress_every > 0 && iter %% ws$control$progress_every == 0){
      cat(sprintf("[Note] Iteration: %d / %d completed\n", iter, niter))
    }
  }

  # Return
  return(list("tausamples" = tausamples,
              "gsamples" = gsamples,
              "sigma_2samples" = sigma_2samples,
              "ksamples" = ksamples,
              "etasamples" = etasamples,
              "movetypes" = movetypes,
              "propos_summary" = movetypes,
              "testpredictions" = testpredictions,
              "logevitracker" = logevitracker,
              "logpost" = logpost,
              "lastTri" = model$tri,
              "steperror" = c(0L, 0L, 0L),
              "k_Bsamples" = k_Bsamples,
              "k_Isamples" = k_Isamples,
              "dimensions" = dimensions,
              "proposal_types" = proposal_types,
              "logacceptance" = logacceptance,
              "invalid_geometry_rejections" = invalid,
              "last_state" = state,
              "last_parameters" = list(g = g, tau = tau, sigma2 = update$sigma2, beta = update$beta),
              "elapsed_seconds" = unname(proc.time()[3] - Timestart),
              "model_spec" = list(vertex_measure = "unordered vertex sets; density w.r.t. m (eq. 4) includes V_B! V_I!",
                                  min_angle = min_angle, min_edge = min_edge,
                                  tau_grid = model$grid,
                                  tau_weights = exp(model$logweights),
                                  ridge = 0, covariance_jitter = 0,
                                  logpost = "collapsed density over vertices, g and discrete tau")
  ))

}
