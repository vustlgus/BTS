# ----- Cache utilities -----
abt_cache = function(limit){
  e = new.env(parent = emptyenv())
  e$items = new.env(hash = TRUE, parent = emptyenv())
  e$order = character(); e$bytes = 0; e$peak = 0; e$limit = limit
  e
}

abt_cache_get = function(cache, key, touch = FALSE){
  if(!exists(key, cache$items, inherits = FALSE)) return(NULL)
  if(touch) cache$order = c(cache$order[cache$order != key], key)
  get(key, cache$items, inherits = FALSE)$value
}

abt_cache_put = function(cache, key, value){
  size = as.numeric(object.size(value)) + nchar(key) + 256

  if(exists(key, cache$items, inherits = FALSE)){
    cache$bytes = cache$bytes - get(key, cache$items)$size
    rm(list = key, envir = cache$items)
    cache$order = cache$order[cache$order != key]
  }
  if(size > cache$limit) return(invisible(FALSE))

  while(length(cache$order) && cache$bytes + size > cache$limit){
    old = cache$order[1]
    cache$bytes = cache$bytes - get(old, cache$items)$size
    rm(list = old, envir = cache$items)
    cache$order = cache$order[-1]
  }

  assign(key, list(value = value, size = size), envir = cache$items)
  cache$order = c(cache$order, key)
  cache$bytes = cache$bytes + size
  cache$peak = max(cache$peak, cache$bytes)
  invisible(TRUE)
}

abt_increment = function(ws, name, n = 1){
  if(is.null(ws$counts[[name]])) ws$counts[[name]] = 0
  ws$counts[[name]] = ws$counts[[name]] + n
}

# ----- Workspace -----
abt_workspace = function(X, y, d, r, control = list()){
  defaults = list(cache_mb = 128, local_qr = FALSE, compress = TRUE, constraint_reduction = TRUE,
                  reduced_projection = TRUE, penalty_factor = TRUE, model_cache = FALSE, defer_eigen = TRUE,
                  rank_tolerance = 1e-10, prediction_method = "auto", prediction_cache_mb = 32,
                  tau_grid = seq(.05, .95, .01), tau_weights = NULL, proposal_weights = c(1,2,1,2,1,2),
                  initial_state = NULL, progress_every = 50L,
                  min_angle = 0, min_edge = 0)

  unknown = setdiff(names(control), names(defaults))
  if(length(unknown)) stop("Unknown control option(s): ", paste(unknown, collapse = ", "),
                           "\n  Available: ", paste(names(defaults), collapse = ", "))

  control = utils::modifyList(defaults, control)

  e = new.env(parent = emptyenv())
  e$X = X; e$y = y; e$d = d; e$r = r; e$control = control; e$counts = list()

  e$triangles = abt_cache(control$cache_mb*1024^2*.4)
  e$shared = abt_cache(if(control$local_qr) control$cache_mb*1024^2*.6 else 0)
  e$models = abt_cache(if(control$model_cache && !control$local_qr) control$cache_mb*1024^2*.6 else 0)

  e$xorder = order(X[,1]); e$xsorted = X[e$xorder, 1]
  e
}

# ----- Canonical mesh -----
abt_canonical_mesh = function(tri){
  V = as.matrix(tri$P)
  Tr = matrix(as.integer(tri$T), ncol = 3)
  nt = nrow(Tr); rows = seq_len(nt)

  first = rep(1L, nt)
  for(j in 2:3){
    a = V[Tr[cbind(rows, first)], , drop = FALSE]
    b = V[Tr[,j], , drop = FALSE]
    choose = b[,1] < a[,1] | (b[,1] == a[,1] & b[,2] < a[,2])
    first[choose] = j
  }
  perm = (outer(first - 1L, 0:2, '+') %% 3L) + 1L
  Tr = matrix(Tr[cbind(rep(rows, 3), as.vector(perm))], ncol = 3)

  a = V[Tr[,2], , drop = FALSE] - V[Tr[,1], , drop = FALSE]
  b = V[Tr[,3], , drop = FALSE] - V[Tr[,1], , drop = FALSE]
  det = a[,1]*b[,2] - a[,2]*b[,1]
  if(any(!is.finite(det) | det == 0)) stop('Degenerate triangle')
  flip = det < 0
  Tr[flip, 2:3] = Tr[flip, 3:2]
  perm[flip, 2:3] = perm[flip, 3:2]
  if(!is.null(tri$NB)) tri$NB = matrix(tri$NB[cbind(rep(rows, 3), as.vector(perm))], ncol = 3, dimnames = dimnames(tri$NB))

  coords = matrix(as.vector(t(V[as.vector(t(Tr)), , drop = FALSE])), ncol = 6, byrow = TRUE)
  ord = do.call(order, as.data.frame(coords))
  Tr = Tr[ord, , drop = FALSE]
  inverse = match(rows, ord)
  if(!is.null(tri$NB)){
    tri$NB = tri$NB[ord, , drop = FALSE]
    good = tri$NB > 0
    tri$NB[good] = inverse[tri$NB[good]]
  }
  for(field in c('VP', 'VN', 'VA')){
    if(!is.null(tri[[field]]) && nrow(tri[[field]]) == nt) tri[[field]] = tri[[field]][ord, , drop = FALSE]
  }
  if(!is.null(tri$VE)){
    good = tri$VE > 0
    tri$VE[good] = inverse[tri$VE[good]]
  }

  encoded = matrix(sprintf('%a', coords[ord, , drop = FALSE]), nrow = nt)
  tri$P = V; tri$T = Tr
  tri$keys = do.call(paste, c(unname(as.data.frame(encoded)), sep = '/'))
  tri
}

# ----- Null space of the constraints -----
abt_normalize_H = function(H){
  if(!nrow(H)) return(H)
  norm = sqrt(Matrix::rowSums(H*H))
  if(any(norm == 0)) stop("Zero constraint row")
  Matrix::Diagonal(x = 1/norm) %*% H
}

abt_center_H = function(H) rbind(H, Matrix::Matrix(rep(1/sqrt(ncol(H)), ncol(H)), nrow = 1, sparse = TRUE))

abt_null = function(H, tol){
  if(inherits(H, "sparseMatrix")) abt_null_sparse_cpp(as(H, "dgCMatrix"), tol) else abt_null_dense(H, tol)
}

abt_null_dense = function(H, tol) abt_null_lapack_cpp(as.matrix(H), tol)

abt_null_reference = function(H, tol){
  H = as.matrix(H); m = ncol(H)
  if(!nrow(H)) return(diag(m))
  H = H/sqrt(rowSums(H*H))
  factor = qr(t(H), LAPACK = TRUE)
  diagonal = abs(diag(factor$qr))
  rank = sum(diagonal > tol*max(diagonal))
  seed = matrix(0, m, m - rank)
  if(rank < m) seed[cbind(rank + seq_len(m - rank), seq_len(m - rank))] = 1
  qr.qy(factor, seed)
}

abt_space = function(tri, ws, previous = NULL){
  raw = H_matrix(tri$P, tri$T, ws$d, ws$r)
  parts = attr(raw, "parts")
  H = abt_normalize_H(raw)
  C = abt_center_H(H)
  m = (ws$d+1)*(ws$d+2)/2
  Q = NULL; reduction = NULL
  tol = ws$control$rank_tolerance
  null = if(ws$control$constraint_reduction) abt_null else abt_null_reference

  if(ws$control$local_qr && !is.null(previous) && nrow(tri$T) >= 12){
    shared = tri$keys %in% previous$tri$keys
    if(mean(shared) >= .65 && !all(shared)){
      sr = rep(FALSE, nrow(H))
      if(nrow(parts)){
        for(e in which(shared[parts$a] & shared[parts$b])) sr[seq.int(parts$begin[e], parts$end[e])] = TRUE
      }
      common = as.vector(t(outer(which(shared) - 1L, seq_len(m), function(a, b) a*m + b)))
      changed = setdiff(seq_len(ncol(H)), common)

      if(sum(sr) >= .35*ncol(H)){
        key = paste(ws$d, ws$r, paste(tri$keys[shared], collapse = ";"), sep = "|")
        qs = abt_cache_get(ws$shared, key)
        if(is.null(qs)){
          qs = null(H[sr, common, drop = FALSE], tol)
          abt_cache_put(ws$shared, key, qs)
          abt_increment(ws, "new_shared_qr")
        } else {
          abt_increment(ws, "reused_shared_qr")
        }

        small = ncol(qs) + length(changed)
        if(small < .85*ncol(H)){
          remain = abt_center_H(H[!sr, , drop = FALSE])
          red = cbind(as.matrix(remain[, common, drop = FALSE] %*% qs), as.matrix(remain[, changed, drop = FALSE]))
          zz = if(ws$control$constraint_reduction) abt_null_dense(red, tol) else abt_null_reference(red, tol)
          Q = abt_local_assemble_cpp(qs, zz, common, changed, ncol(H))
          errors = abt_space_check_cpp(C, Q, TRUE)
          error = errors[1]; orth = errors[2]
          if(!is.finite(error) || error > 1e-8 || orth > 1e-8){
            Q = NULL
            abt_increment(ws, "local_qr_fallback")
          } else {
            abt_increment(ws, "local_qr")
            abt_increment(ws, "reduced_qr_dimension", small)
            abt_increment(ws, "full_qr_dimension", ncol(H))
          }
        }
      }
    }
  }

  if(is.null(Q)){
    if(ws$control$constraint_reduction && ws$control$reduced_projection && !ws$control$penalty_factor){
      reduction = abt_null_factor_cpp(as(C, "dgCMatrix"), tol)
      Q = reduction$Q; reduction$Q = NULL
    } else {
      Q = null(C, tol)
    }
    error = abt_space_check_cpp(C, Q)[1]
    abt_increment(ws, "full_qr")
  }

  if(!is.finite(error) || error > 1e-8) stop("Unstable null space: ", error)
  if(!ncol(Q)) stop("No nonconstant spline coefficient remains")
  list(Q = Q, H = H, rank = ncol(H) - ncol(Q), constraint_residual = error, reduction = reduction)
}

# ----- Model construction -----
abt_model_key = function(tri){
  paste(nrow(tri$P), paste(sprintf("%a", as.vector(tri$P)), collapse = ","),
        paste(as.vector(tri$T), collapse = ","), sep = "|")
}

abt_complete_model = function(model, ws){
  if(is.null(model$eigenvalues)){
    model$eigenvalues = abt_eigen_cpp(model$roughness)
    abt_increment(ws, "spectrum_builds")
  }
  if(is.null(model$grid_logdet)){
    model$grid_logdet = vapply(model$grid, function(u) sum(log(1 - u + u*model$eigenvalues/model$vertices)), numeric(1))
  }
  model
}

abt_store_model = function(model, ws){
  if(ws$models$limit <= 0 || is.null(model$cache_key)) return(invisible(NULL))
  old = abt_cache_get(ws$models, model$cache_key)
  upgrade = !is.null(old) && is.null(old$grid_logdet) && !is.null(model$grid_logdet)
  if(!is.null(old) && !upgrade) return(invisible(NULL))

  if(isTRUE(abt_cache_put(ws$models, model$cache_key, model))){
    abt_increment(ws, if(upgrade) "model_cache_upgrades" else "model_cache_stores")
  } else {
    abt_increment(ws, "model_cache_oversized")
  }
  invisible(NULL)
}

abt_model = function(tri, ws, previous = NULL, cache_store = TRUE, defer_eigen = FALSE){
  tri = abt_canonical_mesh(tri)
  m = (ws$d+1)*(ws$d+2)/2
  nt = nrow(tri$T)

  model_key = NULL
  if(ws$models$limit > 0){
    model_key = abt_model_key(tri)
    hit = abt_cache_get(ws$models, model_key, touch = TRUE)
    if(!is.null(hit)){
      abt_increment(ws, "model_cache_hits")
      hit$tri = tri
      if(!defer_eigen){
        hit = abt_complete_model(hit, ws)
        abt_store_model(hit, ws)
      }
      return(hit)
    }
    abt_increment(ws, "model_cache_misses")
  }

  space = abt_space(tri, ws, previous)

  owner = integer(nrow(ws$X))
  rr = vector("list", nt); penalty = vector("list", nt); factors = vector("list", nt)
  for(t in seq_len(nt)){
    key = tri$keys[t]
    entry = abt_cache_get(ws$triangles, key)

    if(is.null(entry)){
      v = tri$P[tri$T[t,], , drop = FALSE]
      pad = 4e-12*max(1, max(abs(v)))
      a = findInterval(min(v[,1]) - pad, ws$xsorted) + 1L
      b = findInterval(max(v[,1]) + pad, ws$xsorted)
      ids = if(a <= b) ws$xorder[seq.int(a, b)] else integer()
      ids = sort(ids[ws$X[ids,2] >= min(v[,2]) - pad & ws$X[ids,2] <= max(v[,2]) + pad])
      entry = abt_triangle_basis_cpp(v, ws$X, ws$d, ids)
      energy = abt_triangle_energy_cpp(v, ws$d, ws$control$penalty_factor)
      entry$penalty = energy$penalty; entry$factor = energy$factor
      entry$owned = NULL
      abt_increment(ws, "new_triangle_blocks")
    } else {
      abt_increment(ws, "reused_triangle_blocks")
    }

    select = owner[entry$ids] == 0L
    owned = entry$ids[select]
    owner[owned] = t
    if(is.null(entry$owned) || !identical(owned, entry$owned)){
      entry$rr = abt_compress_cpp(entry$B[select, , drop = FALSE], ws$y[owned])
      entry$owned = owned
      abt_increment(ws, "new_observation_qr")
    } else {
      abt_increment(ws, "reused_observation_qr")
    }

    abt_cache_put(ws$triangles, key, entry)
    rr[[t]] = entry$rr; penalty[[t]] = entry$penalty
    if(ws$control$penalty_factor) factors[[t]] = entry$factor
  }
  if(any(owner == 0)) stop("Training locations outside triangulated domain")

  if(ws$control$penalty_factor){
    model = abt_project_factor_cpp(rr, factors, space$Q, m)
    abt_increment(ws, "factor_projections")
  } else if(!is.null(space$reduction)){
    a = space$reduction
    model = abt_project_reduced_cpp(rr, penalty, a$Z, a$group, a$scale, m)
    abt_increment(ws, "reduced_projections")
    abt_increment(ws, "projection_reduced_rows", nrow(a$Z))
    abt_increment(ws, "projection_ambient_rows", nrow(space$Q))
    space$reduction = NULL
  } else {
    model = abt_project_cpp(rr, penalty, space$Q, m)
  }

  if(!ws$control$compress){
    basis = abt_basis_full_cpp(tri$P, tri$T, ws$d, ws$X)
    model$W = cbind(1, basis$B %*% space$Q); model$y = ws$y
    model$gram = crossprod(model$W); model$rhs = crossprod(model$W, ws$y)
  }

  model$tri = tri; model$space = space; model$n = nrow(ws$X); model$vertices = nrow(tri$P)
  model$grid = ws$control$tau_grid
  w = ws$control$tau_weights
  if(is.null(w)) w = rep(1, length(model$grid))
  model$logweights = log(w/sum(w))
  model$cache_key = model_key

  if(defer_eigen) abt_increment(ws, "deferred_models") else model = abt_complete_model(model, ws)
  if(cache_store) abt_store_model(model, ws)
  model
}

# ----- Posterior -----
abt_posterior = function(model, prior, g, tau, use_spectrum = TRUE){
  eigenvalues = if(use_spectrum && !is.null(model$eigenvalues)) model$eigenvalues else numeric()
  abt_posterior_cpp(model$gram, as.numeric(model$rhs), model$W, as.numeric(model$y), model$roughness,
                    eigenvalues, model$n, model$vertices, prior$a_sigma, prior$b_sigma, prior$delta, g, tau)
}

abt_refresh = function(model, prior, post, g){
  sigma2 = 1/rgamma(1, shape = prior$a_sigma + model$n/2, rate = prior$b_sigma + post$SSR/2)

  beta = as.numeric(abt_draw_cpp(as.numeric(post$mn), post$L, sigma2))
  theta = beta[-1]

  tt = sum(theta^2)
  rough = as.numeric(crossprod(theta, model$roughness %*% theta))/model$vertices
  lp = model$logweights + .5*model$grid_logdet - (model$grid*rough + (1 - model$grid)*tt)/(2*g*sigma2)
  k = sample.int(length(lp), 1, prob = exp(lp - max(lp)))
  tau = model$grid[k]

  chi = (tau*rough + (1 - tau)*tt)/sigma2
  if(!is.finite(chi) || chi <= 0) stop("Invalid GIG conditional")
  g = GIGrvg::rgig(1, lambda = 1 - length(theta)/2, chi = chi, psi = 2*prior$c_g)

  list(sigma2 = sigma2, beta = beta, tau = tau, g = g, post = abt_posterior(model, prior, g, tau))
}
