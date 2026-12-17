# ----- Prediction workspace -----
abt_prediction_workspace = function(X, d, cache_mb = 32){
  X = as.matrix(X)
  e = new.env(parent = emptyenv())
  e$X = X; e$d = d
  e$xorder = order(X[,1]); e$xsorted = X[e$xorder, 1]
  e$triangles = abt_cache(cache_mb*1024^2)
  e$counts = list()
  e
}

# ----- Prediction blocks for the current triangulation -----
abt_prediction_prepare = function(model, ws){
  tri = model$tri; X = ws$X
  m = (ws$d+1)*(ws$d+2)/2
  owned = logical(nrow(X))
  blocks = vector("list", nrow(tri$T))

  for(t in seq_len(nrow(tri$T))){
    key = tri$keys[t]

    borrowed = NULL
    if(!is.null(ws$source_cache)) borrowed = abt_cache_get(ws$source_cache, key)
    if(!is.null(borrowed)){
      entry = list(ids = borrowed$ids, B = borrowed$B)
      abt_increment(ws, "prediction_borrowed_triangles")
    } else {
      entry = abt_cache_get(ws$triangles, key, touch = TRUE)
    }

    if(is.null(entry)){
      v = tri$P[tri$T[t,], , drop = FALSE]
      pad = 4e-12*max(1, max(abs(v)))
      a = findInterval(min(v[,1]) - pad, ws$xsorted) + 1L
      b = findInterval(max(v[,1]) + pad, ws$xsorted)
      ids = if(a <= b) ws$xorder[seq.int(a, b)] else integer()
      ids = sort(ids[X[ids,2] >= min(v[,2]) - pad & X[ids,2] <= max(v[,2]) + pad])
      entry = abt_triangle_basis_cpp(v, X, ws$d, ids)
      abt_cache_put(ws$triangles, key, entry)
      abt_increment(ws, "prediction_new_triangles")
    } else if(is.null(borrowed)){
      abt_increment(ws, "prediction_reused_triangles")
    }

    keep = !owned[entry$ids]
    blocks[[t]] = if(all(keep)) entry else list(ids = entry$ids[keep], B = entry$B[keep, , drop = FALSE])
    owned[entry$ids[keep]] = TRUE
  }

  if(any(!owned)) stop("Prediction locations outside triangulated domain")
  abt_increment(ws, "prediction_mesh_builds")
  list(blocks = blocks, n = nrow(X), m = m)
}

# ----- Evaluate predictions -----
abt_prediction_evaluate = function(model, prepared, beta){
  abt_predict_blocks_cpp(model$space$Q, as.numeric(beta), prepared$blocks, prepared$n, prepared$m)
}
