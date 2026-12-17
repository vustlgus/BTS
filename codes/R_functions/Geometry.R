# ----- Domain -----
abt_domain = function(Polygon, segments){
  P = as.matrix(Polygon); storage.mode(P) = "double"
  n = nrow(P)
  S = as.matrix(segments)

  adjacency = lapply(seq_len(n), function(i) c(S[S[,1] == i, 2], S[S[,2] == i, 1]))
  cycle = 1L; last = 0L; now = 1L
  for(k in seq_len(n - 1)){
    nxt = setdiff(adjacency[[now]], last)[1]
    cycle = c(cycle, nxt); last = now; now = nxt
  }

  P = P[cycle, , drop = FALSE]
  nextP = P[c(2:n, 1), , drop = FALSE]
  lengths = sqrt(rowSums((P - nextP)^2))
  area = abs(sum(P[,1]*nextP[,2] - P[,2]*nextP[,1])) / 2

  list(P = P, nextP = nextP, lengths = lengths, perimeter = sum(lengths), area = area, original_order = cycle)
}

abt_inside = function(X, domain){
  if(!nrow(X)) return(logical())
  sp::point.in.polygon(X[,1], X[,2], domain$P[,1], domain$P[,2]) == 1L
}

# ----- Uniform node generation -----
abt_uniform_inner = function(domain){
  repeat {
    x = c(runif(1, min(domain$P[,1]), max(domain$P[,1])), runif(1, min(domain$P[,2]), max(domain$P[,2])))
    if(abt_inside(matrix(x, nrow = 1), domain)) return(x)
  }
}

abt_uniform_boundary = function(domain) c(sample.int(nrow(domain$P), 1, prob = domain$lengths), runif(1))

abt_initial_state = function(domain, nb, ni){
  B = matrix(numeric(), 0, 2); I = matrix(numeric(), 0, 2)
  if(nb) B = t(replicate(nb, abt_uniform_boundary(domain)))
  if(ni) I = t(replicate(ni, abt_uniform_inner(domain)))
  list(boundary = B, interior = I)
}

# ----- State check -----
abt_state_valid = function(state, domain){
  b = state$boundary; i = state$interior
  if(!is.matrix(b) || !is.matrix(i) || ncol(b) != 2 || ncol(i) != 2 || any(!is.finite(c(b, i)))) return(FALSE)
  if(nrow(b) && any(b[,1] < 1 | b[,1] > nrow(domain$P) | b[,1] != as.integer(b[,1]) | b[,2] <= 0 | b[,2] >= 1)) return(FALSE)
  if(any(!abt_inside(i, domain))) return(FALSE)

  xy = if(nrow(b)) (1 - b[,2])*domain$P[b[,1], , drop = FALSE] + b[,2]*domain$nextP[b[,1], , drop = FALSE] else matrix(numeric(), 0, 2)
  !anyDuplicated(as.data.frame(rbind(domain$P, xy, i)))
}

# ----- Triangulation -----
abt_triangulate = function(state, domain){
  B = state$boundary
  points = domain$P
  if(nrow(B)) points = rbind(points, (1 - B[,2])*domain$P[B[,1], , drop = FALSE] + B[,2]*domain$nextP[B[,1], , drop = FALSE])

  position = c(seq_len(nrow(domain$P)), if(nrow(B)) B[,1] + B[,2] else numeric())
  ord = order(position)
  boundary = points[ord, , drop = FALSE]

  P = rbind(boundary, state$interior)
  S = cbind(seq_len(nrow(boundary)), c(seq.int(2, nrow(boundary)), 1))
  tri = RTriangle::triangulate(RTriangle::pslg(P = P, S = S))
  if(nrow(tri$P) != nrow(P)) stop("Triangulator introduced untracked vertices")
  tri
}

# ----- Proposal -----
abt_families = c("B_birth", "I_birth", "B_death", "I_death", "B_move", "I_move")

abt_probabilities = function(state, weights = c(1,2,1,2,1,2)){
  b = nrow(state$boundary); i = nrow(state$interior)
  p = weights*c(TRUE, TRUE, b > 0, i > 0, b > 0, i > 0)
  setNames(p/sum(p), abt_families)
}

abt_propose = function(state, domain, h_B, r_I, prior, weights = c(1,2,1,2,1,2)){
  p = abt_probabilities(state, weights)
  f = sample.int(6, 1, prob = p)
  bound = f %in% c(1, 3, 5)
  field = if(bound) "boundary" else "interior"
  x = state[[field]]; k = nrow(x)

  if(f <= 2){
    xy = if(bound) abt_uniform_boundary(domain) else abt_uniform_inner(domain)
    x = rbind(x, xy)
  } else if(f <= 4){
    slot = sample.int(k, 1)
    x = x[-slot, , drop = FALSE]
  } else {
    slot = sample.int(k, 1)
    if(bound){
      x[slot, 2] = x[slot, 2] + runif(1, -h_B, h_B)
    } else {
      angle = runif(1, 0, 2*pi)
      radius = r_I*sqrt(runif(1))
      x[slot, ] = x[slot, ] + radius*c(cos(angle), sin(angle))
    }
  }

  candidate = state; candidate[[field]] = x
  pr = abt_probabilities(candidate, weights)
  C = if(bound) prior$c_B else prior$c_I
  log_ratio = abt_log_count(nrow(x), C) - abt_log_count(k, C) + log(pr[[c(3,4,1,2,5,6)[f]]]) - log(p[[f]])

  list(state = candidate, family = f, log_ratio = log_ratio, valid = abt_state_valid(candidate, domain))
}

# ----- Admissibility -----
abt_admissible = function(tri, min_angle = 0, min_edge = 0){
  if(min_angle <= 0 && min_edge <= 0) return(TRUE)
  A = tri$P[tri$T[,1], , drop = FALSE]; B = tri$P[tri$T[,2], , drop = FALSE]; C = tri$P[tri$T[,3], , drop = FALSE]
  a = sqrt(rowSums((B - C)^2)); b = sqrt(rowSums((C - A)^2)); c = sqrt(rowSums((A - B)^2))
  if(min(a, b, c) < min_edge) return(FALSE)
  opposite = function(x, y, z) acos(pmin(1, pmax(-1, (y^2 + z^2 - x^2)/(2*y*z))))
  angles = c(opposite(a, b, c), opposite(b, c, a), opposite(c, a, b))*180/pi
  min(angles) >= min_angle
}

# ----- Node prior -----
abt_log_count = function(k, c) if(k == 0) 0 else -c*k*log(k)

abt_log_vertex_prior = function(state, domain, prior){
  b = nrow(state$boundary); i = nrow(state$interior)
  lfactorial(b) + lfactorial(i) + abt_log_count(b, prior$c_B) + abt_log_count(i, prior$c_I) -
    b*log(domain$perimeter) - i*log(domain$area)
}
