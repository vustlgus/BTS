# ----- Smoothness constraint matrix H -----
smoothness = function(V, Tr, d, r){
  z = abt_constraints_cpp(as.matrix(V), matrix(as.integer(Tr), ncol = 3), as.integer(d), as.integer(r))
  H = Matrix::sparseMatrix(i = z$i, j = z$j, x = z$x, dims = c(z$nrow, z$ncol))
  attr(H, "parts") = z$parts
  H
}

H_matrix = smoothness
