# Visualize triangulation configuration
# Author: Sunwoo Lim

plot_triangulation = function(triangulation, V, Tr, main = NULL, add = NULL, numbering = T, asp=NULL){
  if(is.null(main)){
    plot(triangulation, asp = asp)
  }else{
    plot(triangulation, main = main, asp=asp)
  }
  for(i in 1:nrow(Tr)){
    Triangle = Tr[i,]
    V1 = V[Triangle[1],]
    V2 = V[Triangle[2],]
    V3 = V[Triangle[3],]
    if(numbering){text(mean(c(V1[1], V2[1], V3[1])), mean(c(V1[2], V2[2], V3[2])), i, cex = 0.7)}
  }
}
