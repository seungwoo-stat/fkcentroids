# This script also runs under R CMD check with the installed package.
if (!exists("fkmeans", mode = "function")) library(fkcentroids)
checks <- list()
w <- function(x) c(diff(x)[1]/2, diff(x, lag=2)/2, tail(diff(x),1)/2)
near <- function(a,b,tol=1e-10) isTRUE(all.equal(as.numeric(a),as.numeric(b), tolerance=tol))
check <- function(name,expr){
  ans <- tryCatch({force(expr); TRUE},error=function(e){message(conditionMessage(e)); FALSE})
  checks[[name]] <<- ans
  cat(if(ans) "PASS " else "FAIL ", name, "\n", sep="")
}
check("constant-centroid on nonuniform grid", {
  t <- c(0,.1,1); y <- cbind(rep(1,3),rep(2,3),rep(3,3))
  r <- fkmeans(y,t,t,sync_map="none",k=1)
  stopifnot(near(r$centers.Ytilde,rowMeans(y)))
})
check("correct minimum L2 pair and objective on a nonuniform grid", {
  t <- c(0,.1,1); y <- cbind(c(0,0,0), c(4,0,0), c(0,1,0))
  # Three possible pairs; singleton contributes zero SSE.
  pairs <- combn(3,2)
  obj <- apply(pairs,2,function(p) sum(w(t)*(y[,p[1]]-y[,p[2]])^2)/2)
  expect <- pairs[,which.min(obj)]
  set.seed(321); r <- fkmeans(y,t,t,sync_map="none",k=2,nstart=30)
  stopifnot(r$cluster[expect[1]]==r$cluster[expect[2]],
            r$cluster[setdiff(1:3,expect)]!=r$cluster[expect[1]],
            near(r$tot.withinss,min(obj)))
  for (g in seq_len(2))
    stopifnot(near(r$centers.Ytilde[,g],rowMeans(y[,r$cluster==g,drop=FALSE])))
})
check("weighted objective and decoding across positive grids", {
  y <- cbind(c(2,0,4),c(4,3,1),c(1,5,2))
  for (t in list(c(0,.1,1),c(0,.5,1),c(0,.8,1),c(2,2.5,4))) {
    r <- fkmeans(y,t,t,sync_map="none",k=1)
    mu <- rowMeans(y)
    stopifnot(near(r$centers.Ytilde,mu),near(r$tot.withinss,sum((y-mu)^2*w(t))))
  }
})
check("unchanged phase-and-amplitude positive-weight branch", {
  t <- c(0,.1,1); X <- rbind(c(-1,0,1,2),c(1,0,-1,-2))
  Y <- rbind(c(0,1,3,4),c(0,2,0,1),c(2,1,0,-1))
  set.seed(321); r <- fkmeans_pre(X,Y,t,k=2,alpha_scale=1,nstart=10)
  for (g in seq_len(2)) stopifnot(near(r$centers.Xclrv[,g],rowMeans(X[,r$cluster==g,drop=FALSE])),near(r$centers.Y[,g],rowMeans(Y[,r$cluster==g,drop=FALSE])))
})
cat(sum(unlist(checks)), "/", length(checks), " checks passed\n",sep="")
if (!all(unlist(checks))) quit(status=1L)
