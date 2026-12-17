marker_qc <- function(g, limits=c(.85,.90,.95,.98)) {
  stopifnot(is.matrix(g),is.numeric(g),all(is.na(g)|g %in% 0:2),
            nrow(g)>2,length(limits)>0,all(limits>0 & limits<=1))
  call <- colMeans(!is.na(g))
  varying <- vapply(seq_len(ncol(g)),function(i) length(unique(na.omit(g[,i])))>1L,logical(1))
  score <- lapply(limits,function(z) {
    keep <- call>=z & varying
    if(sum(keep)<2) stop("Insufficient variable markers for PCA.")
    x <- g[,keep,drop=FALSE]
    for(j in seq_len(ncol(x))) x[is.na(x[,j]),j] <- mean(x[,j],na.rm=TRUE)
    fit <- prcomp(x,center=TRUE,scale.=TRUE)
    list(retained=sum(keep),pc12=sum(fit$sdev[1:2]^2)/sum(fit$sdev^2),
         distances=as.numeric(dist(fit$x[,1:2,drop=FALSE])))
  })
  reference <- score[[which.min(limits)]]$distances
  data.frame(threshold=limits, markers=vapply(score,function(x) x$retained,integer(1)),
             pc12_fraction=vapply(score,function(x) x$pc12,numeric(1)),
             pca_distance_rho=vapply(score,function(x) cor(reference,x$distances,method="spearman"),numeric(1)))
}
