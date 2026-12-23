args=commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
f=read.csv(args[1],check.names=FALSE)
z=read.csv(file.path(dirname(args[1]),'screen.csv'))
stopifnot(nrow(f)==120,nrow(z)==10, all(table(f$start,f$peptide,f$receptor)==10))
methods=c("HCT","OBC1","GBn","GBn2","OBC2")
for(k in methods){
 for (b in 0:1){
  g=f[f$start==b,]
  m=tapply(g[[k]],list(g$peptide,g$receptor),mean)
  v=m['D39R_Q50W',]-m['Q50W',]
  a=z[z$label==paste(k,b,sep='_'),]
  stopifnot(nrow(a)==1L)
  x=c(v,v[2:3]-v[1])
  stopifnot(max(abs(x-as.numeric(a[1,4:8])))<1e-9)
  stopifnot(all(x>0)==as.logical(a$direction))
  stopifnot(all(m[,2]>m[,3] & m[,3]>m[,1])==as.logical(a$rank))
  stopifnot((as.logical(a$direction) && as.logical(a$rank)) == as.logical(a$screen))
 }
}
cat("Independent R check passed for all 10 model-start comparisons.\n")
