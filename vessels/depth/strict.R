#!/usr/bin/env Rscript
# Independent paired vascular sensitivity analysis. Base R only.
# From the script directory use Rscript --vanilla strict.R [validation_directory]
# No reassignment, cell-level inference or imputation of missing markers.
options(stringsAsFactors=FALSE, warn=2, scipen=99)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
root <- args[[1L]]
input <- function(...) file.path(root,...)
design <- read.csv(input("oral","tables","01_design.csv"),check.names=FALSE)
stopifnot(nrow(design)==29L, !anyDuplicated(design$code),sum(design$condition=="control")==16L)
classes <- c("Endothelial","Mural")
markers_m <- c("ACTA2","MYH11","CNN1","TAGLN","KCNJ8","ABCC9")
markers_e <- c("PECAM1","CDH5","CLDN5")
genes <- c("CALCRL","RAMP1","RAMP2","RAMP3",markers_m,markers_e)
meta <- c("cohort","code","condition","cell_class","unit_type")
get_cells <- function(filename, depth_name, tissue) {
  hdr <- names(read.csv(filename,nrows=0,check.names=FALSE))
  use <- c(meta,depth_name,genes)
  stopifnot(all(use %in% hdr),!anyDuplicated(hdr))
  types <- ifelse(hdr %in% meta,"character",ifelse(hdr %in% use,"numeric","NULL"))
  z <- read.csv(filename,check.names=FALSE,colClasses=types)[use]
  z <- z[z$cell_class %in% classes & z$unit_type=="donor",]
  if(tissue=="Gingiva") {
    z <- z[z$code %in% design$code,]
    ix <- match(z$code,design$code)
    stopifnot(all(z$condition==design$condition[ix]),all(z$cohort==design$cohort[ix]))
    tab <- table(factor(z$code,levels=design$code),z$cell_class)
    for(k in classes)stopifnot(all(tab[,k]==design[[k]]))
  } else z <- z[z$condition=="healthy",]
  names(z)[names(z)==depth_name] <- "depth"
  v <- as.matrix(z[c("depth",genes)])
  stopifnot(!anyNA(z),all(is.finite(v)),all(v>=0),all(v==round(v)),all(z$depth>=rowSums(z[genes])))
  z$tissue <- tissue
  z
}
gingiva <- get_cells(input("oral","inputs","linked.csv.gz"),"raw_depth","Gingiva")
pulp <- do.call(rbind,lapply(c("GSE164157","GSE224676","GSE274562"),function(id){
  old <- get_cells(input("pulp","inputs",paste0(id,".csv.gz")),"total_counts","Healthy pulp")
  recovered <- get_cells(paste0(id,".csv.gz"),"total_counts","Healthy pulp")
  rownames(old) <- rownames(recovered) <- NULL
  stopifnot(identical(old[meta],recovered[meta]),identical(old[genes[1:4]],recovered[genes[1:4]]),
            all(recovered$depth>=old$depth),all(colSums(recovered[genes])>0))
  recovered$deposited_depth <- recovered$depth
  recovered$depth <- old$depth
  recovered
}))
dis <- read.csv(input("oral","inputs","discordance.csv"))
dis <- dis[dis$series %in% gingiva$cohort & dis$gene %in% genes,]
stopifnot(nrow(dis)==length(unique(gingiva$cohort))*length(genes),all(dis$discordant==0),all(table(dis$series,dis$gene)==1))
gingiva$deposited_depth <- gingiva$depth
for(z in split(gingiva,gingiva$cohort)) stopifnot(all(colSums(z[genes])>0))
write.csv(dis,"gingival_audit.csv",row.names=FALSE)
x <- rbind(gingiva,pulp)
for(deposit in c(FALSE,TRUE)){
suffix <- if(deposit) "_deposited" else ""
if(deposit)x$depth <- x$deposited_depth
stopifnot(length(unique(gingiva$code))==29, length(unique(pulp$code))==11, length(unique(x$code))==40)
x$keep <- ifelse(x$cell_class=="Endothelial",rowSums(x[markers_m])==0,rowSums(x[markers_e])==0)
x$union <- x$RAMP2+x$RAMP3
x$r1 <- as.numeric(x$CALCRL>0 & x$RAMP1>0)
x$r23 <- as.numeric(x$CALCRL>0 & x$union>0)
# Q(v) = choose(N-v,1000)/choose(N,1000). Failure events are evaluated only
# on depth-eligible cells with both inputs nonzero. Other joint events are exactly zero.
expected_pair <- function(n,a,b,m=1000L){
  y <- rep(NA_real_,length(n))
  y[n>=m] <- 0
  ii <- n>=m & a>0 & b>0
  n <- n[ii];a <- a[ii];b <- b[ii]
  denom <- lchoose(n,m)
  Q <- function(v){
    out <- exp(lchoose(n-v,m)-denom)
    stopifnot(max(abs(out-dhyper(0,v,n-v,m)))<1e-8)
    out
  }
  p <- 1-Q(a)-Q(b)+Q(a+b)
  stopifnot(all(p>=-1e-8 & p<=1+1e-8),all(p[n==m]==1))
  y[ii] <- pmax(0,pmin(1,p))
  y
}
x$thin1 <- expected_pair(x$depth,x$CALCRL,x$RAMP1)
x$thin23 <- expected_pair(x$depth,x$CALCRL,x$union)
paired <- list()
for(z in split(x,x$code)){
  stopifnot(length(unique(z$cohort))==1,length(unique(z$condition))==1)
  for(strict in c(FALSE,TRUE))for(thin in c(FALSE,TRUE)){
    a <- z[(!strict|z$keep)&(!thin|z$depth>=1000),]
    e <- a[a$cell_class=="Endothelial",]; m <- a[a$cell_class=="Mural",]
    eligible <- min(nrow(e),nrow(m))>=20
    pct <- function(dat,k)if(eligible)100*mean(dat[[k]]) else NA_real_
    r1 <- if(thin)"thin1" else "r1"
    r23 <- if(thin)"thin23" else "r23"
    paired[[length(paired)+1L]] <- data.frame(
      tissue=z$tissue[1],cohort=z$cohort[1],code=z$code[1],condition=z$condition[1],
      assignment=if(strict)"exclude_opposite" else "original",
      depth=if(thin)"expected_1000" else "raw",
      n_ec=nrow(e),n_mural=nrow(m),eligible=eligible,
      ec_R1_pct=pct(e,r1),mural_R1_pct=pct(m,r1),R1_mural_minus_ec_pp=pct(m,r1)-pct(e,r1),
      ec_R23_pct=pct(e,r23),mural_R23_pct=pct(m,r23),R23_ec_minus_mural_pp=pct(e,r23)-pct(m,r23))
  }
}
paired <- do.call(rbind,paired)
stopifnot(nrow(paired)==160,!anyDuplicated(paired[c("code","assignment","depth")]))
groups <- list(Gingiva=paired$tissue=="Gingiva",Gingival_controls=paired$condition=="control",
               Healthy_pulp=paired$tissue=="Healthy pulp")
stats <- list()
for(group in names(groups))for(ass in c("original","exclude_opposite"))for(dep in c("raw","expected_1000")){
  v <- paired[groups[[group]]&paired$assignment==ass&paired$depth==dep,]
  d <- v[v$eligible,]
  for(outcome in c("R1_mural_minus_ec_pp","R23_ec_minus_mural_pp")){
    a <- d[[outcome]]
    stopifnot(all(is.finite(a)),length(a)>0)
    stats[[length(stats)+1L]] <- data.frame(group=group,assignment=ass,depth=dep,endpoint=outcome,
      n=length(a),excluded=nrow(v)-length(a),higher=sum(a>1e-8),tied=sum(abs(a)<=1e-8),lower=sum(a< -1e-8),
      median_pp=median(a),q25_pp=unname(quantile(a,.25)),q75_pp=unname(quantile(a,.75)),
      ec_cells=sum(d$n_ec),mural_cells=sum(d$n_mural))
  }
}
results <- do.call(rbind,stats)
stopifnot(all(results$n==results$higher+results$tied+results$lower))
write.csv(paired,paste0("paired",suffix,".csv"),row.names=FALSE,na="")
write.csv(results,paste0("summary",suffix,".csv"),row.names=FALSE,na="")
print(results[,c("group","assignment","depth","endpoint","n","higher","tied","lower","median_pp")],row.names=FALSE)
print(paired[!paired$eligible,c("tissue","cohort","condition","assignment","depth","n_ec","n_mural")],row.names=FALSE)
cat("Deposited depth check",deposit,"\n")
}
sessionInfo()
