# Direct comparisons only. No extrapolation to any unmeasured peptide.
options(stringsAsFactors=FALSE,digits=12,scipen=10)
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(20261220)
save_csv <- function(x,tag) write.csv(x,file.path("tables",paste0(tag,".csv")),row.names=FALSE,na="")
booe <- read.csv("tables/published_2020.csv",check.names=FALSE)
imd <- read.csv("tables/imd_2018.csv",check.names=FALSE)
nm <- c("profile","endpoint","scaffold","variant",paste0("R",1:3),paste0("SE",1:3))
data <- rbind(booe[,nm],imd[,nm])
rownames(data) <- data$profile
obs <- as.matrix(data[,paste0("R",1:3)])
err <- as.matrix(data[,paste0("SE",1:3)])
colnames(err) <- colnames(obs)
# All directly paired AM(37-52) comparisons sharing the Q50W substitution are eligible.
pairs <- data.frame(
  family=c(rep("S48G_Q50W",7),"S48G_without_Q50W",rep("K46_on_Q50W",3),
           "CGRP_F37P","IMD_Y47F","IMD_Y47F"),
  before=c("B20_S1_03","B20_S1_08","B20_S1_05","B20_S1_09",
           "B20_S4_02","B20_S4_04","B20_S4_05","B20_S1_01",
           rep("B20_S3_13",3),"B20_S4_10","R0089","R0110"),
  after=c("B20_S1_13","B20_S1_14","B20_S1_15","B20_S1_16",
          "B20_S4_03","B20_S4_06","B20_S4_07","B20_S1_02",
          "B20_S3_14","B20_S3_15","B20_S3_16","B20_S4_11","R0098","R0116"),
  context=c(rep("same source table",4),"historical parent and shortened stimulation",
            "historical parent","contemporary 30 min",rep("same source table",4),
            "historical parent","same source table","same source table"))
pairs$endpoint <- data[pairs$before,"endpoint"]
pairs$scaffold <- data[pairs$before,"scaffold"]
pairs$background <- data[pairs$before,"variant"]
pairs$modified <- data[pairs$after,"variant"]
stopifnot(all(pairs$endpoint==data[pairs$after,"endpoint"]),all(pairs$scaffold==data[pairs$after,"scaffold"]))
# Confirm completeness and single substitution in the primary set.
clean <- function(v) paste(setdiff(strsplit(v,"/",fixed=TRUE)[[1]],"S48G"),collapse="/")
for (endpoint in unique(pairs$endpoint)) {
  sub <- booe[booe$endpoint==endpoint & booe$scaffold=="AM(37-52)" & booe$table!="S3",]
  eligible <- sub$variant[grepl("S48G",sub$variant) & grepl("Q50W",sub$variant)]
  comparable <- eligible[sapply(eligible,clean) %in% sub$variant]
  targets <- pairs[pairs$endpoint==endpoint & pairs$family=="S48G_Q50W",]
  stopifnot(setequal(comparable,targets$modified),all(sapply(targets$modified,clean)==targets$background))
}
# Intervals for linear functions use independent SEMs, plus small-sample and covariance sensitivity.
# For nonlinear outcomes the simultaneous rectangle is evaluated by exact monotonicity.
metrics <- function(x){
   a <- x[,1]
   b <- x[,2]
   c <- x[,3]
   cbind(R1=a,R2=b,R3=c,R2_minus_R1=b-a,R3_minus_R1=c-a,
         dual=pmin(b,c)-a,R3_margin=c-pmax(a,b))
}
direction <- rbind(c(1,0,0),c(0,1,0),c(0,0,1),c(-1,1,0),c(-1,0,1),c(-1,1,1),c(-1,-1,1))
m <- metrics(obs)
linear <- 1:5
z95 <- qnorm(.975)
t2 <- qt(.975,2)
nSim <- 100000L
models <- data.frame(model=c("independent","shared_receptor","shared_peptide","positive_both","opposing_receptors","opposing_peptides"),
                     rho_ramp=c(0,.50,0,.50,-.40,0),rho_pair=c(0,0,.50,.50,0,-.50))
E <- matrix(rnorm(6*nSim),nSim,6)
draws <- lapply(seq_len(nrow(models)),function(i){
   ramp <- matrix(models$rho_ramp[i],3,3)
   diag(ramp) <- 1
   pair <- matrix(models$rho_pair[i],2,2)
   diag(pair) <- 1
   E %*% chol(kronecker(pair,ramp))
})
deltas <- list()
intervals <- list()
for(i in seq_len(nrow(pairs))){
  p <- pairs[i,]
  before <- p$before
  after <- p$after
  delta <- m[after,]-m[before,]
  se <- c(sqrt((direction[linear,]^2)%*%(err[before,]^2+err[after,]^2)),NA,NA)
  bound <- c(abs(direction[linear,])%*%(err[before,]+err[after,]),NA,NA)
  envelope <- function(s) {
     z <- s*qnorm(1-.05/(2*6))
     vapply(1:7,function(j){
         d <- z*direction[j,]
         values <- metrics(rbind(obs[before,]-d*err[before,],obs[after,]+d*err[after,]))
         values[2,j]-values[1,j]
     },numeric(1))
  }
  deltas[[i]] <- data.frame(p[rep(1,7),],metric=names(delta),pre=m[before,],post=m[after,],change=delta,
                     fold_change=10^delta,independent_linear_se=se,normal_lower=delta-z95*se,
                     normal_upper=delta+z95*se,t2_lower=delta-t2*se,t2_upper=delta+t2*se,
                     arbitrary_covariance_normal_lower=delta-z95*bound,arbitrary_covariance_normal_upper=delta+z95*bound,
                     joint_normal_lower=envelope(-1),joint_normal_upper=envelope(1),row.names=NULL)
  for(k in seq_along(draws)){
     x <- sweep(sweep(draws[[k]],2,c(err[before,],err[after,]),"*"),2,c(obs[before,],obs[after,]),"+")
     comparison <- metrics(x[,4:6])-metrics(x[,1:3])
     summary <- t(apply(comparison,2,quantile,c(.025,.5,.975),names=FALSE))
     intervals[[length(intervals)+1L]] <- data.frame(before,after,models[k,][rep(1,7),],
                     metric=names(delta),q025=summary[,1],median=summary[,2],q975=summary[,3],
                     proportion_positive=colMeans(comparison>0),draws=nSim,row.names=NULL)
  }
}
d <- do.call(rbind,deltas)
s <- do.call(rbind,intervals)
d$independent_q025 <- s$q025[s$model=="independent"]
d$independent_q975 <- s$q975[s$model=="independent"]
save_csv(d,"direct_changes")
save_csv(s,"uncertainty_scenarios")
# On-Q50W effects can be compared across backgrounds. Interaction contrasts share the reference effect.
main <- subset(d,family=="S48G_Q50W")
loo <- list()
interaction <- list()
stats <- list()
for(endpoint in unique(main$endpoint)){
  for(metric in unique(main$metric)){
    x <- main[main$endpoint==endpoint & main$metric==metric,]
    y <- x$change
    stopifnot(x$background[1]=="Q50W",length(y)>=3L)
    residual <- y - (sum(y)-y)/(length(y)-1L)
    loo[[length(loo)+1L]] <- data.frame(endpoint,metric,held_background=x$background,
             observed_change=y,residual_vs_other_background_mean=residual,abs_error=abs(residual),abs_error_if_zero=abs(y))
    stats[[length(stats)+1L]] <- data.frame(endpoint,metric,n=length(y),positive=sum(y>1e-8),negative=sum(y< -1e-8),
             minimum=min(y),maximum=max(y),mean=mean(y),sd=sd(y),mae_other_background=mean(abs(residual)),
             mae_if_zero=mean(abs(y)),max_abs_error=max(abs(residual)))
    if(metric %in% colnames(m)[linear]){
       contrast <- y[-1]-y[1]
       se <- sqrt(x$independent_linear_se[-1]^2+x$independent_linear_se[1]^2)
       interaction[[length(interaction)+1L]] <- data.frame(endpoint,metric,background=x$background[-1],
            change_vs_Q50W=contrast,se=se,lower=contrast-z95*se,upper=contrast+z95*se,
            t2_lower=contrast-t2*se,t2_upper=contrast+t2*se,context=x$context[-1],reference=x$context[1])
    }
  }
}
save_csv(do.call(rbind,loo),"held_background_errors")
save_csv(do.call(rbind,stats),"transfer_summary")
save_csv(do.call(rbind,interaction),"effect_modification")
# Transfer summary by background, so three receptors never become three independent experiments.
pub <- unique(pairs)
for(metric in unique(d$metric)) pub[[paste0("gain_",metric)]] <- round(d[d$metric==metric,"change"],4)
for(key in c("pre","post","independent_q025","independent_q975"))
  pub[[paste0("dual_",key)]] <- round(d[d$metric=="dual",key],4)
save_csv(pub,"paired_profiles")
stopifnot(all(main$change[main$metric %in% c("R1","R2","R3")]>0))
print(pub[,c("family","background","endpoint","gain_R1","gain_R2","gain_R3","gain_dual","dual_independent_q025","dual_independent_q975")],row.names=FALSE)
