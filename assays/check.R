# Independent read of individual archived frames, never running a simulation.
# Recalculate nonbonded and solvation changes separately to expose cancellation.
options(warn=2,stringsAsFactors=FALSE)
load_result <- function(k) read.csv(file.path('../../results',paste0(k,'.csv')),check.names=FALSE)
fr <- subset(load_result('pilot_frames'), stage=='md' & time_ps>0 & time_ps<=100)
sc <- subset(load_result('mdscore_components'),stage=='md')
prior <- subset(load_result('comparison_checks'),begin==1 & end==100 & RAMP2_106=='Arg')
p <- subset(load_result('scaffold_primary'),assay=='membrane_pKi' & ligand_reference=='AM Q50W' & ligand_AM=='AM D39R/Q50W')
signs <- read.csv('directions.csv')
tot <- read.csv('counts.csv')
stopifnot(nrow(signs)==120,nrow(tot)==12,nrow(prior)==12)
# Difference of the three run contrasts from Babin, averaged after taking each contrast.
fields <- c('R1','R2','R3','R2-R1','R3-R1')
contr <- rbind(diag(3),c(-1,1,0),c(-1,0,1))
runs <- as.matrix(p[match(fields[1:3],p$metric),c('run1','run2','run3')])
stopifnot(all(contr%*%runs>0))
# Paired Q50W and S48G/Q50W in Table S1 of Booe et al. (2020) ECD assay.
# Independently entered means verify the signs in frozen legacy_calibration.csv.
reference <- list(D39R=rowMeans(contr%*%runs),S48G=c(contr%*%(c(6.62,8.10,7.86)-c(5.77,6.97,7.11))))
per_run <- function(rid,variant,i) {
 f <- subset(fr,r==rid & seq==variant & b==i)
 m <- subset(sc,r==rid & seq==variant & b==i)
 stopifnot(identical(sort(f$time_ps),as.numeric(1:100)) || all(sort(f$time_ps)==1:100),
           nrow(f)==100,nrow(m)==10,all(sort(m$ps)==10*(1:10)),
           length(unique(c(f$job,m$job)))==1,max(abs(m$bonded_residual))<1e-5)
 di <- pmax(f$amide_T122,f$carbonyl_T122)
 c('endpoint_kJmol'=-mean(m$nonbonded+m$solvation),
   'both_3.0'=mean(di<=3),'both_3.5'=mean(di<=3.5),'both_4.0'=mean(di<=4),
   residue_contact_recall=median(f$residue_contact_recall),
   CLR_fitted_peptide_CA=median(f$CLR_fitted_peptide_CA),
   favorable_nonbonded=-mean(m$nonbonded),favorable_solvation=-mean(m$solvation))
}
err <- numeric()
pieces <- list()
for (v in names(reference)) for (i in 0:1) {
 codes <- if(v=='D39R')c(1,2,3) else c(1,4,3)
 before <- sapply(codes,per_run,variant='Q50W',i=i)
 after <- sapply(codes,per_run,variant=paste0(v,'_Q50W'),i=i)
 change <- (after-before)%*%t(contr)
 change['CLR_fitted_peptide_CA',] <- -change['CLR_fitted_peptide_CA',]
 pieces[[length(pieces)+1L]] <- data.frame(substitution=v,b=i,contrast=fields,
    delta_favorable_nonbonded_kJmol=change['favorable_nonbonded',],
    delta_favorable_solvation_kJmol=change['favorable_solvation',],
    delta_endpoint_kJmol=change['endpoint_kJmol',])
 for(k in rownames(change)[1:6]) {
   rows <- subset(signs,substitution==v & b==i & metric==k)
   rows <- rows[match(fields,rows$contrast),]
   delta <- change[k,]
   correct <- as.integer(abs(delta)>=1e-9 & sign(delta)==sign(reference[[v]]))
   err <- c(err,abs(delta-rows$oriented_change),abs(reference[[v]]-rows$measured_delta_pKi),
            abs(c(contr%*%before[k,])-rows$original),abs(c(contr%*%after[k,])-rows$modified))
   stopifnot(all(correct==rows$match))
   if(v=='S48G') {
     old <- subset(prior,b==i & metric==k)
     err <- c(err,abs(delta-as.numeric(old[1,c('dR1','dR2','dR3','dR2_minus_dR1','dR3_minus_dR1')])))
   }
   target <- subset(tot,substitution==v & metric==k)
   stopifnot(nrow(target)==1,sum(correct[1:3])==target[[paste0('b',i,'_receptors_of3')]],
             sum(correct[4:5])==target[[paste0('b',i,'_margins_of2')]])
 }
}
stopifnot(max(err)<1e-9,all(tot$receptors_of6==tot$b0_receptors_of3+tot$b1_receptors_of3),
          all(tot$margins_of4==tot$b0_margins_of2+tot$b1_margins_of2))
all_parts <- do.call(rbind,pieces)
stopifnot(max(abs(with(all_parts,delta_favorable_nonbonded_kJmol+delta_favorable_solvation_kJmol-delta_endpoint_kJmol)))<1e-9)
write.csv(all_parts,'components.csv',row.names=FALSE)
cat('R and Python reproduced all 120 directional comparisons. Maximum absolute cross-check error',max(err),'\n')
