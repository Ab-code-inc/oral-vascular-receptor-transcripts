# Matched within-run comparisons with the nearest assayed relatives. The two
# project hypotheses were NOT assayed. Do not treat the reference contrast
# as a comparison of their modelled analogues.
options(warn=2,stringsAsFactors=FALSE,digits=14)
d<-read.csv("pharmacology/tables/run_contrasts.csv")
s<-read.csv("../results/raw/S5_comparison.csv")
h<-subset(d,subtract_parent==""&metric%in%c("R1","R2","R3","dual","R2_minus_R1","R3_minus_R1"))
a<-subset(h,ligand=="AM D39R/Q50W")
b<-subset(h,ligand!="AM D39R/Q50W")
keys<-c("assay","scale","shared","hill_model","original_shape","metric")
m<-merge(a,b,by=keys,suffixes=c("_AM","_reference"))
z<-as.matrix(m[paste0("run",1:3,"_AM")])-as.matrix(m[paste0("run",1:3,"_reference")])
r<-cbind(m[c(keys,"ligand_AM","ligand_reference")],data.frame(run1=z[,1],run2=z[,2],run3=z[,3],
                 mean_log=rowMeans(z),se=apply(z,1,sd)/sqrt(3),loo_min=apply(z,1,function(x)(sum(x)-max(x))/2),
                 any_unbracketed=m$outside_count_AM>0|m$outside_count_reference>0,
                 any_boundary=m$boundary_count_AM>0|m$boundary_count_reference>0,
                 start_disagreement=m$start_sensitivity_count_AM>0|m$start_sensitivity_count_reference>0))
r$lower_log<-r$mean_log-qt(.975,2)*r$se
r$upper_log<-r$mean_log+qt(.975,2)*r$se
r$geometric_fold<-10^r$mean_log
r$stable<-!r$any_unbracketed&!r$any_boundary&!r$start_disagreement
primary<-subset(r,original_shape=="True"&scale==assay)
stopifnot(nrow(primary)==36,!anyDuplicated(primary[c("assay","ligand_reference","metric")]))
write.csv(r,"results/scaffold_models.csv",row.names=FALSE,na="")
write.csv(primary,"results/scaffold_primary.csv",row.names=FALSE,na="")
all<-do.call(rbind,lapply(split(s,list(s$endpoint,s$ligand)),function(g){
 g<-g[order(g$ramp),]; stopifnot(identical(g$ramp,1:3))
 data.frame(assay=g$endpoint[1],ligand=g$ligand[1],R1_nM=g$refit_nM[1],R2_nM=g$refit_nM[2],R3_nM=g$refit_nM[3],
      R1_over_R2=g$refit_nM[1]/g$refit_nM[2],R1_over_R3=g$refit_nM[1]/g$refit_nM[3],
      R1_over_weaker_AM=g$refit_nM[1]/max(g$refit_nM[2:3]),unbracketed=sum(g$IC50_above_max_count))}))
write.csv(all,"results/scaffold_concentrations.csv",row.names=FALSE,na="")
print(subset(primary,metric=="dual",select=c(assay,ligand_reference,mean_log,lower_log,upper_log,geometric_fold,stable)))
print(subset(all,ligand%in%c("AM D39R/Q50W","AM2/IMD H45W")))
raw<-subset(r,scale=="pIC50"&metric=="dual")
checks<-do.call(rbind,lapply(split(raw,list(raw$assay,raw$ligand_reference)),function(g){
  good<-g[g$stable,];stopifnot(nrow(g)==12)
  data.frame(assay=g$assay[1],reference=g$ligand_reference[1],n_stable=nrow(good),
    positive_stable=sum(good$mean_log>0),min_positive_runs_stable=if(nrow(good))min(rowSums(good[c("run1","run2","run3")]>0)) else NA,
    positive_all=sum(g$mean_log>0),min_all=min(g$mean_log),max_all=max(g$mean_log))}))
write.csv(checks,"results/scaffold_sensitivity.csv",row.names=FALSE,na="")
print(checks)
