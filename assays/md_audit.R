# Independent checks from exported coordinates and energies. No inference from frames.
options(warn=2,stringsAsFactors=FALSE)
read<-function(n) read.csv(file.path("results",paste0(n,".csv")),check.names=FALSE)
z<-read("pilot_frames")
e<-read("mdscore_components")
cc<-read("comparison_checks")
qc<-read("pilot_qc")
id<-read("pilot_identity")
source_plan<-read.csv("inputs/design.csv")
stopifnot(nrow(cc)==144, nrow(z)==3636, nrow(e)==280, nrow(qc)==36,
          identical(source_plan,id[,names(source_plan)]),identical(qc$job,id$job),
          all(table(z$job)==101),all(table(e$job)==10),
          all(abs(e$nonbonded+e$solvation+e$favorability)<1e-8))
for(job in qc$job){
 p<-z[z$job==job,]
 stopifnot(length(p$time_ps)==101L,all(abs(p$time_ps-(0:100))<1e-6))
 for(v in c("Temperature","Pressure","Density","Potential")){
  stopifnot(abs(mean(p[[v]][-1])-qc[qc$job==job,paste0(v,"_mean")])<1e-7)
 }
}
z<-subset(z,time_ps>0&r!=0)
z$distance<-pmax(z$amide_T122,z$carbonyl_T122)
stopifnot(!anyNA(z$distance), all(z$distance>2.4),
          all(z$both_3.0==(z$distance<=3)),all(z$both_3.5==(z$distance<=3.5)),
          all(z$both_4.0==(z$distance<=4)))
measure<-function(g,c,root=c$parent){
 variant<-if(g)base::sub("Q50W","S48G_Q50W",root) else root
 sub<-function(x,t)x[x$seq==variant & x$b==c$b & t>=c$begin & t<=c$end,]
 p<-sub(z,z$time_ps)
 r<-c(1,if(c$RAMP2_106=="Leu")2 else 4,3)
 vec<-switch(c$metric,
  "endpoint_kJmol"={f<-sub(e,e$ps); tapply(-f$nonbonded-f$solvation,f$r,mean)},
  "CLR_fitted_peptide_CA"=tapply(-p$CLR_fitted_peptide_CA,p$r,median),
  "residue_contact_recall"=tapply(p$residue_contact_recall,p$r,median),
  tapply(p$distance<=as.numeric(substr(c$metric,6,8)),p$r,mean))
 unname(vec[as.character(r)])
}
for(i in seq_len(nrow(cc))){
 row<-cc[i,]
 v<-measure(TRUE,row)-measure(FALSE,row)
 a<-c(v,v[-1]-v[1])
 stopifnot(max(abs(a-as.numeric(row[c("dR1","dR2","dR3","dR2_minus_dR1","dR3_minus_dR1")])))<1e-8)
 if(row$RAMP2_106=="Arg")stopifnot(sum(v>0)==row$control_correct_receptors,sum(a[4:5]*c(1,-1)>0)==row$control_correct_preferences)
}
# Exploratory threshold sweep. All cut points use the same frames.
g<-z[grepl("S48G",z$seq),]
u<-z[!grepl("S48G",z$seq),]
g$parent<-sub("S48G_","",g$seq)
a<-merge(g[,c("b","r","parent","time_ps","distance")],u[,c("b","r","seq","time_ps","distance")],
         by.x=c("b","r","parent","time_ps"),by.y=c("b","r","seq","time_ps"),suffixes=c("_changed","_parent"))
stopifnot(nrow(a)==1400)
sweep_one<-function(t){
 score<-as.numeric(a$distance_changed<=t)-as.numeric(a$distance_parent<=t)
 out<-aggregate(score,by=a[,c("b","parent","r")],FUN=sum)
 names(out)[4]<-"change_percentage_points"
 out$angstrom<-t
 out
}
s<-do.call(rbind,lapply((300:400)/100,sweep_one))
both<-merge(subset(s,b==0),subset(s,b==1),by=c("parent","r","angstrom"),suffixes=c("_0","_1"))
both$joint_gain<-with(both,change_percentage_points_0>0 & change_percentage_points_1>0)
both$joint_loss<-with(both,change_percentage_points_0<0 & change_percentage_points_1<0)
both$opposite<-with(both,change_percentage_points_0*change_percentage_points_1<0)
both$tied<-with(both,change_percentage_points_0*change_percentage_points_1==0)
stopifnot(nrow(both)==707,all(rowSums(both[,c("joint_gain","joint_loss","opposite","tied")])==1))
n<-aggregate(cbind(joint_gain,joint_loss,opposite,tied)~parent+r,both,sum)
write.csv(both,"results/comparison_thresholds.csv",row.names=FALSE)
write.csv(n,"results/comparison_threshold_counts.csv",row.names=FALSE)
print(n)
cat("R verified",nrow(cc),"changes and paired receptor contrasts, with no frame-level statistical tests.\n")
