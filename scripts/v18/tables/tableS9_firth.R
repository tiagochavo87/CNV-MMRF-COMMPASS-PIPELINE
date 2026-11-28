# tableS9_firth.R
# Supplementary Table S9: Firth-penalized Cox models for biallelic CDKN2C (few events) and a cox.zph check of the
# full model with 1q gain.
# Input:   model_data_907b.tsv in the working directory (from tableS9_ph_rmst.py; patient-level, not distributed)
# Output:  printed estimates (HR, 95% CI, p) and proportional-hazards test
# Requires the R packages coxphf and survival (a local library folder Rlib/ is searched first).
# Usage:   Rscript tableS9_firth.R
.libPaths(c("Rlib",.libPaths())); library(coxphf); library(survival)
d<-read.delim("model_data_907b.tsv")
f1<-coxphf(Surv(t,event)~CDKN2C_bi,data=d); print(cbind(HR=exp(coef(f1)),lo=f1$ci.lower,hi=f1$ci.upper,p=f1$prob))
dd<-d[!is.na(d$iss),]; f2<-coxphf(Surv(t,event)~CDKN2C_bi+iss+age+male,data=dd); print(cbind(HR=exp(coef(f2)),lo=f2$ci.lower,hi=f2$ci.upper,p=f2$prob))
m<-coxph(Surv(t,event)~bp_high+iss+hrd+age+male+gain1q,data=dd); print(cox.zph(m))
