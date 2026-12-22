# Run with Rscript run.R in a writable directory. Base R only.
set.seed(20261222)
B=100000L
z=qnorm(.975)
# Fontana & Held v1 Table 1, SC and DC (DC clinical threshold dominates)
n0=2*88^2*c(((qnorm(.95)+qnorm(.8))/60)^2,(qnorm(.8)/10)^2)
tab=data.frame(rule=c("SC","DC"),nT=n0,nC=n0-20,total=2*n0-20)
print(tab)
stopifnot(all(round(tab$total,1)==c(33.2,199.4)))
write.csv(tab,"table1.csv",row.names=FALSE)
# Our standardized model. Positive drift = contemporary control better.
# x = concurrent control mean. Returns posterior P(effect > truth)
# for observed treatment mean minus truth = y, and posterior mean error.
posterior=function(x,y,n,k,method){
 if(method=="EB") k=1/pmax(1/k,x^2-1/n) # plug-in marginal ML, capped
 m=x*n/(n+k)
 p=pnorm((y-m)/sqrt(1/40+1/(n+k)))
 if(method=="Mixture"){
  # normal MAP approximation plus 20% unit-information prior
  a=.8*dnorm(x,0,sqrt(1/k+1/n))
  w=a/(a+.2*dnorm(x,0,sqrt(1+1/n)))
  b=x*n/(n+1)
  p=w*p+(1-w)*pnorm((y-b)/sqrt(1/40+1/(n+1)))
  m=w*m+(1-w)*b
 }
 list(p=p,error=y-m)
}
# Independent deterministic check: integrate over control noise,
# solving mixture cutoffs by bisection on the treatment mean.
ref=function(n,k,d,method){
 if(method %in% c("None","Fixed")){
  s=sqrt(1/40+1/(n+k)); u=sqrt(1/40+n/(n+k)^2); b=d*k/(n+k)
  return(c(pnorm((b-z*s)/u),pnorm((.6+b-z*s)/u),
           pnorm((z*s-b)/u)-pnorm((-z*s-b)/u)))
 }
 g=seq(-8,8,by=.005); x=d+g/sqrt(n)
 a=if(method=="EB") ifelse(x*x>1/n+1/k,1/(x*x-1/n),k) else k
 m=x/(1+a/n); s=sqrt(.025+1/(n+a))
 cut=function(sign){
  if(method=="EB") return(m+sign*z*s)
  odds=4*sqrt((1+1/n)/(1/k+1/n))*exp(-.5*x*x*(1/(1/k+1/n)-1/(1+1/n)))
  lo=rep(-10,length(g)); hi=-lo
  for(i in 1:36){
   t=(hi+lo)/2
   f=(odds*pnorm(t,m,s)+pnorm(t,x/(1+1/n),sqrt(.025+1/(n+1))))/(1+odds)
   j=f<pnorm(sign*z);lo[j]=t[j];hi[!j]=t[!j]
  }
  (lo+hi)/2
 }
 high=cut(1);low=cut(-1)
 avg=function(t)sum(dnorm(g)*.005*pnorm(t*sqrt(40)))
 c(avg(d-high),avg(d+.6-high),avg(d-low)-avg(d-high))
}
# Common random numbers across scenarios, independent arms.
C=rnorm(B); T=rnorm(B)/sqrt(40)
run=function(n,k,d,method){
 x=d+C/sqrt(n); y=d+T
 out=posterior(x,y,n,k,method)
 obs=c(mean(out$p>=.975),mean(posterior(x,y+.6,n,k,method)$p>=.975),
       mean(out$p>=.025 & out$p<=.975))
 exact=ref(n,k,d,method)
 se=sqrt(exact*(1-exact)/B)
 e=out$error
 data.frame(nT=40,nC=n,k=k,drift=d,method=method,type1=obs[1],power=obs[2],
 coverage=obs[3],bias=mean(e),rmse=sqrt(mean(e^2)),mcse_bias=sd(e)/sqrt(B),
 mcse_rmse=sd(e^2)/(2*sqrt(B*mean(e^2))),ref_type1=exact[1],ref_power=exact[2],
 ref_coverage=exact[3],mcse_type1=se[1],mcse_power=se[2],mcse_coverage=se[3],
 maxZ=max(abs(obs-exact)/se))
}
grid=expand.grid(n=c(40,30,25,20),k=c(0,5,10,15,20),d=(-5:5)/10,
 method=c("None","Fixed","Mixture","EB"),stringsAsFactors=FALSE)
grid=subset(grid,(k==0)==(method=="None"))
r=do.call(rbind,lapply(seq_len(nrow(grid)),function(i)do.call(run,as.list(grid[i,]))))
write.csv(r,"results.csv",row.names=FALSE)
print(max(r$maxZ))
stopifnot(nrow(r)==572,max(r$maxZ)<5)
# Matched design prior, current control drawn anew for each replicate
D=rnorm(B,sd=1/sqrt(15))
P=function(delta) mean(posterior(D+C/5,D+T+delta,25,15,"Fixed")$p>=.975)
aligned=data.frame(effect=c(0,.6),MC=c(P(0),P(.6)),exact=pnorm(c(0,.6)/sqrt(.05)-z))
print(aligned);stopifnot(max(abs(aligned$MC-aligned$exact))<.005)
write.csv(aligned,"aligned.csv",row.names=FALSE)
capture.output(sessionInfo(),file="session.txt")
source("validate.R")
source("calibrate.R")
source("figures.R")
source("key_results.R")
source("sensitivity.R")
