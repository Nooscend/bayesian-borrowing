# The zero-drift power crossover concerns range half-width, not realized drift.
if (!file.exists("calibrated.csv")) stop("Run run.R (or calibrate.R after results.csv exists) first.")
source("model.R")
p65=pnorm(.6/sqrt(.065)-qnorm(.975))
S=subset(read.csv("calibrated.csv"),nC==25 & k==15 & drift==0)
S$gain_pp=100*(S$ref_power-p65)
write.csv(S,"sensitivity.csv",row.names=FALSE)
# Solve for cutoff giving randomized-only power; find first positive drift
# where the null rejection probability hits .025. Check the full interval.
breakpoint=function(method){
 g=nodes(25,15,method);x=g$x
 h=function(q){
  lo=x*0-8;hi=-lo
  for(j in 1:44){
   m=(lo+hi)/2;ok=posterior(x,m,25,15,method)$p<q
   lo[ok]=m[ok];hi[!ok]=m[!ok]
  }
  (lo+hi)/2
 }
 prob=function(t,d,e)sum(g$w*dnorm(x,d,.2)*pnorm(d+e,t,1/sqrt(40)))
 q=uniroot(function(q)prob(h(q),0,.6)-p65,c(.95,.9999),tol=1e-12)$root
 t=h(q); f=function(d)prob(t,d,0)-.025
 w=uniroot(f,c(.3,.4),tol=1e-11)$root
 stopifnot(max(vapply(seq(-w,w,length.out=1501),f,0.0))<1e-8)
 data.frame(method=method,nC=25,k=15,width=w,cutoff=q,power=prob(t,0,.6))
}
br=do.call(rbind,lapply(c("Fixed","Mixture","EB"),breakpoint))
print(br,digits=8)
write.csv(br,"breakpoints.csv",row.names=FALSE)
