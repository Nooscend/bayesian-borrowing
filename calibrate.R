# Each design gets one cutoff, chosen before simulations. No realized drift input.
# Integrate over X on [-3,3], splitting at EB kinks. Composite Simpson rule.
nodes=function(n,k,method){
 b=c(-3,3)
 if(method=="EB") b=sort(c(b,c(-1,1)*sqrt(1/k+1/n)))
 do.call(rbind,lapply(seq_len(length(b)-1),function(i){
  N=2*ceiling((b[i+1]-b[i])*100)
  data.frame(x=seq(b[i],b[i+1],length.out=N+1),
    w=c(1,rep(c(4,2),N/2-1),4,1)*(b[i+1]-b[i])/N/3)
 }))
}
cal=function(nC,k,method,width){
 n=nC
 g=nodes(n,k,method);x=g$x
 boundary=function(q){
  if(method!="Mixture"){
   K=if(method=="EB") 1/pmax(1/k,x^2-1/n) else k
   return(x*n/(n+K)+qnorm(q)*sqrt(.025+1/(n+K)))
  }
  lo=x*0-10; hi=-lo
  for(i in 1:42){
   mid=(hi+lo)/2; j=posterior(x,mid,n,k,method)$p<q
   lo[j]=mid[j];hi[!j]=mid[!j]
  }
  (lo+hi)/2
 }
 rate=function(d,h,e=0)sum(g$w*dnorm(x,d,1/sqrt(n))*pnorm(d+e,h,1/sqrt(40)))
 worst=function(q){
  h=boundary(q)
  f=function(d)rate(d,h)
  ds=seq(-width,width,.01);v=vapply(ds,f,0.0)
  ids=which(diff(sign(diff(v)))<0)+1
  cand=c(-width,width,sapply(ids,function(j)optimize(f,ds[c(j-1,j+1)],maximum=TRUE,tol=1e-9)$maximum))
  cand=unlist(cand);a=vapply(cand,f,0.0); c(max(a),cand[which.max(a)])
 }
 q=uniroot(function(q)worst(q)[1]-.025,c(.9,.9999999),tol=1e-11)$root
 wm=worst(q);h=boundary(q)
 stopifnot(abs(wm[1]-.025)<1e-8)
 data.frame(nC=n,k=k,method=method,width=width,cutoff=q,worst_d=wm[2],max_rate=wm[1],
            raw_max=worst(.975)[1])
}
des=unique(subset(r,k>0,select=c(nC,k,method)))
des=merge(des,data.frame(width=(1:5)/10),by=NULL)
map=function(i,f)parallel::mclapply(i,f,mc.cores=if(.Platform$OS.type=="windows") 1L else 4L,mc.set.seed=FALSE)
D=do.call(rbind,map(seq_len(nrow(des)),function(i)do.call(cal,as.list(des[i,]))))
write.csv(D,"thresholds.csv",row.names=FALSE)
# Separate random stream for calibrated trials. Fixed credible intervals unchanged.
set.seed(20261223); C=rnorm(B);T=rnorm(B)/sqrt(40)
sim=function(nC,k,method,width,cutoff,worst_d,max_rate,raw_max){
 n=nC;g=nodes(n,k,method);x=g$x
 lo=x*0-10;hi=-lo
 for(i in 1:42){
  m=(hi+lo)/2; a=posterior(x,m,n,k,method)$p<cutoff
  lo[a]=m[a];hi[!a]=m[!a]
 }
 do.call(rbind,lapply((-5:5)/10,function(d){
  prob=function(e)sum(g$w*dnorm(x,d,1/sqrt(n))*pnorm(d+e,(lo+hi)/2,1/sqrt(40)))
  exact=c(prob(0),prob(.6))
  mc=sapply(c(0,.6),function(e)mean(posterior(d+C/sqrt(n),d+T+e,n,k,method)$p>=cutoff))
  se=sqrt(exact*(1-exact)/B)
  data.frame(nC=n,k=k,method=method,width=width,drift=d,cutoff=cutoff,type1=mc[1],power=mc[2],
  ref_type1=exact[1],ref_power=exact[2],mcse_type1=se[1],mcse_power=se[2],maxZ=max(abs(mc-exact)/se))
 }))
}
A=do.call(rbind,map(seq_len(nrow(D)),function(i)do.call(sim,as.list(D[i,]))))
write.csv(A,"calibrated.csv",row.names=FALSE)
print(max(A$maxZ))
stopifnot(nrow(A)==2640,max(A$maxZ)<5)
