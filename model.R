# Shared constants and posterior/quadrature helpers for the R analysis.
# Source this file from the project root; it does not run or generate simulations.
B=100000L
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
