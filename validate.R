# Independent integration of posterior mean error over the control sampling law.
if (!file.exists("results.csv")) stop("Run run.R first to generate results.csv.")
r=read.csv("results.csv")
mom=function(n,k,d,method){
 g=seq(-9,9,.002); w=dnorm(g)*.002
 x=d+g/sqrt(n)
 shrink=k/(n+k)
 if(method=="EB") shrink=pmin(shrink,1/(n*x*x))
 if(method=="Mixture"){
  ratio=4*dnorm(x,sd=sqrt(1/k+1/n))/dnorm(x,sd=sqrt(1+1/n))
  shrink=(ratio*shrink+1/(n+1))/(ratio+1)
 }
 e=d-x+x*shrink
 c(sum(w*e),sqrt(1/40+sum(w*e^2)))
}
v=t(mapply(mom,r$nC,r$k,r$drift,r$method))
z_scores=cbind((r$bias-v[,1])/r$mcse_bias,(r$rmse-v[,2])/r$mcse_rmse)
out=data.frame(row=seq_len(nrow(r)),ref_bias=v[,1],ref_rmse=v[,2],Z_bias=z_scores[,1],Z_rmse=z_scores[,2])
write.csv(out,"moments.csv",row.names=FALSE)
print(apply(abs(z_scores),2,max))
stopifnot(max(abs(z_scores))<5)
