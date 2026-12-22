# Closed-form checks for the article's fixed borrowing example.
s=sqrt(.05);u=sqrt(.025+25/40^2);w=15/40;z=qnorm(.975)
p65=pnorm(.6/sqrt(.065)-z)
cross=function(target,delta=0)(u*qnorm(target)+z*s-delta)/w
h=.3*w+z*u
metrics=c(d_at_025=cross(.025),d_at_05=cross(.05),d_power_equal=cross(p65,.6),
  fixed_cutoff=pnorm(h/s),raw_power_zero=pnorm((.6-z*s)/u),power65=p65,
  power80=pnorm(.6/s-z),cal_power_zero=pnorm((.6-h)/u),gain_pp=100*(pnorm((.6-h)/u)-p65))
write.csv(data.frame(metric=names(metrics),value=unname(metrics)),"crossings.csv",row.names=FALSE)
a=subset(read.csv("calibrated.csv"),width==.3)
b=subset(a,nC==25 & k==15 & drift %in% c(-.3,0,.3))
stopifnot(max(abs(b$cutoff[b$method=="Fixed"]-pnorm(h/s)))<1e-8)
write.csv(b,"article_table.csv",row.names=FALSE)
