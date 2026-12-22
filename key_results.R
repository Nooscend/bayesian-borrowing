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

# Supplemental allocation comparison. Keep this separate from article tables.
# Under fixed borrowing (40 treated, 25 concurrent controls, k=15), with
# calibration over [-width,width] and actual drift zero, power equals
# Phi((delta - w*width)/u - z). Equate it with randomized-only power at the
# specified allocation to obtain the crossover calibration half-width.
alloc=data.frame(comparison=c("Same concurrent allocation","Balanced 65 randomized","Balanced 80 randomized","Balanced 88 randomized"),
 nT=c(40,33,40,44),nC=c(25,32,40,44),stringsAsFactors=FALSE)
s_bal=sqrt(1/alloc$nT+1/alloc$nC)
alloc$randomized_power=pnorm(.6/s_bal-z)
alloc$fixed_nT=40L; alloc$fixed_nC=25L; alloc$fixed_k=15L
alloc$fixed_power_width_0_3=pnorm((.6-.3*w)/u-z)
alloc$fixed_crossover_half_width=(.6-u*.6/s_bal)/w
stopifnot(max(abs(pnorm((.6-w*alloc$fixed_crossover_half_width)/u-z)-alloc$randomized_power))<1e-12,
 abs(alloc$fixed_crossover_half_width[1]-.335088935932611)<1e-8,
 abs(alloc$fixed_crossover_half_width[2]-.3001538553)<1e-8,
 abs(100*alloc$randomized_power[2]-67.66772)<1e-5,
 abs(100*alloc$randomized_power[3]-76.52576053)<1e-5,
 alloc$randomized_power[4]>.80)
write.csv(alloc,"balanced_comparison.csv",row.names=FALSE)
