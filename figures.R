# Run standalone after run.R to redraw figures.
raw=read.csv("results.csv"); adj=subset(read.csv("calibrated.csv"),width==.3)
ink="#163353";pal=c(ink,"#C34718","#7642A4","#007E72")
panel=function(file,title,sub,calibrated=FALSE,power=FALSE){
 png(file,width=1800,height=1240,res=180,bg="white")
 par(mar=c(7,4.5,5,1.3),family="sans",fg=ink,col.axis=ink,col.lab=ink,las=1)
 ticks=if(power)seq(20,100,10) else if(calibrated)0:6 else seq(0,12,2)
 plot(0,type="n",xlim=c(-.5,.5),ylim=range(ticks),axes=FALSE,xlab="",ylab="")
 if(calibrated)rect(-.3,-10,.3,120,col="#E8F3F6",border=NA)
 abline(h=ticks,col="#CFDBE1");abline(v=0,lty=3,col="#93A4AC")
 axis(1,at=(-5:5)/10,tick=FALSE)
 axis(2,at=ticks,labels=paste0(ticks,"%"),tick=FALSE)
 mtext(title,3,2.6,adj=0,font=2,cex=1.34,col=ink)
 mtext(sub,3,.8,adj=0,cex=.93,col=ink)
 mtext(if(power)"Power" else "False-positive rate",2,3,las=0)
 mtext("Actual drift in the control mean (SD)",1,2)
 var=if(power)"ref_power" else "ref_type1"
 sets=c("None","Fixed","Mixture","EB")
 for(i in 1:4){
  dat=if(i==1 || !calibrated)raw else adj
  a=subset(dat,nC==25 & k %in% c(0,15) & method==sets[i])
  lines(a$drift,a[[var]]*100,lwd=2.8,col=pal[i],lty=c(2,1,1,1)[i],pch=c(4,16,17,15)[i],type="o")
 }
 par(xpd=NA)
 legend(.0,min(ticks)-.237*diff(range(ticks)),xjust=.5,yjust=.5,horiz=TRUE,
 legend=c("No borrowing","Fixed","Robust mixture","Capped EB"),lty=c(2,1,1,1),
 col=pal,pch=c(4,16,17,15),bty="n",lwd=2.7,cex=.93)
 mtext("NOOSCEND    /    SMALL-N, BIG EVIDENCE                      40 treated    /    25 controls    /    k = 15",1,5.9,cex=.79,col=ink)
 dev.off()
}
panel("risk.png","A common cutoff produces different error rates",
"97.5% decision threshold across methods. The true treatment effect is zero.")
panel("risk-calibrated.png","Where the 2.5% error limit holds",
"Shading marks the calibration range from -0.3 to +0.3 SD.",TRUE)
panel("power.png","Power before calibration",
"True treatment effect of 0.6 SD. All methods use the same 97.5% cutoff.",FALSE,TRUE)
panel("power-calibrated.png","Power after calibration",
"True treatment effect of 0.6 SD. Shading marks the calibration range.",TRUE,TRUE)
S=subset(read.csv("calibrated.csv"),nC==25 & k==15 & drift==0)
png("sensitivity.png",width=1800,height=1350,res=180,bg="white")
par(mar=c(7,4.4,5,1.4),family="sans",las=1,col.axis=ink,col.lab=ink,fg=ink)
plot(0,type="n",xlim=c(.09,.51),ylim=c(50,82),axes=FALSE,xlab="",ylab="")
abline(h=seq(50,80,5),col="#CFDBE1")
axis(2,at=seq(50,80,5),labels=paste0(seq(50,80,5),"%"),tick=FALSE)
axis(1,at=(1:5)/10,labels=paste0("\u00b1",(1:5)/10),tick=FALSE)
mtext("How much power survives a wider calibration range?",3,2.7,adj=0,font=2,cex=1.25,col=ink)
mtext("Actual drift stays at zero. The true treatment effect stays at 0.6 SD.",3,.9,adj=0,cex=.96,col=ink)
mtext("Power",2,3,las=0)
mtext("Range of control drift allowed at planning (SD)",1,2)
abline(h=100*pnorm(.6/sqrt(.065)-qnorm(.975)),col=ink,lwd=2.6,lty=2)
text(.096,66.75,"65.30% without borrowing",adj=0,col=ink,font=2,cex=.86)
for(i in 2:4){
 v=S[S$method==c("None","Fixed","Mixture","EB")[i],]
 lines(v$width,v$ref_power*100,type="o",lwd=2.9,col=pal[i],pch=c(4,16,17,15)[i])
}
par(xpd=NA)
legend(.3,42.9,xjust=.5,yjust=.5,horiz=TRUE,legend=c("No borrowing","Fixed","Robust mixture","Capped EB"),
 col=pal,lty=c(2,1,1,1),pch=c(NA,16,17,15),lwd=2.7,bty="n",cex=.92)
mtext("NOOSCEND    /    SMALL-N, BIG EVIDENCE                      40 treated    /    25 controls    /    k = 15",1,5.8,cex=.79,col=ink)
dev.off()
