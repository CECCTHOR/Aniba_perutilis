# From archive root: source after analysis for maps, or run alone for non-map figures.
source("R/common.R")
out=Sys.getenv("ANIBA_FIGURES","figures");dir.create(out,recursive=TRUE,showWarnings=FALSE)
ink="#182F38"; navy="#204A72";teal="#00786F";rust="#BD542A";gray="#52656A";linecol="#CAD5D7";pale="#EAF2F0"
openfig=function(name,h){
 ragg::agg_tiff(file.path(out,paste0(name,".TIFF")),width=180,height=h,units="mm",res=600,compression="lzw",background="white",pointsize=10)
 par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans",xpd=FALSE,fg=ink,col=ink)
 plot.new();plot.window(c(0,180),c(0,h));H<<-h
}
txt=function(x,y,z,s=9,align=0,col=ink,b=1,...)
 text(x,H-y,z,adj=c(align,.5),cex=s/10,col=col,font=b,...)
ln=function(x,y,a,b,col=linecol,w=1,lty=1)segments(x,H-y,a,H-b,col=col,lwd=w,lty=lty)
boxx=function(x,y,a,b,fill,border=NA,w=1)rect(x,H-b,a,H-y,col=fill,border=border,lwd=w)
dot=function(x,y,col=teal,sz=1.1,shape=21,edge="white")points(x,H-y,pch=shape,cex=sz,col=edge,bg=col,lwd=.8)
titlep=function(x,y,t)txt(x,y,t,10.8,b=2)
fmt=function(x)format(x,big.mark=",",trim=TRUE,scientific=FALSE)
f=readtab("flow")$n;covr=readtab("coverage");cells=readtab("cells")
openfig("Figure_1_Record_selection",98)
titlep(3,6,"A   From database rows to groups")
titlep(98,6,"B   Units used in the analysis")
for(i in 1:3){
 y=c(20,51,82)[i]
 boxx(3,y-8,55,y+8,if(i==3)teal else pale)
 txt(29,y-2.8,fmt(f[c(1,4,6)[i]]),12,.5,if(i==3)"white" else ink,2)
 txt(29,y+3,c("GBIF rows","Eligible rows","Representatives")[i],9,.5,if(i==3)"white" else ink)
 if(i<3)arrows(29,H-y-8,29,H-y-22,length=.06,col=gray,lwd=1.2)
}
ln(29,34,37,34,gray);txt(39,31,"123 excluded",9,b=2)
txt(39,35.5,"99 without coordinates",8.5);txt(39,40,"24 above 10 km uncertainty",8.5)
ln(29,66,37,66,gray);txt(39,64,"501 rows consolidated",9,b=2);txt(39,69,"First eligible row per group",8.5)
ln(93,12,93,92)
for(i in 1:5){
 y=19+(i-1)*16
 txt(98,y,fmt(c(f[6],covr$dated[1],f[7:9])[i]),12,col=teal,b=2)
 txt(114,y,c("Operational groups","Dated representatives","Coordinate–date groups","Documented 50 km cells","Scored cells")[i],9.6,b=2)
 txt(114,y+5,c("One row represents each group","Seven lack an event year","Coarser grouping for comparison","Any eligible evidence","One cell lacks a dated record")[i],8.4,col=gray)
}
dev.off()

openfig("Figure_3_Temporal_coverage",162)
annual=readtab("annual");aa=annual[annual$subset=="All",]
titlep(3,6,"A   Accumulation by event year")

for(v in seq(0,100,25)){yy=88-.68*v;ln(14,yy,92,yy);txt(11,yy,v,8,1)}
xx=14+78*(aa$year-1927)/98
boxx(xx[aa$year==2010],19,92,88,"#EAF2F080")
for(year in c(1927,1950,1970,1990,2010,2025)){
 x=14+78*(year-1927)/98;txt(x,93,year,8,.5);ln(x,88,x,89.4,gray)
}
ln(14,88,92,88,gray);txt(14,14,"Cumulative share of final total (%)",8.6)
lines(xx,H-88+68*cumsum(aa$n)/sum(aa$n),type="s",col=navy,lwd=2.2)
lines(xx,H-88+68*aa$cells/max(aa$cells),type="s",col=rust,lwd=2.2,lty=2)
ln(14,103,23,103,navy,2.2);txt(25,103,"Dated representatives (939)",8.6)
ln(14,111,23,111,rust,2.2,2);txt(25,111,"Dated cells (58)",8.6)
titlep(100,6,"B   Evidence in 2010–2025")
txt(100,14,"Share within each dated subset (%)",8.6)
for(v in c(0,50,100)){x=101+58*v/100;ln(x,24,x,103);txt(x,109,v,8,.5)}
for(i in 1:4){
 a=covr[c(1,2,3,4)[i],];y=24+21*(i-1)
 boxx(99,y-3,160,y+2,"white")
 txt(100,y,c("All evidence","Excluding AGAC","Human observations","Preserved specimens")[i],9,b=2)
 for(j in 1:2){
  value=c(a$recent/a$dated,a$recent_cells/a$dated_cells)[j];yy=y+6*j
  boxx(101,yy-1.6,101+58*value,yy+1.6,c(navy,rust)[j])
  txt(176,yy,sprintf("%.1f",value*100),8.6,1)
 }
}
pp=subset(readtab("periods"),subset=="All"&start==2010)
ln(3,117,177,117)
titlep(3,124,"C   When were the 58 cells documented?")
for(i in 1:3){
 x=3+(i-1)*59
 boxx(x,130,x+55,158,c("#EDF2F6","#D8EFEA","#FBEDE2")[i])
 txt(x+27.5,136,c("Before 2010 only","In both periods","From 2010 only")[i],9,.5,ink,2)
 txt(x+27.5,144,paste(c(pp$earlier_only,pp$both,pp$recent_only)[i],"cells"),11,.5,ink,2)
 txt(x+27.5,152,paste(c(0,pp$recent_in_both,pp$recent-pp$recent_in_both)[i],"recent representatives"),8.5,.5)
}
dev.off()

openfig("Figure_4_Metadata_and_institutions",114)
titlep(2,6,"A   Field availability by record type")
titlep(99,6,"B   Most frequent institutional labels")
m=readtab("metadata")[c(1,3,4,5,2,7,9,8,6),]
ins=readtab("institutions")[1:11,]
labels=c("Event date","Institution","Province or state","Elevation","Recorder","Determiner","Record no.","Catalog no.","Uncertainty")
for(v in c(0,50,100)){x=41+.48*v;ln(x,19,x,94);txt(x,98,v,8,.5)}
for(i in 1:9){
 y=23+8.4*(i-1);txt(38,y,labels[i],8.5,1)
 a=41+48*m$observations[i]/782;b=41+48*m$specimens[i]/161
 ln(a,y-1,b,y+1,gray,1.1);dot(a,y-1,navy,1.05);dot(b,y+1,rust,1,22)
}
txt(65,106,"Representatives with field (%)",8.6,.5)
dot(4,14,navy);txt(7,14,"Observations",8.4);dot(43,14,rust,1,22);txt(46,14,"Preserved specimens",8.4)
txt(99,14,"Counts among 937 representatives with a label",8.4)
abbr=c("AGAC","WCS","PNN","EPM","MO","UdeA","CORNARE","IAvH","UIS","Cormacarena","UNAL")
for(i in 1:11){
 y=22+7*(i-1);txt(124,y,abbr[i],8.5,1);a=127+ins$n[i]*.134
 boxx(127,y-1.8,a,y+1.8,if(i==1)rust else teal);txt(a+1.3,y,ins$n[i],8)
}
txt(127,106,"Number of representatives",8.6)
dev.off()

openfig("Figure_S1_Grouping_and_quality",90)
titlep(3,6,"A   Source rows per event group")
titlep(95,6,"B   Coordinate information")
gg=readtab("group_sizes");z=gg$rows_per_group
nn=c(sum(gg$Freq[z==1]),sum(gg$Freq[z>=2&z<=5]),sum(gg$Freq[z>=6&z<=10]),sum(gg$Freq[z>10]))
for(i in 1:4){
 y=22+14*(i-1);txt(25,y,c("1","2–5","6–10","11–22")[i],9,1)
 boxx(29,y-2,29+nn[i]*.056,y+2,navy);txt(31+nn[i]*.056,y,nn[i],9)
}
txt(29,79,"Number of groups (946 total)",9);ln(89,13,89,83)
for(i in 1:2){
 y=19+33*(i-1);n=c(1570,946)[i];k=c(91,63)[i]
 txt(95,y,c("All input rows","Selected representatives")[i],9.5,b=2)
 boxx(95,y+6,173,y+13,"#D7E1E3");boxx(95,y+6,95+78*k/n,y+13,teal)
 txt(95,y+19,sprintf("%d reported (%.1f%%)",k,100*k/n),8.5,col=teal);txt(173,y+19,paste(fmt(n-k),"missing"),8.5,1)
}
dev.off()

openfig("Figure_S2_Grid_sensitivity",91)
gr=readtab("grids")
titlep(3,6,"A   Recent coverage");titlep(107,6,"B   Overlap of selected records")
for(v in seq(0,1,.25)){
 for(origin in c(43,108)){x=origin+54*v;ln(x,15,x,74);txt(x,79,if(origin==43)100*v else sprintf("%.2f",v),8,.5)}
}
for(i in 1:6){
 y=20+(i-1)*10;txt(40,y,c("50 km, reference","50 km, X shift","50 km, Y shift","50 km, both shifts","25 km","10 km")[i],8.8,1)
 a=gr$recent_cells[i]/gr$dated_cells[i];b=gr$row_jaccard[i]
 ln(43,y,43+54*a,y,teal,1.7);dot(43+54*a,y,teal,1.25)
 txt(101,y,sprintf("%.1f",100*a),8.4,1)
 ln(108,y,108+54*b,y,navy,1.7);dot(108+54*b,y,navy,1.25)
 txt(177,y,sprintf("%.2f",b),8.4,1)
}
txt(70,86,"Dated cells with recent evidence (%)",8.5,.5);txt(135,86,"Jaccard similarity to reference",8.5,.5)
dev.off()

if(exists("G") && exists("E")){
 suppressPackageStartupMessages(library(sf))
 world=rnaturalearthdata::countries110
 land=world[world$admin%in%c("Colombia","Ecuador","Peru","Bolivia","Brazil","Venezuela","Panama","Guyana","Chile","Argentina","Paraguay","Costa Rica","Suriname"),]
 xy=st_coordinates(land);polys=split(seq_len(nrow(xy)),interaction(xy[,"L2"],xy[,"L3"],drop=TRUE))
 pos=project(xy[,1],xy[,2])
 ij=do.call(rbind,strsplit(G$id,"_",fixed=TRUE));gx=as.numeric(ij[,1])*50;gy=as.numeric(ij[,2])*50

 map=function(left,top,width,height,cx,cy,span,colors,detail=FALSE){
  sc=width/span
  X=function(x)left+width/2+(x-cx)*sc
  Y=function(y)top+height/2-(y-cy)*sc
  clip(left,left+width,H-top-height,H-top)
  boxx(left,top,left+width,top+height,"#EFF5F7")
  for(ii in polys)polygon(X(pos$x[ii]/1000),H-Y(pos$y[ii]/1000),col="#FCFAF4",border="#979E98",lwd=.7)
  for(i in order(is.na(G$score))){
    boxx(X(gx[i]),Y(gy[i]+50),X(gx[i]+50),Y(gy[i]),colors[i],"#152A34",.55)
    if(is.na(G$score[i])&&colors[i]=="#FFFFFF"){
      ln(X(gx[i]),Y(gy[i]),X(gx[i]+50),Y(gy[i]+50),ink,.85)
      ln(X(gx[i]+50),Y(gy[i]),X(gx[i]),Y(gy[i]+50),ink,.85)
      points(X(gx[i]+25),H-Y(gy[i]+25),pch=0,cex=1.2,col=ink,lwd=1)
    }
  }
  places=if(!detail)data.frame(name=c("Colombia","Peru","Bolivia","Brazil","Venezuela","Ecuador"),x=c(480,104,1040,1130,850,-850),y=c(280,-1590,-2360,-820,630,-740)) else data.frame(name=c("Colombia","Ecuador","Venezuela"),x=c(320,-542,500),y=c(-120,-469,470))
  for(i in seq_len(nrow(places)))txt(X(places$x[i]),Y(places$y[i]),places$name[i],8.3,.5,gray,3)
  bar=if(detail)200 else 500;xx=left+5;yy=top+height-5
  boxx(xx-2,yy-8,xx+bar*sc+2,yy+2,"#FFFFFFEE")
  ln(xx,yy,xx+bar*sc,yy,ink,1.5);ln(xx,yy,xx,yy-1.5,ink);ln(xx+bar*sc,yy,xx+bar*sc,yy-1.5,ink)
  txt(xx+bar*sc/2,yy-4.4,paste(bar,"km"),8,.5)
  txt(left+6,top+5,"N",9,.5,ink,2)
  arrows(left+6,H-top-17,left+6,H-top-8,length=.07,col=ink,lwd=1.2)
  boxx(left,top,left+width,top+height,NA,linecol)
  clip(0,180,0,H)
 }
 cols=c("#F2DB86","#94D2BC","#32948B","#295C85","#372053")
 ix=cut(G$n,c(0,2,5,15,50,Inf),labels=FALSE)
 openfig("Figure_2_Documented_cells",130)
 titlep(2,5,"A   Western South America");titlep(96,5,"B   Northern detail")
 map(2,11,89,116,300,-950,3450,cols[ix])
 map(96,11,82,83,-90,46,1620,cols[ix],TRUE)
 txt(96,102,"Representatives per documented cell",9.4,b=2)
 for(i in 1:5){x=97+((i-1)%%3)*27;y=111+floor((i-1)/3)*9;boxx(x,y-2,x+4,y+2,cols[i],ink,.5);txt(x+6,y,c("1–2","3–5","6–15","16–50",">50")[i],8.7)}
 dev.off()
 pal=c(A="#FCF1B7",B="#FBC46C",C="#E4804F",D="#A64663",E="#432355",U="#FFFFFF")
 openfig("Figure_5_Verification_priorities",137)
 titlep(2,5,"A   Verification score");titlep(97,5,"B   Stability of the review list")
 map(2,11,89,116,300,-950,3450,pal[G$class])
 tt=readtab("index_tests");tt=tt[match(c("Date_weight","Count_weight","Log_count","Oldest_first","Later_cuts","Continuous_age","Without_R"),tt$scenario),]
 txt(97,14,"Cells retained from the first ten",9)
 lab=c("Date weight","Count weight","Log count","Oldest first","Later cutoffs","Continuous age","Omit age")
 for(i in 1:7){
  y=23+(i-1)*8;txt(126,y,lab[i],8.4,1)
  for(j in 1:10)dot(130+j*2.7,y,if(j<=tt$shared[i])teal else "white",.8,21,if(j<=tt$shared[i])teal else "#94A8AB")
  txt(177,y,paste0(tt$shared[i],"/",tt$selected[i]),8.7,1)
 }
 txt(97,81,"Fractions give retained / selected, including ties.",8.2,col=gray)
 txt(97,93,"Score interval and number of cells",9.3,b=2)
 for(i in 1:6){
  x=if(i<=3)98 else 138;y=103+((i-1)%%3)*9
  boxx(x,y-2,x+4,y+2,pal[i],ink,.6)
  if(i==6){ln(x,y-2,x+4,y+2,ink);ln(x,y+2,x+4,y-2,ink)}
  txt(x+6,y,paste0(c("[0, 0.2]","(0.2, 0.4]","(0.4, 0.6]","(0.6, 0.8]","(0.8, 1]","Undated")[i],"  (",sum(G$class==names(pal)[i]),")"),8.45)
 }
 dev.off()
}
