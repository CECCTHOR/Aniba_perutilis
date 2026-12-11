# Shared definitions. All analysis files use only base R.
options(stringsAsFactors=FALSE, scipen=12)
readtab=function(n) read.csv(file.path("data",paste0(n,".csv")),fileEncoding="UTF-8",na.strings=c("","NA"),check.names=FALSE)
savecsv=function(x,n) write.csv(x,file.path("data",paste0(n,".csv")),row.names=FALSE,na="",fileEncoding="UTF-8")
has=function(x) !is.na(x) & !toupper(trimws(x)) %in% c("","NA","[MISSING]")
norm=function(x){x[!has(x)]="MISSING";gsub("[^A-Z0-9.-]+","_",toupper(trimws(x)))}
key=function(...) do.call(paste,c(lapply(list(...),norm),sep="|"))
nknown=function(x) length(unique(x[has(x)]))
lastyr=function(x) if(all(is.na(x))) NA_integer_ else max(x,na.rm=TRUE)
inv=function(x){r=range(x,na.rm=TRUE);if(diff(r)==0) return(rep(0,length(x)));(r[2]-x)/diff(r)}
recent=function(y,a=2000,b=2010) ifelse(y<a,1,ifelse(y<b,.5,0))
bin=function(v) as.character(cut(round(v,10),c(-Inf,.2,.4,.6,.8,Inf),labels=c("A","B","C","D","E")))
rho=function(x,y) cor(round(x,10),round(y,10),method="spearman",use="complete.obs")
top=function(x,k=10){x=round(x,10);which(x>=sort(x,decreasing=TRUE,na.last=NA)[min(k,sum(is.finite(x)))])}
score=function(g){
 ok=which(!is.na(g$last_year)&g$institutions>0)
 for(n in c("R","S","N","M","T","score","date_weight","count_weight","rank"))g[[n]]=NA_real_
 a=g[ok,];X=cbind(recent(a$last_year),inv(a$n),pmax(0,1-(a$institutions-1)/2),a$gap,inv(a$years))
 g[ok,c("R","S","N","M","T")]=X
 g$score[ok]=rowMeans(X);g$date_weight[ok]=X%*%c(.40,.15,.15,.15,.15)
 g$count_weight[ok]=X%*%c(.20,.35,.20,.15,.10)
 g$rank[ok]=rank(-round(g$score[ok],10),ties.method="average")
 g$class=bin(g$score);g$class[!is.finite(g$score)]="U"
 g
}
trials=function(g){
 a=g[is.finite(g$score),]; X=as.matrix(a[c("R","S","N","M","T")]); v=a$score
 alt=function(z,j=1){m=X;m[,j]=z;rowMeans(m)}
 scores=list(Equal=v,Date_weight=a$date_weight,Count_weight=a$count_weight,
  Later_cuts=alt(recent(a$last_year,2005,2015)),Continuous_age=alt((2025-a$last_year)/98),
  Log_count=alt(inv(log1p(a$n)),2),Oldest_first=-a$last_year)
 for(j in 1:5)scores[[paste0("Without_",colnames(X)[j])]]=rowMeans(X[,-j])
 scores$Two_conditions=as.numeric(a$last_year<2000 & a$institutions==1)
 do.call(rbind,lapply(names(scores),function(n){
  z=scores[[n]];binary=n=="Two_conditions";b=if(binary)which(z==1) else top(z);k=top(v)
  data.frame(scenario=n,rho=if(binary) NA else rho(v,z),selected=length(b),shared=length(intersect(k,b)),
   jaccard=length(intersect(k,b))/length(union(k,b)),shared_at_20=if(binary)NA else length(intersect(top(v,20),top(z,20))),
   selected_at_20=if(binary)NA else length(top(z,20)))
 }))
}
conc=function(x){
 f=sort(as.numeric(table(x[has(x)])));n=length(f)
 data.frame(items=sum(f),categories=n,largest=max(f),top3=sum(tail(f,3)),top5=sum(tail(f,5)),HHI=sum((f/sum(f))^2),Gini=sum((2*seq_len(n)-n-1)*f)/(n*sum(f)))
}
coverage=function(x){
 y=tapply(x$yr,x$id,lastyr)
 data.frame(n=nrow(x),dated=sum(!is.na(x$yr)),recent=sum(x$yr>=2010,na.rm=TRUE),
 cells=length(y),dated_cells=sum(!is.na(y)),recent_cells=sum(y>=2010,na.rm=TRUE),
 old_cells=sum(y<2000,na.rm=TRUE),top5=conc(x$id)$top5)
}
gridkey=function(x,y,km=50,dx=0,dy=0)paste(floor((x+dx*1000)/(km*1000)),floor((y+dy*1000)/(km*1000)),sep="_")
project=function(lon,lat){
 p=lat*pi/180;l=(lon+74)*pi/180;p0=4*pi/180
 k=6371007.181*sqrt(2/(1+sin(p0)*sin(p)+cos(p0)*cos(p)*cos(l)))
 data.frame(x=k*cos(p)*sin(l),y=k*(cos(p0)*sin(p)-sin(p0)*cos(p)*cos(l)))
}
nearest=function(a){
 m=as.matrix(dist(a));diag(m)=Inf;u=apply(m,1,min)
 data.frame(n=length(u),zeros=sum(u==0),median_m=median(u),mean_m=mean(u))
}
