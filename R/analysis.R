# Run from the archive root. Read the original unmodified GBIF SIMPLE_CSV TSV file.
source("R/common.R")
args=commandArgs(TRUE)
if(!length(args))stop("Supply the path to the July 2026 GBIF tab-separated file.")
dir.create("data",showWarnings=FALSE)
private=if(length(args)>1)args[2] else NULL
priv=function(x,n)if(!is.null(private)){
 dir.create(private,recursive=TRUE,showWarnings=FALSE)
 write.csv(x,file.path(private,paste0(n,".csv")),row.names=FALSE,na="",fileEncoding="UTF-8")
}
D=read.delim(args[1],quote="",comment.char="",colClasses="character",na.strings=NULL,fileEncoding="UTF-8",check.names=FALSE)
stopifnot(nrow(D)==1570,!anyDuplicated(D$gbifID),all(D$species=="Aniba perutilis"),length(unique(D$datasetKey))==74)
D$row=seq_len(nrow(D));D$lat=as.numeric(D$decimalLatitude);D$lon=as.numeric(D$decimalLongitude)
D$unc=as.numeric(D$coordinateUncertaintyInMeters)
D$daykey=ifelse(grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}",D$eventDate),substr(D$eventDate,1,10),substr(D$eventDate,1,4))
D$yr=as.integer(substr(D$eventDate,1,4))
D$reason=ifelse(!is.finite(D$lat+D$lon),"No coordinates",ifelse(!is.na(D$unc)&D$unc>10000,"Uncertainty above 10 km","Eligible"))
stopifnot(all(abs(D$lat)<=90,na.rm=TRUE),all(abs(D$lon)<=180,na.rm=TRUE))
D$inst=trimws(D$institutionCode)
D$inst[grepl("CORNARE$",D$inst)]="CORNARE"
for(n in c("IAvH","IIAP","ISAGEN"))D$inst[endsWith(D$inst,paste0("(",n,")"))]=n
# Keep the affiliation label distinct from a dataset, herbarium or publishing organization.
for(n in c("IAvH","CORNARE","IIAP","ISAGEN"))stopifnot(nknown(D$publishingOrgKey[D$inst==n])==1)
D$sp=D$basisOfRecord=="PRESERVED_SPECIMEN"
fields=c("eventDate","recordedBy","institutionCode","stateProvince","elevation","coordinateUncertaintyInMeters","identifiedBy")
D$gap=1-(rowSums(sapply(D[fields],has))+D$sp*has(D$catalogNumber))/(7+D$sp)
D$oldgap=1-rowMeans(sapply(D[c("eventDate","recordedBy","recordNumber","institutionCode","catalogNumber","basisOfRecord","coordinateUncertaintyInMeters","stateProvince","elevation","speciesKey")],has))
B=D[D$reason=="Eligible",];B=cbind(B,project(B$lon,B$lat))
B$id=gridkey(B$x,B$y)
groupkey=function(x,d=5,date=x$daykey)key(round(x$lat,d),round(x$lon,d),date,x$recordedBy,x$recordNumber)
B$group=groupkey(B);B$cd=key(round(B$lat,5),round(B$lon,5),B$daykey)
pick=function(x,k)x[!duplicated(k),]
E=pick(B,B$group)
stopifnot(nrow(B)==1447,nrow(E)==946,length(unique(E$id))==59,sum(E$yr>=2010,na.rm=TRUE)==800)
# Fixed, shuffled opaque codes. Never export the key that connects codes to grid positions.
RNGkind("Mersenne-Twister","Inversion","Rejection");set.seed(39121)
ids=sort(unique(B$id),method="radix");codes=setNames(sprintf("AP%03d",sample(seq_along(ids))),ids)
tabulate_cells=function(e){
 ans=do.call(rbind,lapply(split(e,e$id),function(z)data.frame(id=z$id[1],n=nrow(z),dated=sum(is.finite(z$yr)),
  years=nknown(z$yr),last_year=lastyr(z$yr),institutions=nknown(z$inst),gap=mean(z$gap),
  specimens=sum(z$sp),observations=sum(z$basisOfRecord=="HUMAN_OBSERVATION"),samples=sum(z$basisOfRecord=="MATERIAL_SAMPLE"),
  uncertainty=sum(is.finite(z$unc)),missing_labels=sum(!has(z$inst)))))
 rownames(ans)=NULL;score(ans)
}
G=tabulate_cells(E)
public=function(g){
 g$cell=unname(codes[g$id]);stopifnot(!anyNA(g$cell));g$id=NULL
 g[order(g$cell),c("cell",setdiff(names(g),"cell"))]
}
priv(data.frame(internal_grid=ids,cell=unname(codes)), "Private_grid_crosswalk")
priv(data.frame(input_row=B$row,gbifID=B$gbifID,representative_row=B$row[match(B$group,B$group)],cell=unname(codes[B$id])),"Private_row_crosswalk")
savecsv(public(G),"cells")
savecsv(trials(G),"index_tests")
savecsv(data.frame(compare=c("Equal and date","Equal and count","Date and count","S and T"),rho=c(rho(G$score,G$date_weight),rho(G$score,G$count_weight),rho(G$date_weight,G$count_weight),rho(G$S,G$T))),"correlations")
savecsv(data.frame(stage=c("Input","No coordinates","Uncertainty above 10 km","Eligible","Consolidated","Representatives","Coordinate and date groups","Documented cells","Scored cells"),
 n=c(nrow(D),sum(D$reason=="No coordinates"),sum(D$reason=="Uncertainty above 10 km"),nrow(B),nrow(B)-nrow(E),nrow(E),nknown(E$cd),nrow(G),sum(is.finite(G$score)))),"flow")
savecsv(as.data.frame(table(name=D$scientificName)),"names")
savecsv(as.data.frame(table(license=D$license)),"licenses")
savecsv(as.data.frame(table(dataset_key=D$datasetKey)),"dataset_counts")
ag=grepl("AGAC",E$inst);stopifnot(all(ag==(E$id==E$id[which(ag)[1]])))
by=list(All=E,Without_AGAC=E[!ag,],Observations=E[E$basisOfRecord=="HUMAN_OBSERVATION",],Specimens=E[E$sp,],Samples=E[E$basisOfRecord=="MATERIAL_SAMPLE",],Without_Ecuador=E[E$countryCode!="EC",],Known_uncertainty=E[is.finite(E$unc),])
by=c(by,split(E,E$countryCode))
savecsv(do.call(rbind,lapply(names(by),function(z)cbind(subset=z,coverage(by[[z]])))),"coverage")
savecsv(do.call(rbind,lapply(names(by)[1:5],function(z){
 a=by[[z]];data.frame(subset=z,year=1927:2025,n=sapply(1927:2025,function(y)sum(a$yr==y,na.rm=TRUE)),cells=sapply(1927:2025,function(y)nknown(a$id[which(a$yr<=y)])))
})),"annual")
savecsv(rbind(cbind(unit="Representatives",nearest(E[c("x","y")])),cbind(unit="Distinct positions",nearest(unique(E[c("x","y")])))),"neighbours")
savecsv(do.call(rbind,lapply(c("eventDate","recordedBy","institutionCode","stateProvince","elevation","coordinateUncertaintyInMeters","identifiedBy","catalogNumber","recordNumber","locality"),function(n){
 data.frame(field=n,input=sum(has(D[[n]])),all=sum(has(E[[n]])),observations=sum(has(by$Observations[[n]])),specimens=sum(has(by$Specimens[[n]])),samples=sum(has(by$Samples[[n]])))
})),"metadata")
savecsv(aggregate(list(n=rep(1,nrow(E))),list(original=E$institutionCode,standard=E$inst),sum),"label_crosswalk")
ic=sort(table(E$inst[has(E$inst)]),decreasing=TRUE)
savecsv(data.frame(label=names(ic),n=as.numeric(ic)),"institutions")
savecsv(rbind(cbind(unit="Cells",conc(E$id)),cbind(unit="Harmonized labels",conc(E$inst)),cbind(unit="Original known labels",conc(E$institutionCode)),cbind(unit="Original including missing",conc(ifelse(has(E$institutionCode),E$institutionCode,"Unknown"))),cbind(unit="Publishing organizations",conc(E$publishingOrgKey)),cbind(unit="Datasets",conc(E$datasetKey))),"concentration")

# Compare the same physical grid cells under alternative processing choices.
best=B[order(B$gap,B$row),];best=pick(best,best$group)
raw_label=E;raw_label$inst=ifelse(has(E$institutionCode),E$institutionCode,"Unknown")
old=raw_label;old$gap=old$oldgap
allrows=B
alt=list(Reference=E,Round_3=pick(B,groupkey(B,3)),Round_4=pick(B,groupkey(B,4)),Full_date=pick(B,groupkey(B,date=sub("T.*","",B$eventDate))),
 Most_complete=best,No_grouping=allrows,Coordinate_date=pick(B,B$cd),Original_labels=raw_label,Original_score=old,
 Without_AGAC=by$Without_AGAC,Without_Ecuador=by$Without_Ecuador,Known_uncertainty=by$Known_uncertainty)
# Flag repeated Ecuador collecting numbers rather than treating provisional matches as confirmed duplicates.
ec=E[E$countryCode=="EC",]
iswerff=function(t)grepl("werff",paste(t$recordedBy,t$recordNumber),ignore.case=TRUE)
number=function(t)sub("^.*?([0-9]{5})$","\\1",t$recordNumber,perl=TRUE)
vn=c("19406","19425","19436","19471","19496","19533")
potential=function(t)t$countryCode=="EC" & iswerff(t) & number(t)%in%vn
alt$Ecuador_series=pick(E,ifelse(potential(E),paste0("series",number(E)),E$group))
alt$No_missing_collector_merge=pick(B,ifelse(!has(B$recordedBy)&!has(B$recordNumber),paste0("single",B$row),B$group))
alt$Separate_catalogues=pick(B,ifelse(B$sp&has(B$catalogNumber),paste(B$group,B$institutionCode,B$catalogNumber),B$group))
alt$No_date_flags=E[!grepl("RECORDED_DATE",E$issue),]
alt$No_sign_flags=E[!grepl("PRESUMED_NEGATED",E$issue),]
savecsv(do.call(rbind,lapply(names(alt),function(z)cbind(scenario=z,{
 e=alt[[z]];p=unique(e$id[which(e$yr<2010)]);q=unique(e$id[which(e$yr>=2010)])
 data.frame(earlier=length(p),renewed=length(intersect(p,q)),recent_only=length(setdiff(q,p)),recent_in_earlier=sum(e$yr>=2010 & e$id%in%p,na.rm=TRUE))
}))),"renewal_checks")
aggr=lapply(alt,tabulate_cells)
savecsv(do.call(rbind,lapply(names(alt),function(n)cbind(scenario=n,public(aggr[[n]])))),"cell_scenarios")
savecsv(do.call(rbind,lapply(names(alt),function(n){
 a=aggr[[n]];j=match(G$id,a$id);b=G$id[top(G$score)];k=a$id[top(a$score)]
 cbind(scenario=n,coverage(alt[[n]]),scored=sum(is.finite(a$score)),paired=sum(is.finite(G$score+a$score[j])),
 rho=rho(G$score,a$score[j]),selected=length(k),shared=length(intersect(b,k)),max_rank_change=max(abs(G$rank-a$rank[j]),na.rm=TRUE))
})),"processing")
savecsv(trials(aggr$Original_score),"legacy_index_tests")
base_selected=E$id%in%G$id[top(G$score)]
gr=data.frame(km=c(50,50,50,50,25,10),dx=c(0,25,0,25,0,0),dy=c(0,0,25,25,0,0))
savecsv(do.call(rbind,lapply(seq_len(nrow(gr)),function(j){
 e=E;e$id=gridkey(e$x,e$y,gr$km[j],gr$dx[j],gr$dy[j]);g=tabulate_cells(e)
 sel=e$id%in%g$id[top(g$score)]
 cbind(gr[j,],coverage(e),selected_cells=length(top(g$score)),selected_rows=sum(sel),shared_rows=sum(sel&base_selected),union_rows=sum(sel|base_selected),row_jaccard=sum(sel&base_selected)/sum(sel|base_selected))
})),"grids")
# Audit collisions across every group, including separated groups with the same date and coordinates.
groups=split(seq_len(nrow(B)),B$group)
more=function(n)sum(vapply(groups,function(i)nknown(B[[n]][i])>1,logical(1)))
ss=lengths(groups)
audit=data.frame(metric=c("Groups","Singletons","Multiple rows","Maximum rows","Multiple catalogue numbers","Multiple datasets","Multiple institution labels","Mixed basis","Multiple group keys per coordinate-date","Different representative under completeness rule","Eligible rows without recorder and number","Date intervals among representatives","Multi-year intervals among representatives","Date intervals crossing 2010","Distinct grid cells with a single representative"),
 count=c(length(ss),sum(ss==1),sum(ss>1),max(ss),more("catalogNumber"),more("datasetKey"),more("institutionCode"),more("basisOfRecord"),sum(table(E$cd)>1),sum(!E$row%in%best$row),sum(!has(B$recordedBy)&!has(B$recordNumber)),sum(grepl("/",E$eventDate)),sum(grepl("/",E$eventDate)&substr(E$eventDate,1,4)!=substr(sub(".*/","",E$eventDate),1,4)),sum(grepl("/",E$eventDate)&E$yr<2010&substr(sub(".*/","",E$eventDate),1,4)>="2010",na.rm=TRUE),sum(G$n==1)))
savecsv(audit,"group_audit")
savecsv(as.data.frame(table(rows_per_group=ss)),"group_sizes")
savecsv(data.frame(metric=c("Input rows","Eligible rows","Representatives","Preserved specimens (records)","With catalogue number","With named determiner field","With still image flag","With establishment means","With year","Possible shared collecting series","Records in those series","GBIF flags possible sign correction"),
 n=c(sum(D$countryCode=="EC"),sum(B$countryCode=="EC"),nrow(ec),sum(ec$sp),sum(has(ec$catalogNumber)),sum(has(ec$identifiedBy)),sum(grepl("StillImage",ec$mediaType)),sum(has(ec$establishmentMeans)),sum(is.finite(ec$yr)),nknown(number(ec)[potential(ec)]),sum(potential(ec)),sum(grepl("PRESUMED_NEGATED",ec$issue)))),"ecuador")
savecsv(as.data.frame(table(flag=unlist(strsplit(ec$issue,";",fixed=TRUE)))),"ecuador_flags")
priv(data.frame(gbifID=ec$gbifID,record_url=paste0("https://www.gbif.org/occurrence/",ec$gbifID),institution=ec$institutionCode,catalogue=ec$catalogNumber,collector=ec$recordedBy,number=ec$recordNumber,date=ec$eventDate,identified_by=ec$identifiedBy,media=ec$mediaType,GBIF_flags=ec$issue,possible_series=ifelse(potential(ec),number(ec),""),determination_review="Pending",wild_or_cultivated="Unresolved",reviewer_notes=""),"Ecuador_review")
# Provide a masked case list for future expert review. No outcomes are assumed.
t=G[is.finite(G$score),];ii=c(top(t$score),top(-t$score));codeset=t$id[ii]
review=E[E$id%in%codeset,];review=review[order(review$row),]
priv(data.frame(case=sprintf("R%04d",seq_len(nrow(review))),record_url=paste0("https://www.gbif.org/occurrence/",review$gbifID),reviewed_date="",identity_evidence="",date_change="",recommended_action="",reviewer=""),"Masked_review")
priv(data.frame(case=sprintf("R%04d",seq_len(nrow(review))),cell=unname(codes[review$id]),score=G$score[match(review$id,G$id)]),"Review_key")
savecsv(data.frame(check=c("Input coordinate uncertainty missing","Input coordinate pair absent","Input prior to 1900","Input prior to 1900 without coordinates","Input prior to 1900 above 10 km","Input year 2026","Eligible year 2026","Input names under synonym","Representatives with GBIF rounded-coordinate flag","Representatives with presumed sign correction","Representatives with year before 2000","Representatives from 2000 to 2009","Representatives from 2010","Undated representatives"),
 n=c(sum(!is.finite(D$unc)),sum(D$reason=="No coordinates"),sum(D$yr<1900,na.rm=TRUE),sum(D$yr<1900&D$reason=="No coordinates",na.rm=TRUE),sum(D$yr<1900&D$reason=="Uncertainty above 10 km",na.rm=TRUE),sum(D$yr==2026,na.rm=TRUE),sum(B$yr==2026,na.rm=TRUE),sum(grepl("compacta",D$scientificName)),sum(grepl("COORDINATE_ROUNDED",E$issue)),sum(grepl("PRESUMED_NEGATED",E$issue)),sum(E$yr<2000,na.rm=TRUE),sum(E$yr>=2000&E$yr<2010,na.rm=TRUE),sum(E$yr>=2010,na.rm=TRUE),sum(is.na(E$yr)))),"checks")
# Distinguish renewed documentation from first documentation in this snapshot.
period=function(e,y){
 pre=unique(e$id[which(e$yr<y)]);new=unique(e$id[which(e$yr>=y)])
 data.frame(start=y,dated=sum(is.finite(e$yr)),recent=sum(e$yr>=y,na.rm=TRUE),
 earlier_only=length(setdiff(pre,new)),both=length(intersect(pre,new)),recent_only=length(setdiff(new,pre)),
 recent_in_both=sum(e$yr>=y & e$id%in%pre,na.rm=TRUE))
}
savecsv(do.call(rbind,lapply(names(by),function(z)cbind(subset=z,do.call(rbind,lapply(c(2000,2005,2010,2015,2020),function(y)period(by[[z]],y)))))),"periods")
# Repeat the period comparison after reassigning representatives to each test grid.
savecsv(do.call(rbind,lapply(seq_len(nrow(gr)),function(j){
 e=E;e$id=gridkey(e$x,e$y,gr$km[j],gr$dx[j],gr$dy[j])
 cbind(gr[j,],period(e,2010))
})),"grid_periods")
# A radius larger than the shortest projected distance to a cell edge can touch another cell.
edge=function(z)pmin(z%%50000,50000-z%%50000)
touch=which(is.finite(E$unc)&E$unc>=pmin(edge(E$x),edge(E$y)))
stopifnot(all(E$unc>=0,na.rm=TRUE))
savecsv(data.frame(metric=c("Reported radius reaches a grid edge","Multiple determination strings","Multiple original dates","Multiple coordinate pairs","Multiple institution and catalog pairs","Retained synonym rows","Eligible synonym rows","Input rows with PRESENT status","Recent cells with observations and specimens","Representatives flagged for a date issue","Multiple rows with metadata lost from at least one of the seven shared fields"),
 n=c(length(touch),more("identifiedBy"),more("eventDate"),sum(vapply(groups,function(i)length(unique(paste(B$lat[i],B$lon[i])))>1,logical(1))),sum(vapply(groups,function(i){j=i[has(B$catalogNumber[i])];length(unique(paste(B$inst[j],B$catalogNumber[j])))>1},logical(1))),
 sum(grepl("compacta",E$scientificName)),sum(grepl("compacta",B$scientificName)),sum(D$occurrenceStatus=="PRESENT"),
 length(intersect(with(by$Observations,id[which(yr>=2010)]),with(by$Specimens,id[which(yr>=2010)]))),
 sum(grepl("RECORDED_DATE",E$issue)),sum(vapply(groups,function(i)any(vapply(fields,function(f)!has(B[[f]][i[1]])&&any(has(B[[f]][i])),logical(1))),logical(1))))),"diagnostics")
savecsv(data.frame(flag=sort(unique(unlist(strsplit(E$issue,";",fixed=TRUE)))),n=as.numeric(table(unlist(strsplit(E$issue,";",fixed=TRUE))))),"flags")
savecsv(do.call(rbind,lapply(c("Round_3","Round_4","Reference"),function(z)cbind(scenario=z,conc(alt[[z]]$id)))),"rounding")
priv(data.frame(representative_row=E$row,cell=unname(codes[E$id]),catalog=E$catalogNumber,gbifID=E$gbifID,issue=E$issue,edge_screen=ifelse(is.na(E$unc),"Unknown",ifelse(seq_len(nrow(E))%in%touch,"Check boundary","Within cell"))),"Case_index")
# Compare the four countries represented after screening (Tables 1, 2 and S8).
# The first columns describe each country's material. The remaining columns
# refer to the other three countries pooled, keeping the reference grid fixed.
countries=c("CO","EC","PE","BO")
stopifnot(setequal(unique(E$countryCode),countries),setequal(unique(B$countryCode),countries))
country_checks=do.call(rbind,lapply(countries,function(cc){
 one=E[E$countryCode==cc,]
 specimens=one[one$sp,]
 rest=E[E$countryCode!=cc,]
 p=period(rest,2010)
 scores=tabulate_cells(rest)
 chosen=scores$id[top(scores$score)]
 data.frame(country=cc,input=sum(D$countryCode==cc),eligible=sum(B$countryCode==cc),
  representatives=nrow(one),specimens=nrow(specimens),
  catalog=sum(has(specimens$catalogNumber)),determiner=sum(has(specimens$identifiedBy)),
  image=sum(grepl("StillImage",specimens$mediaType)),
  omit_total=nrow(rest),omit_dated=p$dated,omit_recent=p$recent,
  omit_dated_cells=p$earlier_only+p$both+p$recent_only,omit_recent_cells=p$both+p$recent_only,
  omit_earlier_cells=p$earlier_only+p$both,omit_renewed=p$both,
  omit_selected=length(chosen),omit_shared=length(intersect(chosen,G$id[top(G$score)])))
}))
stopifnot(sum(country_checks$eligible)==nrow(B),sum(country_checks$representatives)==nrow(E),
          sum(country_checks$specimens)==sum(E$sp),sum(country_checks$input)==1566)
savecsv(country_checks,"country_checks")
# Table S10. Check the image screen before and after grouping.
cc_image = c("CO","EC","PE","BO")
by_country_image = function(x) {
  keep = x$sp & grepl("StillImage", x$mediaType, fixed=TRUE)
  as.integer(table(factor(x$countryCode[keep], levels=cc_image)))
}
stopifnot(all(by_country_image(B)==c(5,10,17,1)),
          all(by_country_image(E)==c(5,8,10,1)))
# Manual image readings from Table S10, in the country order above.
# These constants check arithmetic only. Never write them to B or E.
readable_rows = c(4,10,7,1)
field_only = c(0,0,10,0)
unavailable = c(1,0,0,0)
readable_reps = c(4,8,7,1)
additional_names = c(1,8,0,0)
named_export = sapply(cc_image, function(code)
    sum(E$countryCode==code & E$sp & has(E$identifiedBy)))
stopifnot(all(readable_rows+field_only+unavailable==by_country_image(B)),
          all(readable_reps<=by_country_image(E)),
          all(additional_names<=readable_reps),
          sum(readable_reps)==20, sum(named_export)==110,
          all(named_export+additional_names==c(64,23,25,7)))
# Check the five collecting numbers in the catalog comparison.

# Printed determinations require visual inspection and are not imputed here.
im=D[D$countryCode=="EC" & grepl("StillImage",D$mediaType),]
imrep=ec[grepl("StillImage",ec$mediaType),]
stopifnot(nrow(im)==10,nrow(imrep)==8,nknown(number(im))==5,
          nknown(imrep$id)==1,all(!has(imrep$identifiedBy)),
          sum(has(ec$identifiedBy))==15,all(im$row%in%B$row))
# Export only generalized classes for plotting in the full workflow. No coordinates enter public CSV files.
if(Sys.getenv("ANIBA_PLOT","yes")=="yes")source("R/figures.R")
