# Independent aggregate identities plus replay of every fixed-grid score.
source("R/common.R")
a=readtab("cells")
stopifnot(nrow(a)==59,!anyDuplicated(a$cell),sum(a$n)==946,sum(a$dated)==939,
 sum(a$observations)==782,sum(a$specimens)==161,sum(a$samples)==3,
 all(a$n==a$observations+a$specimens+a$samples),sum(a$uncertainty)==63,
 sum(is.finite(a$score))==58,sum(sort(a$n,decreasing=TRUE)[1:5])==671,
 identical(a$cell[a$class=="U"],"AP010"),a$class[a$cell=="AP052"]=="C",
 identical(as.integer(table(a$class)),c(9L,12L,30L,7L,1L)))
equal=function(x,y)isTRUE(all.equal(x,y,tolerance=1e-9,check.attributes=FALSE))
for(g in split(readtab("cell_scenarios"),readtab("cell_scenarios")$scenario)){
 z=score(g)
 for(k in c("R","S","N","M","T","score","rank","date_weight","count_weight","class"))stopifnot(equal(z[[k]],g[[k]]))
 f=readtab("processing");u=f[f$scenario==g$scenario[1],]
 stopifnot(nrow(g)==u$cells,sum(g$n)==u$n,sum(g$dated)==u$dated,sum(g$last_year>=2010,na.rm=TRUE)==u$recent_cells,
 length(top(g$score))==u$selected,length(intersect(a$cell[top(a$score)],g$cell[top(g$score)]))==u$shared)
}
stopifnot(equal(trials(a),readtab("index_tests")),sum(a$n[top(a$score)])==18)
p=subset(readtab("periods"),subset=="All"&start==2010)
u=subset(readtab("annual"),subset=="All")
stopifnot(sum(u$n)==939,sum(u$n[u$year>=2010])==800,u$cells[u$year==2009]==37,
 p$both==13,p$earlier_only==24,p$recent_only==21,p$recent_in_both==76,
 sum(a$last_year>=2010,na.rm=TRUE)==34,sum(readtab("dataset_counts")$Freq)==1570)
g=readtab("grids");h=readtab("grid_periods")
stopifnot(all(g$shared_rows+g$union_rows==g$selected_rows+18),
 equal(g$row_jaccard,g$shared_rows/g$union_rows),all(h$both+h$recent_only==g$recent_cells),
 all(h$both+h$earlier_only+h$recent_only==g$dated_cells))
cat("PASS. Aggregate identities, score replay, selection overlaps and period counts agree.\n")
# Country omissions use the fixed grid. No occupied reference cell is shared
# between country codes in this snapshot, as checked against regional counts.
s=readtab("country_checks")
stopifnot(identical(s$country,c("CO","EC","PE","BO")),sum(s$eligible)==1447,
 sum(s$input)==1566,sum(s$representatives)==946,sum(s$specimens)==161,
 sum(s$catalog)==161,sum(s$determiner)==110,sum(s$image)==24,
 all(s$omit_selected>=10),all(s$omit_shared<=10))
ct=subset(readtab("coverage"),subset %in% s$country)
stopifnot(sum(ct$cells)==nrow(a),sum(ct$dated_cells)==58)
pt=subset(readtab("periods"),start==2010)
for(i in seq_len(nrow(s))){
 t=s[i,]
 u=pt[pt$subset==t$country,]
 stopifnot(nrow(u)==1,t$omit_total==946-t$representatives,
  t$omit_dated==939-u$dated,t$omit_recent==800-u$recent,
  t$omit_dated_cells==58-u$earlier_only-u$both-u$recent_only,
  t$omit_recent_cells==34-u$both-u$recent_only,
  t$omit_earlier_cells==37-u$earlier_only-u$both,t$omit_renewed==13-u$both)
}
cat("PASS. Country totals and coverage after each omission agree.\n")
