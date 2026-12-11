# Synthetic teaching example. No source locality is used.
source("R/common.R")
x=data.frame(cell=c("A","A","B","C","D"),year=c(1990,2022,1985,2021,NA))
p=unique(x$cell[which(x$year<2010)]);q=unique(x$cell[which(x$year>=2010)])
stopifnot(identical(intersect(p,q),"A"))
cat("One of two earlier cells has later evidence. One of two later rows comes from it.\n")
g=data.frame(cell=LETTERS[1:4],n=c(2,1,1,1),years=c(2,1,1,0),last_year=c(2022,1985,2021,NA),
 institutions=c(2,1,1,1),gap=c(.125,.25,.125,.25))
s=score(g);print(s[c("cell","R","S","N","M","T","score","rank","class")])
stopifnot(s$class[4]=="U",s$rank[2]==1)
