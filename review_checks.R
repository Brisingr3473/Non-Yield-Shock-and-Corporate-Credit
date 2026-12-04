# Run after event_study.R from the replication folder. All endpoints are exact matches.
set.seed(380)
out <- "results"
read_series <- function(x) read.csv(x, na.strings=c("", ".", "NA"))
a <- read_series(file.path(out,"event_audit.csv"))
all_dates <- as.Date(a$date)
e <- subset(a,status=="complete")
e$date <- as.Date(e$date)
d <- read_series("inputs/BAMLC0A0CM.csv")
names(d) <- c("date","spread")
d$date <- as.Date(d$date)
d <- subset(d,is.finite(spread) & as.POSIXlt(date)$wday %in% 1:5)
d <- d[order(d$date),]
add_series <- function(series) {
  k <- match(d$date,as.Date(series[[1]]))
  for (name in names(series)[-1]) d[[name]] <<- series[[name]][k]
}
for (member in c("daily.csv","daily,_close.csv"))
  add_series(read_series(unz("inputs/FRED_timing.zip",member)))
add_series(read_series(unz("inputs/FRED_DAAA_DBAA_VIXCLS.zip","daily,_close.csv")))
grade <- read_series("inputs/FRED_grades.csv")
add_series(grade)
shared <- is.finite(d$BAMLC0A0CM)
print(c(shared_days=sum(shared),disagreements=sum(abs(d$spread[shared]-d$BAMLC0A0CM[shared])>1e-8)))
i <- 2:(nrow(d)-1)
x <- data.frame(date=d$date[i], prev=d$date[i-1], after=d$date[i+1])
for (name in c("spread","SP500","VIXCLS","DGS2","DGS10","BAMLC0A1CAAA","BAMLC0A4CBBB")) {
  v <- d[[name]]
  if (name=="SP500") v <- 100*log(v)
  if (!name %in% c("SP500","VIXCLS")) v <- 100*v
  x[[paste0(name,"0")]] <- v[i]-v[i-1]
  x[[paste0(name,"1")]] <- v[i+1]-v[i]
}
e <- merge(e,x,by="date")
stopifnot(nrow(e)==230, all(e$prev==as.Date(e$prior_date)), all(e$after==as.Date(e$next_date)))
hc <- function(form,data,term="ny"){
  fit <- lm(form,data)
  X <- model.matrix(fit)
  bread <- solve(crossprod(X))
  V <- bread %*% crossprod(X*as.numeric(resid(fit)/(1-hatvalues(fit)))) %*% bread
  b <- unname(coef(fit)[term])
  se <- sqrt(V[term,term])
  crit <- qt(.975,df.residual(fit))
  c(n=nobs(fit),beta=b,se=se,lo=b-crit*se,hi=b+crit*se,p=2*pt(-abs(b/se),df.residual(fit)))
}
rows <- list()
record <- function(tag,form,data,term="ny"){
  rows[[length(rows)+1L]] <<- data.frame(test=tag,t(hc(form,data,term)),row.names=NULL)
}
assets <- c("spread","SP500","VIXCLS")
recent <- e[complete.cases(e[paste0(rep(assets,each=2),0:1)]),]
for (sample in c("common","VIX_long")){
  dd <- if(sample=="common") recent else subset(e,is.finite(VIXCLS0+VIXCLS1))
  for (name in if(sample=="common") assets else c("spread","VIXCLS")){
    dd$day <- dd[[paste0(name,"0")]]
    dd$later <- dd[[paste0(name,"1")]]
    dd$diff <- dd$later-dd$day
    for (y in c("day","later","diff")) record(paste(sample,name,y),reformulate("ny",y),dd)
  }
}
# Ordinary benchmark includes a lag to allow regular delayed credit marking.
ordinary <- subset(x,date>=min(recent$date) & date<=max(recent$date) &
  after-prev==2 & !date %in% all_dates & !prev %in% all_dates & !after %in% all_dates &
  is.finite(SP5000+SP5001))
benchmark <- function(o,f,outcome="spread1"){
  base <- lm(reformulate(c("SP5000","SP5001"),outcome),o)
  obs <- unname(coef(lm(reformulate("ny",outcome),f))[2])
  implied <- unname(coef(lm(predict(base,f)~ny,f))[2])
  c(observed=obs,implied=implied,excess=obs-implied)
}
for (term in c("SP5000","SP5001")) record(paste("ordinary",term),spread1~SP5000+SP5001,ordinary,term)
# Resample calendar months jointly, re-estimating both stages in every draw.
months <- unique(format(ordinary$date,"%Y-%m"))
by_month <- function(z) split(seq_len(nrow(z)),factor(format(z$date,"%Y-%m"),levels=months))
oi <- by_month(ordinary)
fi <- by_month(recent)
boot <- replicate(1999,{
  m <- sample(seq_along(months),replace=TRUE)
  benchmark(ordinary[unlist(oi[m]),],recent[unlist(fi[m]),])
})
bench <- cbind(estimate=benchmark(ordinary,recent),t(apply(boot,1,quantile,c(.025,.975))))
write.csv(bench,file.path(out,"equity_benchmark.csv"))
e$conf <- as.integer(is.finite(e$sf_pc))
for (split in c("conf","post2008","post2011")){
  e$group <- switch(split,conf=e$conf,post2008=as.integer(e$date>="2008-01-01"),post2011=as.integer(e$date>="2011-01-01"))
  controls <- if (split=="conf") "sf_me" else character()
  for (y in c("next_bp","through_log")){
    for (g in 0:1) record(paste(split,g,y),reformulate(c("ny",controls),y),subset(e,group==g))
    terms <- c("ny*group",if(split=="conf") "sf_me*group")
    record(paste(split,"difference",y),reformulate(terms,y),e,"ny:group")
  }
}
for (group in list(Treasury=c("DGS21","DGS101"),markets=c("SP5001","VIXCLS1"))){
  valid <- complete.cases(e[group])
  record(paste(group[1],"unconditional"),next_bp~ny,e[valid,])
  record(paste(group[1],"conditional"),reformulate(c("ny",group),"next_bp"),e[valid,])
}
cpi <- trimws(readLines("inputs/CPI_release_dates.txt",warn=FALSE))
cpi <- as.Date(cpi[grepl("^\\d{4}-\\d{2}-\\d{2}$",cpi)])
stopifnot(length(cpi)>300)
record("Exclude next CPI",next_bp~ny,subset(e,!after %in% cpi))
grades <- subset(e,is.finite(BAMLC0A1CAAA0+BAMLC0A1CAAA1+BAMLC0A4CBBB0+BAMLC0A4CBBB1))
grades$gap <- grades$BAMLC0A4CBBB1-grades$BAMLC0A1CAAA1
grades$cumgap <- grades$gap+grades$BAMLC0A4CBBB0-grades$BAMLC0A1CAAA0
for(y in c("BAMLC0A1CAAA1","BAMLC0A4CBBB1","gap","cumgap","next_bp"))
  record(paste("recent grade",y),reformulate("ny",y),grades)
# HC3-studentized Rademacher wild test imposing the zero-slope null.
wild <- function(y,z,B=9999){
  z <- z-mean(z)
  ss <- sum(z^2)
  lev <- 1/length(z)+z^2/ss
  stat <- function(y){
    b <- sum(z*y)/ss
    r <- y-mean(y)-b*z
    b/sqrt(sum((z*r/(1-lev))^2)/ss^2)
  }
  observed <- stat(y)
  null <- replicate(B,stat((y-mean(y))*sample(c(-1,1),length(y),replace=TRUE)))
  (1+sum(abs(null)>=abs(observed)))/(B+1)
}
robust <- list()
for (y in c("through_log","next_bp","through_bp")){
  v <- e[[y]]
  q <- quantile(v,c(.01,.99))
  e$win <- pmax(q[1],pmin(q[2],v))
  record(paste("winsorized",y),win~ny,e)
  loo <- sapply(seq_len(nrow(e)),function(k) coef(lm(v[-k]~e$ny[-k]))[2])
  fit <- lm(v~ny,e)
  med <- quantreg::rq(v~ny,e,tau=.5)
  robust[[y]] <- data.frame(outcome=y,zeros=sum(abs(v)<1e-9),excess_kurtosis=mean((v-mean(v))^4)/mean((v-mean(v))^2)^2-3,
    wild_p=wild(v,e$ny),median_slope=unname(coef(med)[2]),loo_min=min(loo),loo_max=max(loo),
    influential_date=e$date[which.max(cooks.distance(fit))])
}
write.csv(do.call(rbind,robust),file.path(out,"influence.csv"),row.names=FALSE)
results <- do.call(rbind,rows)
pdf(file.path(out,"cross_market.pdf"),width=7,height=3.2)
par(mfrow=c(1,3),mar=c(3.6,3.7,2.3,.7),mgp=c(2.1,.65,0))
for (j in seq_along(assets)){
  z <- results[results$test %in% paste("common",assets[j],c("day","later")),]
  plot(1:2,z$beta,ylim=range(c(0,z$lo,z$hi))*1.12,xlim=c(.65,2.35),xaxt="n",pch=19,xlab="",ylab=c("Basis points","Log return x 100","Index points")[j],main=c("Corporate OAS","S&P 500","VIX")[j],col="#185956")
  axis(1,1:2,c("Day","Next")); abline(h=0,lty=3)
  arrows(1:2,z$lo,1:2,z$hi,angle=90,code=3,length=.06,col="#185956")
}
dev.off()
pdf(file.path(out,"spread_diagnostics.pdf"),width=7,height=3.4)
par(mfrow=c(1,2),mar=c(4,4,2,1),mgp=c(2.5,.7,0))
fit <- lm(next_bp~ny,e)
plot(e$ny,e$next_bp,pch=16,col=adjustcolor("#22625f",.45),xlab="Non-yield shock (SD units)",ylab="Next-close OAS change (bp)")
abline(fit,col="#903f24",lwd=2)
k <- which.max(cooks.distance(fit))
text(e$ny[k],e$next_bp[k],format(e$date[k],"%d %b %Y"),pos=if(e$ny[k]>0) 2 else 4,cex=.7)
hist(e$next_bp,breaks=seq(floor(min(e$next_bp))-.5,ceiling(max(e$next_bp))+.5,1),main="",xlab="Next-close OAS change (bp)",ylab="Announcements",col="#568c86",border="white")
dev.off()
print(range(recent$date)); print(range(grades$date)); print(nrow(ordinary))
calendar <- function(path){
  lines <- trimws(readLines(path,warn=FALSE))
  dates <- as.Date(lines[grepl("^\\d{4}-\\d{2}-\\d{2}$",lines)])
  stopifnot(length(dates)>300)
  dates
}
releases <- unique(do.call(c,lapply(c("inputs/CPI_release_dates.txt",sprintf("inputs/release_%s.txt",c(46,50,53))),calendar)))
record("Exclude four next release calendars",next_bp~ny,subset(e,!after %in% releases))
# Compare meetings within the years when conferences were held selectively.
selective <- subset(e,date>="2011-04-27" & date<"2019-01-01")
record("Selective conference era difference",next_bp~ny*conf+sf_me*conf,selective,"ny:conf")
print(table(selective$conf))
record("Markets including announcement returns",next_bp~ny+SP5000+SP5001+VIXCLS0+VIXCLS1,recent)
# Six horizon-specific cumulative projections on the same announcement sample.
j <- match(e$date,d$date)
keep <- vapply(j,function(k) k+5<=nrow(d) && !any(d$date[(k+1):(k+5)] %in% all_dates),logical(1))
hs <- do.call(rbind,lapply(0:5,function(h){
  k <- j[keep]
  p <- e[keep,]
  p$change <- 100*log(d$spread[k+h]/d$spread[k-1])
  z <- hc(change~ny,p)
  q <- qt(1-.05/(2*6),nrow(p)-2)
  data.frame(h=h,t(z),family_lo=z["beta"]-q*z["se"],family_hi=z["beta"]+q*z["se"],row.names=NULL)
}))
write.csv(hs,file.path(out,"horizons.csv"),row.names=FALSE)
print(range(sapply(seq_len(nrow(grades)),function(k) coef(lm(gap~ny,grades[-k,]))[2])))
# Repeat the ordinary benchmark for the primary cumulative log-spread outcome.
ordinary$through_log <- 100*log(d$spread[match(ordinary$after,d$date)] /
                                 d$spread[match(ordinary$prev,d$date)])
draw <- replicate(1999,{
  m <- sample(seq_along(months),replace=TRUE)
  benchmark(ordinary[unlist(oi[m]),],recent[unlist(fi[m]),],"through_log")
})
write.csv(cbind(estimate=benchmark(ordinary,recent,"through_log"),
                t(apply(draw,1,quantile,c(.025,.975)))),
          file.path(out,"equity_benchmark_primary.csv"))
# Export the joined tables for a Stata cross-check without altering any source files.
write.csv(e,file.path(out,"review_events_private.csv"),row.names=FALSE,na="")
write.csv(ordinary,file.path(out,"ordinary_windows_private.csv"),row.names=FALSE,na="")
# The prospectus documents the index's standard pricing convention over this period.
clock <- subset(e,date>="2018-08-01")
clock$new_close <- as.integer(clock$date>="2023-12-01")
clock$timing_diff <- clock$next_bp-clock$day_bp
for (g in 0:1) record(paste("index convention",g),timing_diff~ny,clock[clock$new_close==g,])
record("index convention difference",timing_diff~ny*new_close,clock,"ny:new_close")
write.csv(do.call(rbind,rows),file.path(out,"review_models.csv"),row.names=FALSE)
pdf(file.path(out,"horizon_response.pdf"),width=6.8,height=3)
par(mar=c(4,4.4,1,1),mgp=c(2.6,.75,0))
plot(hs$h,hs$beta,ylim=range(hs$family_lo,hs$family_hi)*1.1,xaxt="n",pch=19,
     xlab="Reported closes after the announcement",ylab="Cumulative OAS (log points)",col="#185956")
axis(1,0:5); abline(h=0,lty=3)
segments(hs$h,hs$family_lo,hs$h,hs$family_hi,col="grey60",lwd=1.4)
segments(hs$h,hs$lo,hs$h,hs$hi,col="#185956",lwd=4)
points(hs$h,hs$beta,pch=21,bg="white",col="#185956")
dev.off()
