# Run from the package folder after run_all.R builds the event audit.
# Daily unadjusted price index, symbol ^GSPC, Yahoo Finance chart endpoint.
set.seed(3802)
out <- "results"
raw <- jsonlite::fromJSON("inputs/GSPC.json",simplifyVector=FALSE)$chart$result[[1]]
stopifnot(raw$meta$symbol=="^GSPC")
ts <- as.POSIXct(unlist(raw$timestamp),origin="1970-01-01",tz="UTC")
sp <- data.frame(date=as.Date(ts,tz="America/New_York"),
                 px=vapply(raw$indicators$quote[[1]]$close,function(v) if(is.null(v)) NA_real_ else v,numeric(1)))
stopifnot(!anyDuplicated(sp$date),all(sp$px>0,na.rm=TRUE))
fred <- read.csv(unz("inputs/FRED_timing.zip","daily,_close.csv"))
over <- na.omit(merge(sp,fred,by.x="date",by.y="observation_date"))
r1 <- diff(log(over$px))*100
r2 <- diff(log(over$SP500))*100
print(c(overlap=nrow(over),max_level_difference=max(abs(over$px-over$SP500)),return_correlation=cor(r1,r2),max_return_difference=max(abs(r1-r2))))
d <- read.csv("inputs/BAMLC0A0CM.csv",na.strings=c("","."))
names(d) <- c("date","spread")
d$date <- as.Date(d$date)
d <- subset(d,is.finite(spread) & as.POSIXlt(date)$wday %in% 1:5)
d <- d[order(d$date),]
vix <- read.csv(unz("inputs/FRED_DAAA_DBAA_VIXCLS.zip","daily,_close.csv"))
d$stock <- 100*log(sp$px[match(d$date,sp$date)])
d$vix <- vix$VIXCLS[match(d$date,as.Date(vix$observation_date))]
a <- read.csv(file.path(out,"event_audit.csv"))
a$date <- as.Date(a$date)
k <- 2:(nrow(d)-1)
z <- data.frame(date=d$date[k],prev=d$date[k-1],after=d$date[k+1])
for(v in c("spread","stock","vix")){
  series <- d[[v]]*if(v=="spread") 100 else 1
  z[[paste0(v,0)]] <- series[k]-series[k-1]
  z[[paste0(v,1)]] <- series[k+1]-series[k]
}
z$cumulative <- 100*log(d$spread[k+1]/d$spread[k-1])
events <- merge(subset(a,status=="complete"),z,by="date")
ok <- complete.cases(events[c("stock0","stock1","vix0","vix1")])
print(events[!ok,c("date","prev","after")])
matched <- events[ok,]
ordinary <- subset(z,after-prev==2 & !prev %in% a$date & !date %in% a$date & !after %in% a$date &
                       is.finite(stock0+stock1+vix0+vix1))
slope <- function(y,x) sum((x-mean(x))*(y-mean(y)))/sum((x-mean(x))^2)
estimate <- function(o,f){
  X <- cbind(1,o$stock0,o$stock1)
  b <- lm.fit(X,cbind(o$spread1,o$cumulative))$coefficients
  equity <- c(slope(f$stock0,f$ny),slope(f$stock1,f$ny))
  panel <- function(y,weight){
    contributions <- weight*equity
    obs <- slope(y,f$ny)
    c(lag=contributions[1],contemp=contributions[2],pred=sum(contributions),obs=obs,gap=obs-sum(contributions))
  }
  # One ordinary one-day scale per asset pools both equally long intervals.
  timing <- sapply(c("spread","stock","vix"),function(v){
    v0 <- paste0(v,0); v1 <- paste0(v,1)
    direction <- if(v=="stock") 1 else -1
    direction*slope(f[[v1]]-f[[v0]],f$ny)/sd(c(o[[v0]],o[[v1]]))
  })
  c(panel(f$spread1,b[-1,1]),setNames(panel(f$cumulative,b[-1,2]),paste0("log_",c("lag","contemp","pred","obs","gap"))),
    lag_beta=b[2,1],current_beta=b[3,1],stock0=equity[1],stock1=equity[2],vix0=slope(f$vix0,f$ny),vix1=slope(f$vix1,f$ny),
    spread0=slope(f$spread0,f$ny),timing,credit_equity=unname(timing[1]-timing[2]),credit_vix=unname(timing[1]-timing[3]))
}
summary_draw <- function(point,draw){
  ci <- t(apply(draw,1,quantile,c(.025,.975)))
  data.frame(term=names(point),estimate=unname(point),lo=ci[,1],hi=ci[,2],se=apply(draw,1,sd),row.names=NULL)
}
results <- list()
for (period in c("Full","Recent")){
  f <- if(period=="Recent") subset(matched,date>="2016-12-14") else matched
  o <- subset(ordinary,date>=min(f$date) & date<=max(f$date))
  months <- sort(unique(format(c(o$date,f$date),"%Y-%m")))
  idx <- function(x) split(seq_len(nrow(x)),factor(format(x$date,"%Y-%m"),levels=months))
  oi <- idx(o); fi <- idx(f)
  sims <- replicate(3999,{
    j <- sample(seq_along(months),replace=TRUE)
    estimate(o[unlist(oi[j]),],f[unlist(fi[j]),])
  })
  results[[period]] <- data.frame(period,events=nrow(f),ordinary=nrow(o),summary_draw(estimate(o,f),sims))
}
res <- do.call(rbind,results)
write.csv(res,file.path(out,"equity_extension.csv"),row.names=FALSE)
# Compare the ordinary slopes in the documented index period. Exclude crossing windows.
cut <- as.Date("2023-12-01")
oo <- subset(ordinary,prev>=as.Date("2018-08-01") & after<=max(matched$after) & (after<cut | prev>=cut))
lag_fit <- function(z) unname(lm.fit(cbind(1,z$stock0,z$stock1),z$spread1)$coefficients[2])
regimes <- split(oo,oo$prev>=cut)
reg_draw <- function(z){
  id <- split(seq_len(nrow(z)),format(z$date,"%Y-%m"))
  replicate(3999,lag_fit(z[unlist(id[sample(seq_along(id),replace=TRUE)]),]))
}
reg_sim <- lapply(regimes,reg_draw)
pre <- lag_fit(regimes[[1]]); post <- lag_fit(regimes[[2]])
rr <- summary_draw(c(pre=pre,post=post,difference=post-pre),rbind(reg_sim[[1]],reg_sim[[2]],reg_sim[[2]]-reg_sim[[1]]))
rr$n <- c(nrow(regimes[[1]]),nrow(regimes[[2]]),nrow(oo))
write.csv(rr,file.path(out,"ordinary_cutoff.csv"),row.names=FALSE)
# Pairs bootstrap by announcement for exploratory conditional quantile slopes.
qs <- list()
for(y in c("through_log","next_bp")){
  X <- cbind(1,events$ny)
  v <- events[[y]]
  for(tau in c(.25,.5,.75)){
    fitq <- function(k) unname(quantreg::rq.fit.br(X[k,,drop=FALSE],v[k],tau=tau)$coefficients[2])
    sims <- replicate(1999,suppressWarnings(fitq(sample.int(nrow(X),replace=TRUE))))
    qs[[length(qs)+1L]] <- data.frame(y,tau,beta=fitq(seq_len(nrow(X))),lo=quantile(sims,.025),hi=quantile(sims,.975))
  }
}
write.csv(do.call(rbind,qs),file.path(out,"conditional_quantiles.csv"),row.names=FALSE)
X <- model.matrix(~ny+stock0+stock1+vix0+vix1,matched)
fit <- lm.fit(X,matched$spread1)
inv <- solve(crossprod(X))
lev <- rowSums((X%*%inv)*X)
se <- sqrt(diag(inv%*%crossprod(X*as.numeric(fit$residuals/(1-lev)))%*%inv))[2]
print(c(full_conditional=unname(fit$coefficients[2]),se=unname(se)))
# Report whether the largest overlap discrepancy falls on a matched event window.
j <- which.max(abs(r1-r2))+1L
print(data.frame(date=over$date[j],return_diff=r1[j-1]-r2[j-1],
                 event_endpoint=over$date[j] %in% c(matched$date,matched$after,matched$prev)))
# Plot the paired timing estimands on the same scale.
pdf(file.path(out,"paired_timing.pdf"),width=6.4,height=2.55)
par(mar=c(4,8,1,1),mgp=c(2.5,.65,0))
g <- subset(res,period=="Full" & term %in% c("credit_equity","credit_vix"))
plot(g$estimate,2:1,xlim=c(-.08,1.13),ylim=c(.5,2.5),yaxt="n",ylab="",
     xlab="Difference in timing slopes (ordinary daily standard deviations)",pch=19,col="#185956")
axis(2,2:1,c("Credit less equity","Credit less VIX"),las=1,tick=FALSE)
abline(v=0,lty=3); arrows(g$lo,2:1,g$hi,2:1,angle=90,code=3,length=.065,col="#185956")
dev.off()
# Apply the same ordinary daily return model to both event intervals.
# Before the announcement the lag is the stock return ending at the prior close.
prices <- subset(sp,is.finite(px))
lag_returns <- c(NA,diff(100*log(prices$px)))
matched$lag0 <- lag_returns[match(matched$prev,prices$date)]
stopifnot(all(is.finite(matched$lag0)))
k <- match(ordinary$date,d$date)
ordinary$log1 <- 100*log(d$spread[k+1]/d$spread[k])
three <- function(o,f){
  weights <- lm.fit(cbind(1,o$stock0,o$stock1),cbind(o$spread1,o$log1))$coefficients[-1,,drop=FALSE]
  stock <- vapply(f[c("lag0","stock0","stock1")],slope,numeric(1),x=f$ny)
  predicted <- rbind(stock[1:2],stock[2:3]) %*% weights
  observed <- matrix(vapply(f[c("day_bp","next_bp","day_log","next_log")],slope,numeric(1),x=f$ny),2)
  values <- cbind(as.vector(observed),as.vector(predicted),as.vector(observed-predicted))
  rbind(values[1:2,],colSums(values[1:2,]),values[3:4,],colSums(values[3:4,]))
}
set.seed(3803)
panels <- lapply(c("Full","Recent"),function(period){
  f <- if(period=="Full") matched else subset(matched,date>="2016-12-14")
  o <- subset(ordinary,date>=min(f$date) & date<=max(f$date))
  months <- sort(unique(format(c(o$date,f$date),"%Y-%m")))
  idx <- function(x) split(seq_len(nrow(x)),factor(format(x$date,"%Y-%m"),levels=months))
  oi <- idx(o); fi <- idx(f)
  draws <- replicate(3999,{
    j <- sample(seq_along(months),replace=TRUE)
    three(o[unlist(oi[j]),],f[unlist(fi[j]),])[,3]
  })
  value <- three(o,f)
  data.frame(period,n=nrow(f),unit=rep(c("bp","log"),each=3),window=rep(c("Day","Following","Cumulative"),2),
    observed=value[,1],predicted=value[,2],gap=value[,3],lo=apply(draws,1,quantile,.025),hi=apply(draws,1,quantile,.975))
})
write.csv(do.call(rbind,panels),file.path(out,"three_windows.csv"),row.names=FALSE)
