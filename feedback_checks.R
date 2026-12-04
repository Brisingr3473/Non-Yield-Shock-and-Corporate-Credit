# Rscript feedback_checks.R inputs/BAMLC0A0CM.csv inputs/Boehm_Kroner_NonYieldShock.xlsx
# Optional third input: shocks_fed_jk_t.csv
# Optional FRED inputs: one combined CSV, the FRED ZIP, or three CSVs (DAAA, DBAA, VIXCLS).
args <- commandArgs(TRUE)
stopifnot(length(args) %in% c(2:4,6))
raw <- read.csv(args[1], na.strings=c("", ".", "NA"))
d <- data.frame(date=as.Date(raw$observation_date), bp=100*raw$BAMLC0A0CM)
d <- subset(d, as.POSIXlt(date)$wday %in% 1:5 & is.finite(bp))
d <- d[order(d$date),]
stopifnot(!anyDuplicated(d$date), all(d$bp>0))
w <- readxl::read_excel(args[2],sheet="Data")
e <- data.frame(date=as.Date(w$Date_Daily,tz="UTC"),ny=w$Fed_NonYield_Shock)
stopifnot(!anyDuplicated(e$date))
i <- match(e$date,d$date)
e <- e[!is.na(i) & i>1 & i<nrow(d),]
i <- match(e$date,d$date)
e$initial <- d$bp[i-1]
e$high <- as.integer(e$initial>median(e$initial))
e$state <- as.numeric(scale(log(e$initial)))
e$next_bp <- d$bp[i+1]-d$bp[i]
e$cum_bp <- d$bp[i+1]-d$bp[i-1]
e$cum_log <- 100*log(d$bp[i+1]/d$bp[i-1])
hc3 <- function(formula,data,terms){
  m <- lm(formula,data)
  x <- model.matrix(m)
  bread <- solve(crossprod(x))
  v <- bread %*% crossprod(x*(resid(m)/(1-hatvalues(m)))) %*% bread
  b <- coef(m)[terms]; se <- sqrt(diag(v))[terms]
  q <- qt(.975,df.residual(m))
  data.frame(n=nobs(m),beta=b,se=se,lo=b-q*se,hi=b+q*se)
}
print(summary(e$initial))
print(sd(e$initial))
# Ordinary changes use identical weekday sequences and exclude windows
# touching any announcement in the source workbook.
ix <- 2:(nrow(d)-1)
event_dates <- as.Date(w$Date_Daily,tz="UTC")
ix <- ix[d$date[ix]>=min(e$date) & d$date[ix]<=max(e$date) &
         !d$date[ix-1] %in% event_dates & !d$date[ix] %in% event_dates &
         !d$date[ix+1] %in% event_dates &
         as.integer(d$date[ix+1]-d$date[ix-1])==2]
ordinary <- data.frame(high=as.integer(d$bp[ix-1]>median(e$initial)),
  next_bp=d$bp[ix+1]-d$bp[ix],cum_bp=d$bp[ix+1]-d$bp[ix-1],
  cum_log=100*log(d$bp[ix+1]/d$bp[ix-1]))
ordinary_sd <- aggregate(cbind(next_bp,cum_bp,cum_log)~high,ordinary,sd)
print(ordinary_sd)
print(table(ordinary$high))
print(table(e$high))
for(y in c("next_bp","cum_bp","cum_log")){
  print(y)
  print(hc3(reformulate("ny*state",y),e,c("ny","ny:state")))
  for(h in 0:1){
    fit <- hc3(reformulate("ny",y),subset(e,high==h),"ny")
    print(cbind(state=h,fit,normalized=fit$beta/ordinary_sd[ordinary_sd$high==h,y]))
  }
  print(hc3(reformulate("ny*high",y),e,"ny:high"))
  e$normalized <- e[[y]]/ordinary_sd[[y]][match(e$high,ordinary_sd$high)]
  print(hc3(normalized~ny*high,e,c("ny","ny:high")))
}
# Use identical events through horizon five and exclude windows with another
# recorded FOMC announcement between the current and fifth following quote.
valid <- i+5<=nrow(d)
overlap <- vapply(seq_along(i),function(j){
  any(event_dates>e$date[j] & event_dates<=d$date[i[j]+5])
},logical(1))
p <- e[valid & !overlap,]
j <- i[valid & !overlap]
for(h in c(0,1,2,3,5)){
  p$bp <- d$bp[j+h]-d$bp[j-1]
  p$log <- 100*log(d$bp[j+h]/d$bp[j-1])
  print(rbind(cbind(h=h,unit="bp",hc3(bp~ny,p,"ny")),
              cbind(h=h,unit="log",hc3(log~ny,p,"ny"))))
}
if(length(args)>=3){
  k <- read.csv(args[3],na.strings=c("","NA","NaN"))
  k <- k[order(k$start),]
  k$date <- as.Date(substr(k$start,1,10))
  k <- k[!duplicated(k$date) & !is.na(k$SP500),]
  j <- merge(e,k[c("date","MP_median","CBI_median")],by="date")
  j$mp <- as.numeric(scale(j$MP_median))
  j$cbi <- as.numeric(scale(j$CBI_median))
  for(y in c("next_bp","cum_log"))
    print(cbind(outcome=y,hc3(reformulate(c("ny","mp","cbi"),y),j,c("ny","mp","cbi"))))
}

# NBER recession months: month after peak through trough month.
recession <- function(date){
  month <- format(date,"%Y-%m")
  (month>="2001-04" & month<="2001-11") |
    (month>="2008-01" & month<="2009-06") |
    (month>="2020-03" & month<="2020-04")
}
gfc <- function(date) format(date,"%Y-%m") >= "2008-01" &
  format(date,"%Y-%m") <= "2009-06"
e$state_date <- d$date[i-1]
e$rec <- as.integer(recession(e$state_date))
# Assign the same pre-event calendar convention in both samples.
ordinary$date <- d$date[ix]
ordinary$state_date <- d$date[ix-1]
ordinary$rec <- as.integer(recession(ordinary$state_date))
cat("\nBusiness-cycle checks\n")
for(omit in c(FALSE,TRUE)){
  ee <- if(omit) subset(e,!gfc(state_date)) else e
  oo <- if(omit) subset(ordinary,!gfc(state_date)) else ordinary
  cat("\nOmit 2007–09 recession:", omit, "\n")
  print(table(ee$rec))
  for(y in c("next_bp","cum_log")){
    sigma <- as.numeric(tapply(oo[[y]],oo$rec,sd))
    cat("\n",y," non-FOMC SDs\n",sep="")
    print(sigma)
    for(state in 0:1){
      fit <- hc3(reformulate("ny",y),ee[ee$rec==state,],"ny")
      print(cbind(recession=state,fit,scaled_beta=fit$beta/sigma[state+1]))
    }
    print(hc3(reformulate("ny*rec",y),ee,"ny:rec"))
    ee$scaled <- ee[[y]]/sigma[ee$rec+1]
    print(hc3(scaled~ny*rec,ee,"ny:rec"))
  }
}

cat("\nShock sign asymmetry (continuous at zero)\n")
e$ny_negative <- pmin(e$ny,0)
for(y in c("next_bp","cum_log")){
  cat(y,"\n")
  print(hc3(reformulate(c("ny","ny_negative"),y),e,c("ny","ny_negative")))
  e$ny_positive <- pmax(e$ny,0)
  print(hc3(reformulate(c("ny_positive","ny_negative"),y),e,"ny_negative"))
}

if(length(args)>=4){
  read_fred <- function(path){
    f <- read.csv(path,na.strings=c("",".","NA"))
    names(f) <- tolower(names(f))
    stopifnot(names(f)[1] %in% c("observation_date","date"))
    names(f)[1] <- "date"
    f$date <- as.Date(f$date)
    stopifnot(!anyNA(f$date), !anyDuplicated(f$date))
    f
  }
  fred_paths <- args[4:length(args)]
  if(length(fred_paths)==1 && identical(readBin(fred_paths,"raw",4),as.raw(c(80,75,3,4)))){
    folder <- tempfile()
    dir.create(folder)
    fread_names <- unzip(fred_paths,list=TRUE)$Name
    fred_paths <- unzip(fred_paths,files=grep("^daily.*[.]csv$",fread_names,value=TRUE),exdir=folder)
  }
  f <- Reduce(function(x,y) merge(x,y,by="date",all=TRUE),lapply(fred_paths,read_fred))
  stopifnot(all(c("daaa","dbaa","vixcls") %in% names(f)))
  e$vix <- f$vixcls[match(d$date[i-1],f$date)]
  v <- subset(e,is.finite(vix))
  v$vix_std <- as.numeric(scale(log(v$vix)))
  cat("\nPrior-close log VIX interaction\n")
  for(y in c("next_bp","cum_log")){
    cat(y,"\n")
    print(hc3(reformulate("ny*vix_std",y),v,c("ny","ny:vix_std")))
  }
  # Use the same three endpoint dates for both yields and the OAS sample.
  fa <- function(series,offset) f[[series]][match(d$date[i+offset],f$date)]
  m <- e
  m$aaa_next <- 100*(fa("daaa",1)-fa("daaa",0))
  m$baa_next <- 100*(fa("dbaa",1)-fa("dbaa",0))
  m$aaa_cum <- 100*(fa("daaa",1)-fa("daaa",-1))
  m$baa_cum <- 100*(fa("dbaa",1)-fa("dbaa",-1))
  m <- m[complete.cases(m[c("aaa_next","baa_next","aaa_cum","baa_cum")]),]
  m$gap_next <- m$baa_next-m$aaa_next
  m$gap_cum <- m$baa_cum-m$aaa_cum
  cat("\nMoody's AAA / BAA yields and BAA minus AAA yield spread (bp)\n")
  for(y in c("aaa_next","baa_next","gap_next","aaa_cum","baa_cum","gap_cum")){
    cat(y,"\n")
    print(hc3(reformulate("ny",y),m,"ny"))
  }
}
