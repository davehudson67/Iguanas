# Calendar-specific Gompertz slopes: b_y = b * exp(betaFeedRate * feed_y).
# Exactly integrated on each calendar segment, conditional on delayed entry.
# Final calendar values held fixed only for the right-censored latent tail.
dGompertzCalendarFeedRate <- nimbleFunction(
  run = function(x=double(0), a10=double(0), b=double(0), tB=double(0),
    lowerBound=double(0), feed=double(1), matthew=double(1),
    betaFeed=double(0), betaFeedRate=double(0), betaMatthew=double(0),
    sitePeriodSlope=double(0), Origin=double(0), periodRefYear=double(0),
    tMax=integer(0), log=integer(0, default=0)) {
    returnType(double(0))
    if(a10 <= 0 | b <= 0 | lowerBound < 0 | tMax < 1) return(NaN)
    if(x < lowerBound) {
      if(log) return(-Inf)
      return(0.0)
    }
    cur <- tB + lowerBound
    end <- tB + x
    H <- 0.0
    while(cur < end) {
      j <- floor(cur)
      if(j < 1) j <- 1
      if(j > tMax) j <- tMax
      nxt <- end
      if(cur < tMax + 1.0 & floor(cur)+1.0 < end) nxt <- floor(cur)+1.0
      bs <- b * exp(betaFeedRate * feed[j])
      eta <- betaFeed*feed[j] + betaMatthew*matthew[j] +
        sitePeriodSlope*(Origin+j-1.0-periodRefYear)/10.0
      h0 <- a10 * exp(eta + bs*(cur-tB-10.0))
      H <- H + h0 * (exp(bs*(nxt-cur))-1.0)/bs
      cur <- nxt
    }
    j <- floor(end)
    if(j < 1) j <- 1
    if(j > tMax) j <- tMax
    bs <- b * exp(betaFeedRate * feed[j])
    eta <- betaFeed*feed[j] + betaMatthew*matthew[j] +
      sitePeriodSlope*(Origin+j-1.0-periodRefYear)/10.0
    lp <- log(a10) + bs*(x-10.0) + eta - H
    if(log) return(lp)
    return(exp(lp))
  }
)

rGompertzCalendarFeedRate <- nimbleFunction(
  run = function(n=integer(0), a10=double(0), b=double(0), tB=double(0),
    lowerBound=double(0), feed=double(1), matthew=double(1),
    betaFeed=double(0), betaFeedRate=double(0), betaMatthew=double(0),
    sitePeriodSlope=double(0), Origin=double(0), periodRefYear=double(0),
    tMax=integer(0)) {
    returnType(double(0))
    if(a10 <= 0 | b <= 0 | lowerBound < 0 | tMax < 1) return(NaN)
    rem <- rexp(1, rate=1.0)
    cur <- tB+lowerBound
    while(cur < tMax+1.0) {
      j <- floor(cur)
      if(j < 1) j <- 1
      if(j > tMax) j <- tMax
      nxt <- floor(cur)+1.0
      bs <- b*exp(betaFeedRate*feed[j])
      eta <- betaFeed*feed[j]+betaMatthew*matthew[j]+
        sitePeriodSlope*(Origin+j-1.0-periodRefYear)/10.0
      h0 <- a10*exp(eta+bs*(cur-tB-10.0))
      H <- h0*(exp(bs*(nxt-cur))-1.0)/bs
      if(rem <= H) return(cur-tB + log(1.0+rem*bs/h0)/bs)
      rem <- rem-H
      cur <- nxt
    }
    j <- tMax
    bs <- b*exp(betaFeedRate*feed[j])
    eta <- betaFeed*feed[j]+betaMatthew*matthew[j]+
      sitePeriodSlope*(Origin+j-1.0-periodRefYear)/10.0
    h0 <- a10*exp(eta+bs*(cur-tB-10.0))
    return(cur-tB + log(1.0+rem*bs/h0)/bs)
  }
)
registerDistributions(list(dGompertzCalendarFeedRate=list(
  BUGSdist="dGompertzCalendarFeedRate(a10,b,tB,lowerBound,feed,matthew,betaFeed,betaFeedRate,betaMatthew,sitePeriodSlope,Origin,periodRefYear,tMax)",
  Rdist="dGompertzCalendarFeedRate(a10,b,tB,lowerBound,feed,matthew,betaFeed,betaFeedRate,betaMatthew,sitePeriodSlope,Origin,periodRefYear,tMax)",
  types=c("value = double(0)", "a10 = double(0)", "b = double(0)", "tB = double(0)",
    "lowerBound = double(0)", "feed = double(1)", "matthew = double(1)",
    "betaFeed = double(0)", "betaFeedRate = double(0)", "betaMatthew = double(0)",
    "sitePeriodSlope = double(0)", "Origin = double(0)", "periodRefYear = double(0)",
    "tMax = integer(0)"),
  pqAvail=FALSE, range=c(0,Inf))))
