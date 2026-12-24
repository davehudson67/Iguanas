library(nimble)
source("Distributions/Dist_GompertzCalendarLT_V2.R")
source("Distributions/Dist_GompertzCalendarFeedRate.R")
set.seed(20261224)
a10 <- .023; b <- .06; tB <- 2.3; lowerBound <- 4.2
tMax <- 30L; Origin <- 1990; periodRefYear <- 2010
feed <- as.numeric(seq_len(tMax)%in% 12:20)
matthew <- as.numeric(seq_len(tMax)%in% 27:30)
betaFeed <- .65; betaMatthew <- -.12; sitePeriodSlope <- .08
old <- function(x) dGompertzCalendarLT(x,a10,b,tB,lowerBound,feed,matthew,
  betaFeed,betaMatthew,sitePeriodSlope,Origin,periodRefYear,tMax,log=1L)
new <- function(x,k) dGompertzCalendarFeedRate(x,a10,b,tB,lowerBound,feed,matthew,
  betaFeed,k,betaMatthew,sitePeriodSlope,Origin,periodRefYear,tMax,log=1L)
haz <- function(x,k) {
  j <- pmax(1,pmin(tMax,floor(tB+x)))
  a10*exp(betaFeed*feed[j] + betaMatthew*matthew[j] +
    sitePeriodSlope*(Origin+j-1-periodRefYear)/10+b*exp(k*feed[j])*(x-10))
}
H <- function(x,k) {
  breaks <- sort(unique(c(lowerBound,x,seq(ceiling(tB+lowerBound),floor(tB+x))-tB)))
  breaks <- breaks[breaks>=lowerBound & breaks<=x]
  sum(vapply(seq_len(length(breaks)-1L),function(i)
    integrate(function(z) haz(z,k),breaks[i],breaks[i+1],rel.tol=1e-9)$value,numeric(1)))
}
for(x in c(5,9.2,11.5,18,28,40,55)) {
  stopifnot(isTRUE(all.equal(old(x),new(x,0),tolerance=1e-9)))
  for(k in c(-.5,.5)) stopifnot(isTRUE(all.equal(new(x,k),log(haz(x,k))-H(x,k),tolerance=1e-8)))
}
stopifnot(is.infinite(new(lowerBound-.1,.4)),new(lowerBound-.1,.4)<0)
for(k in c(-.5,0,.5)) {
  draws <- replicate(1000,rGompertzCalendarFeedRate(1L,a10,b,tB,lowerBound,feed,matthew,
    betaFeed,k,betaMatthew,sitePeriodSlope,Origin,periodRefYear,tMax))
  stopifnot(all(is.finite(draws)),all(draws>=lowerBound))
  for(x in c(10,20,35)) stopifnot(abs(mean(draws<=x)-(1-exp(-H(x,k))))<.07)
}
cat("DISTRIBUTION TESTS PASSED: baseline equivalence, numerical integration, inverse simulation.\n")
