library(CASdatasets)
data(danishuni)

# Annual maxima

danish.claim <- danishuni[,2]
years <- as.numeric((substr(danishuni[,1],1,4)))
danish.max <- aggregate(danish.claim,by=list(years),max,na.rm=TRUE)[,2]

# q-q plot GEV distribution

quantiles.gev <- function(p,mu,sigma,xi){
  if(xi != 0) mu+(sigma/xi)*((-log(p))^(-xi)-1)
  else mu-sigma*log(-log(p))
}

qqplot.gev <- function(data,mu,sigma,xi){
  x <- sort(data)
  n <- length(data)
  y <- quantiles.gev(1:n/(n+1),mu,sigma,xi)
  xlim <- range(x)
  ylim <- range(y)
  plot(x,y,xlab="Sample quantiles",
       ylab="Fitted quantiles",xlim=xlim,ylim=ylim)
  abline(0,1,col="grey")
}


mu <- 37.793407
sigma <- 28.935852
xi <- 0.638402
qqplot.gev(danish.max,mu,sigma,xi)

# Exceedances above the threshold u=10

u <- 10
danish.exc <- danishuni[danishuni[,2]>u,2]

# q-q plot GP distribution

quantiles.gp <- function(p,tau,xi,u,eta){
  if(xi != 0) u+(tau/xi)*(((1-p)/eta)^(-xi)-1)
  else u-tau*log((1-p)/eta)
}

qqplot.gp <- function(data,tau,xi,u){
  x <- sort(data)
  m <- length(data)
  y <- quantiles.gp(1:m/(m+1),tau,xi,u,1)
  xlim <- range(x)
  ylim <- range(y)
  plot(x,y,xlab="Sample quantiles",
       ylab="Fitted quantiles",xlim=xlim,ylim=ylim)
  abline(0,1,col="grey")
}

tau <- 6.9754658
xi <- 0.4969865
qqplot.gp(danish.exc,tau,xi,u)

# p-p plot GP distribution

F.gp <- function(x,tau,xi,u){
  if(xi != 0) 1-(1+xi*(x-u)/tau)^(-1/xi)
  else 1-exp(-(x-u)/tau)
}

ppplot.gp <- function(data,tau,xi,u){
  excess <- sort(data)
  m <- length(data)
  x <- 1:m/(m+1)
  y <- F.gp(excess,tau,xi,u)
  xlim <- range(x)
  ylim <- range(y)
  plot(x,y,xlab="Empirical probabilities",
       ylab="Fitted probabilities",xlim=xlim,ylim=ylim)
  abline(0,1,col="grey")
}

ppplot.gp(danish.exc,tau,xi,u)

# return level plot

nb <- 365
m <- length(danish.exc)
n <- length(danish.claim)
eta <- m/n

rp <- seq(((1/nb)+0.1),100,by=0.1)
p <- 1-(1/(nb*rp))
rl <-quantiles.gp(p,tau,xi,u,eta)
plot(rp,rl,log="x",type="l",col="red",
     main="GP distribution",
     xlab="return period",
     ylab="return level")
points((m+1)/(nb*eta*m:1),sort(danish.exc))
