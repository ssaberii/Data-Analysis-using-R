# return levels for the GEV distribution

quantiles.gev <- function(p,mu,sigma,xi){
  if(xi != 0){
    x <- mu+(sigma/xi)*((-log(p))^(-xi)-1)
  } else {
    x <- mu-sigma*log(-log(p))
  }
  return(x)
}

mu <- 1
sigma <- 1
xi <- -0.2

RP <- seq(1.1,30,by=0.1)
p <- 1-(1/RP)
RL <- quantiles.gev(p,mu,sigma,xi)
plot(RP,RL,log="x",type="l",col="red",
     main="GEV distribution",
     xlab="return period",
     ylab="return level",ylim=c(0,8))

xi <- 0.2
RL <- quantiles.gev(p,mu,sigma,xi)
lines(RP,RL,col="blue")

xi <- 0
RL <- quantiles.gev(p,mu,sigma,xi)
lines(RP,RL,col="green")

# return levels for the GP distribution

quantiles.gp <- function(p,tau,xi,u,eta){
  if(xi != 0){
    x <- u+(tau/xi)*(((1-p)/eta)^(-xi)-1)
  } else {
    x <- u-tau*log((1-p)/eta)
  }
  return(x)
}

tau <- 0.5
xi <- -0.2
u <- 0
eta <- 0.05
nb <- 365

RP <- seq(1,30,by=0.1)
p <- 1-(1/(nb*RP))
RL <-quantiles.gp(p,tau,xi,u,eta)
plot(RP,RL,log="x",type="l",col="red",
     main="GP distribution",
     xlab="return period",
     ylab="return level",ylim=c(0,8))

xi <- 0.2
RL <-quantiles.gp(p,tau,xi,u,eta)
lines(RP,RL,col="blue")

xi <- 0
RL <-quantiles.gp(p,tau,xi,u,eta)
lines(RP,RL,col="green")

