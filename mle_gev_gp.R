library(CASdatasets)
data(danishuni)

# Annual maxima

danish.claim <- danishuni[,2]
years <- as.numeric((substr(danishuni[,1],1,4)))
danish.max <- aggregate(danish.claim,by=list(years),max,na.rm=TRUE)[,2]

# negative loglikelihood for the generalized extreme value distribution

nllik.gev <- function(par,data){
  mu <- par[1]
  sigma <- par[2]
  xi <- par[3]
  if((sigma<0)|(xi<=-1)) return(1e6)
  n <- length(data)
  if(xi==0){
    x <- (n*log(sigma)+sum((data-mu)/sigma)+
          sum(exp(-(data-mu)/sigma)))
    return(x)
  } else {
    if(any((1+xi*(data-mu)/sigma)<=0)) return(1e6)
    x <- (n*log(sigma)+(1+1/xi)*sum(log(1+xi*(data-mu)/sigma))+
          sum((1+xi*(data-mu)/sigma)^(-1/xi)))
    return(x)
  }
}

# MLE for a generalized extreme value model

sigma.start <- sqrt(6)*sd(danish.max)/pi
mu.start <- mean(danish.max)+digamma(1)*sigma.start
fit.gev <- nlm(nllik.gev,c(mu.start,sigma.start,0),
               hessian=TRUE,data=danish.max)
fit.gev

st.errors.gev <- sqrt(diag(solve(fit.gev$hessian)))

MLE.gev <- data.frame(Parameters=c("mu","sigma","xi"),
                      Estimates=fit.gev$estimate,
                      St.errors=st.errors.gev)
MLE.gev

# Exceedances above the threshold u=10

u <- 10
danish.exc <- danishuni[danishuni[,2]>u,2]

# negative loglikelihood for the generalized Pareto distribution

nllik.gp <- function(par,u,data){
  tau <- par[1]
  xi <- par[2]
  if((tau<=0)|(xi<(-1))) return(1e6)
  m <- length(data)
  if(xi==0){
    x <- m*log(tau)+sum(data-u)/tau
    return(x)
  } else {
    if(any((1+xi*(data-u)/tau)<=0)) return(1e6)
    x <- m*log(tau)+(1+1/xi)*sum(log(1+xi*(data-u)/tau))
    return(x)
  }
}

# MLE for a generalized Pareto model

tau.start <- mean(danish.exc)-u
fit.gp <- nlm(nllik.gp,c(tau.start,0),u=u,hessian=TRUE,data=danish.exc)
fit.gp

st.errors.gp <- sqrt(diag(solve(fit.gp$hessian)))

MLE.gp <- data.frame(Parameters=c("tau","xi"),
                     Estimates=fit.gp$estimate,
                     St.errors=st.errors.gp)
MLE.gp
