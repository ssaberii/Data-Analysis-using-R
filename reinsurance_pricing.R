library(CASdatasets)
data("ushustormloss")

base <- ushustormloss

TB <- table(base$Year)
years <- as.numeric(names(TB))
counts <- as.numeric(TB)
years0 <- (1900:2005)[which(!(1900:2005)%in%years)]
db <- data.frame(years=c(years,years0),counts=c(counts,rep(0,length(years0))))

reg <- glm(counts~years,data=db,family=poisson(link="identity"),
          start=lm(counts~years,data=db)$coefficients)
summary(reg)


plot(years,counts,type="h",ylim=c(0,6),xlim=c(1900,2020))
cpred <- predict(reg,newdata = data.frame(years=1890:2030),type="response")
lines(1890:2030,cpred,lwd=2)

u <- 0.5
exceedances <- (base$Normalized.CL05/1e9/20)[base$Normalized.CL05/1e9/20>u]
exceedances

tau.start <- mean(exceedances)-u
fit.gp <- nlm(nllik.gp,c(tau.start,0),u=u,hessian=TRUE,data=exceedances)
fit.gp

tau <- fit.gp$estimate[1]
xi <- fit.gp$estimate[2]
qqplot.gp(exceedances,tau,xi,u)

dGP <- function(x,xi,tau,u) (1/tau)*(1+xi*(x-u)/tau)^(-(1+1/xi))
pGP <- function(x,xi,tau,u) 1-(1+xi*(x-u)/tau)^(-1/xi)

E <- function(yinf,ysup,xi,tau,u){
  as.numeric(integrate(function(x) (x-yinf)*dGP(x,xi,tau,u),
                       lower=yinf,upper=ysup)$value+
             (1-pGP(ysup,xi,tau,u))*(ysup-yinf))
}

E(2,6,xi,tau,u)
cpred[126]*mean(base$Normalized.CL05/1e9/20>.5)*E(2,6,xi,tau,u)
