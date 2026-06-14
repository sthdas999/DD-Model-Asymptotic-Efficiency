library(numDeriv)

mu <- 0.5
sigma <- 1.5

y <- rtruncnorm(
  10000,
  a=0,
  b=Inf,
  mean=mu,
  sd=sigma)

loglikT <- function(mu){
  
  alpha <- mu/sigma
  
  sum(
    dnorm((y-mu)/sigma,log=TRUE)
    -log(sigma)
    -pnorm(alpha,log.p=TRUE)
  )
}

loglikN <- function(mu){
  
  sum(
    dnorm(y,
          mean=mu,
          sd=sigma,
          log=TRUE)
  )
}

IT <- -hessian(loglikT,mu)
IN <- -hessian(loglikN,mu)

IT
IN
IT/IN