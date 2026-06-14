library(truncnorm)

alpha.grid <- seq(0.1,4,by=0.1)

eff <- numeric(length(alpha.grid))

for(j in seq_along(alpha.grid))
{
  mu <- alpha.grid[j]
  sigma <- 1
  
  R <- 2000
  
  muN <- numeric(R)
  muT <- numeric(R)
  
  for(r in 1:R)
  {
    y <- rtruncnorm(
      100,
      a=0,
      b=Inf,
      mean=mu,
      sd=sigma)
    
    muN[r] <- mean(y)
    
    nll <- function(m){
      
      alpha <- m/sigma
      
      -sum(
        dnorm((y-m)/sigma,log=TRUE)
        -log(sigma)
        -pnorm(alpha,log.p=TRUE)
      )
    }
    
    muT[r] <- optimize(
      nll,
      c(-2,6)
    )$minimum
  }
  
  eff[j] <- var(muN)/var(muT)
}

plot(alpha.grid,
     eff,
     type="l",
     lwd=2,
     xlab=expression(alpha==mu/sigma),
     ylab="Relative Efficiency")
abline(h=1,lty=2)