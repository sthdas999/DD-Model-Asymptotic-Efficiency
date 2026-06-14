library(truncnorm)

R <- 10000

mu.true <- 1
sigma <- 1.5

mu.N <- numeric(R)
mu.T <- numeric(R)

for(r in 1:R){
  
  y <- rtruncnorm(
    n=100,
    a=0,
    b=Inf,
    mean=mu.true,
    sd=sigma)
  
  ## Gaussian MLE
  mu.N[r] <- mean(y)
  
  ## Truncated MLE
  
  nll <- function(mu){
    
    alpha <- mu/sigma
    
    -sum(
      dnorm((y-mu)/sigma,log=TRUE)
      - log(sigma)
      - pnorm(alpha,log.p=TRUE)
    )
  }
  
  mu.T[r] <- optimize(
    nll,
    interval=c(-5,5)
  )$minimum
}

c(
  Bias.N = mean(mu.N)-mu.true,
  Var.N  = var(mu.N),
  MSE.N  = mean((mu.N-mu.true)^2)
)

c(
  Bias.T = mean(mu.T)-mu.true,
  Var.T  = var(mu.T),
  MSE.T  = mean((mu.T-mu.true)^2)
)