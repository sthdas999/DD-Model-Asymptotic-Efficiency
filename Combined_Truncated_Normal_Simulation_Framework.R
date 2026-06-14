############################################################
# Combined Simulation Framework
# Truncated Normal vs Gaussian Estimation
############################################################

library(truncnorm)
library(numDeriv)

Cfun <- function(t,A,k){
  A*exp(-k*t)
}

nll.normal <- function(par,y,t,sigma){
  A <- par[1]; k <- par[2]
  mu <- Cfun(t,A,k)
  -sum(dnorm(y, mean=mu, sd=sigma, log=TRUE))
}

nll.trunc <- function(par,y,t,sigma){
  A <- par[1]; k <- par[2]
  mu <- Cfun(t,A,k)
  alpha <- mu/sigma
  ll <- dnorm((y-mu)/sigma, log=TRUE) -
        log(sigma) -
        pnorm(alpha, log.p=TRUE)
  -sum(ll)
}

perf <- function(est,true){
  c(
    Bias=mean(est)-true,
    Variance=var(est),
    MSE=mean((est-true)^2)
  )
}

############################################################
# Study 1: Baseline PK Simulation
############################################################

baseline.study <- function(R=1000){

  A.true <- 10
  k.true <- 0.5
  sigma.e <- 1.5

  t <- seq(0,10,by=0.5)
  n <- length(t)

  A.N <- A.T <- numeric(R)

  for(r in 1:R){

    mu <- Cfun(t,A.true,k.true)

    y <- rtruncnorm(
      n,a=0,b=Inf,
      mean=mu,sd=sigma.e)

    fitN <- optim(
      c(8,0.4), nll.normal,
      y=y,t=t,sigma=sigma.e,
      method="L-BFGS-B",
      lower=c(.001,.001))

    fitT <- optim(
      c(8,0.4), nll.trunc,
      y=y,t=t,sigma=sigma.e,
      method="L-BFGS-B",
      lower=c(.001,.001))

    A.N[r] <- fitN$par[1]
    A.T[r] <- fitT$par[1]
  }

  print(rbind(
    Gaussian=perf(A.N,A.true),
    Truncated=perf(A.T,A.true)
  ))
}

############################################################
# Study 2: Sample Size Study
############################################################

sample.size.study <- function(){

  A.true <- 10
  k.true <- 0.5
  sigma.e <- 1.5
  R <- 1000

  n.grid <- c(20,50,100,200,500)

  output <- data.frame()

  for(n in n.grid){

    t <- seq(0,10,length.out=n)

    A.N <- A.T <- numeric(R)

    for(r in 1:R){

      mu <- Cfun(t,A.true,k.true)

      y <- rtruncnorm(
        n,a=0,b=Inf,
        mean=mu,sd=sigma.e)

      fitN <- optim(c(8,0.4),nll.normal,
                    y=y,t=t,sigma=sigma.e,
                    method="L-BFGS-B",
                    lower=c(.001,.001))

      fitT <- optim(c(8,0.4),nll.trunc,
                    y=y,t=t,sigma=sigma.e,
                    method="L-BFGS-B",
                    lower=c(.001,.001))

      A.N[r] <- fitN$par[1]
      A.T[r] <- fitT$par[1]
    }

    output <- rbind(
      output,
      data.frame(
        n=n,
        RE=var(A.N)/var(A.T)
      )
    )
  }

  print(output)
  plot(output$n,output$RE,type="b")
}

############################################################
# Study 3: Noise Study
############################################################

noise.study <- function(){

  mu <- 1
  sigma.grid <- c(0.25,0.5,1,1.5,2,3)

  R <- 5000
  RE <- numeric(length(sigma.grid))

  for(j in seq_along(sigma.grid)){

    sigma <- sigma.grid[j]

    muN <- muT <- numeric(R)

    for(r in 1:R){

      y <- rtruncnorm(
        100,a=0,b=Inf,
        mean=mu,sd=sigma)

      muN[r] <- mean(y)

      nll <- function(m){

        alpha <- m/sigma

        -sum(
          dnorm((y-m)/sigma,log=TRUE) -
          log(sigma) -
          pnorm(alpha,log.p=TRUE)
        )
      }

      muT[r] <- optimize(
        nll,c(-5,5))$minimum
    }

    RE[j] <- var(muN)/var(muT)
  }

  plot(sigma.grid,RE,type="b")
}

############################################################
# Study 4: Boundary Study
############################################################

boundary.study <- function(){

  mu.grid <- c(0.1,0.25,0.5,1,2,5,10)

  R <- 5000
  RE <- numeric(length(mu.grid))

  for(j in seq_along(mu.grid)){

    mu <- mu.grid[j]

    muN <- muT <- numeric(R)

    for(r in 1:R){

      y <- rtruncnorm(
        100,a=0,b=Inf,
        mean=mu,sd=1)

      muN[r] <- mean(y)

      nll <- function(m){

        alpha <- m

        -sum(
          dnorm(y,m,1,log=TRUE) -
          pnorm(alpha,log.p=TRUE)
        )
      }

      muT[r] <- optimize(
        nll,c(-5,15))$minimum
    }

    RE[j] <- var(muN)/var(muT)
  }

  plot(mu.grid,RE,type="b",log="x")
}

############################################################
# Study 5: Coverage Study
############################################################

coverage.study <- function(){

  mu <- 1
  sigma <- 1
  R <- 5000

  cover.N <- cover.T <- logical(R)

  for(r in 1:R){

    y <- rtruncnorm(
      100,a=0,b=Inf,
      mean=mu,sd=sigma)

    muhat.N <- mean(y)
    se.N <- sd(y)/sqrt(length(y))

    cover.N[r] <-
      mu >= muhat.N-1.96*se.N &
      mu <= muhat.N+1.96*se.N

    nll <- function(m){
      alpha <- m
      -sum(
        dnorm(y,m,1,log=TRUE)-
        pnorm(alpha,log.p=TRUE)
      )
    }

    muhat.T <- optimize(
      nll,c(-5,5))$minimum

    se.T <- sqrt(1/100)

    cover.T[r] <-
      mu >= muhat.T-1.96*se.T &
      mu <= muhat.T+1.96*se.T
  }

  return(c(
    Gaussian=mean(cover.N),
    Truncated=mean(cover.T)
  ))
}

############################################################
# Study 6: Efficiency Surface
############################################################

efficiency.surface <- function(){

  mu.grid <- seq(0.1,5,length=20)
  sigma.grid <- seq(0.25,3,length=20)

  Z <- matrix(
    0,
    length(mu.grid),
    length(sigma.grid))

  for(i in 1:length(mu.grid)){

    for(j in 1:length(sigma.grid)){

      mu <- mu.grid[i]
      sigma <- sigma.grid[j]

      R <- 1000

      muN <- muT <- numeric(R)

      for(r in 1:R){

        y <- rtruncnorm(
          100,a=0,b=Inf,
          mean=mu,sd=sigma)

        muN[r] <- mean(y)

        nll <- function(m){

          alpha <- m/sigma

          -sum(
            dnorm((y-m)/sigma,
                  log=TRUE) -
            log(sigma) -
            pnorm(alpha,
                  log.p=TRUE)
          )
        }

        muT[r] <- optimize(
          nll,c(-5,10))$minimum
      }

      Z[i,j] <-
        var(muN)/var(muT)
    }
  }

  filled.contour(
    mu.grid,
    sigma.grid,
    Z,
    xlab=expression(mu),
    ylab=expression(sigma)
  )
}

############################################################
# Example Usage
############################################################

# baseline.study()
# sample.size.study()
# noise.study()
# boundary.study()
# coverage.study()
# efficiency.surface()
