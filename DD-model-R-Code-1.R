############################################################
# Truncated vs Gaussian Estimation in Pharmacokinetic Model
# Simulation Study for:
# "Asymptotic Efficiency of Truncated Observation Models
# in Stochastic Drug Delivery Systems"
############################################################

rm(list = ls())

library(truncnorm)

set.seed(12345)

############################################################
# True model
############################################################

A.true <- 10
k.true <- 0.5
sigma.e <- 1.5

############################################################
# Observation times
############################################################

t <- seq(0, 10, by = 0.5)
n <- length(t)

############################################################
# Number of Monte Carlo replications
############################################################

R <- 1000

############################################################
# Pharmacokinetic concentration function
############################################################

Cfun <- function(t, A, k)
{
  A * exp(-k * t)
}

############################################################
# Gaussian log-likelihood
############################################################

negloglik.normal <- function(par, y, t, sigma)
{
  A <- par[1]
  k <- par[2]
  
  mu <- Cfun(t, A, k)
  
  ll <- sum(
    dnorm(y,
          mean = mu,
          sd = sigma,
          log = TRUE)
  )
  
  return(-ll)
}

############################################################
# Truncated normal log-likelihood
############################################################

negloglik.trunc <- function(par, y, t, sigma)
{
  A <- par[1]
  k <- par[2]
  
  mu <- Cfun(t, A, k)
  
  alpha <- mu / sigma
  
  ll <- sum(
    dnorm((y - mu)/sigma, log = TRUE)
    - log(sigma)
    - pnorm(alpha, log.p = TRUE)
  )
  
  return(-ll)
}

############################################################
# Storage
############################################################

A.gauss <- numeric(R)
k.gauss <- numeric(R)

A.trunc <- numeric(R)
k.trunc <- numeric(R)

############################################################
# Monte Carlo Simulation
############################################################

cat("Running simulation...\n")

for(r in 1:R)
{
  
  ##########################################################
  # Generate truncated observations
  ##########################################################
  
  mu.true <- Cfun(t,
                  A.true,
                  k.true)
  
  y <- rtruncnorm(
    n = n,
    a = 0,
    b = Inf,
    mean = mu.true,
    sd = sigma.e
  )
  
  ##########################################################
  # Gaussian estimator
  ##########################################################
  
  fit.gauss <- optim(
    par = c(8, 0.4),
    fn = negloglik.normal,
    y = y,
    t = t,
    sigma = sigma.e,
    method = "L-BFGS-B",
    lower = c(0.001, 0.001)
  )
  
  A.gauss[r] <- fit.gauss$par[1]
  k.gauss[r] <- fit.gauss$par[2]
  
  ##########################################################
  # Truncated estimator
  ##########################################################
  
  fit.trunc <- optim(
    par = c(8, 0.4),
    fn = negloglik.trunc,
    y = y,
    t = t,
    sigma = sigma.e,
    method = "L-BFGS-B",
    lower = c(0.001, 0.001)
  )
  
  A.trunc[r] <- fit.trunc$par[1]
  k.trunc[r] <- fit.trunc$par[2]
  
  if(r %% 100 == 0)
    cat("Replication:", r, "\n")
}

############################################################
# Performance measures
############################################################

performance <- function(est, truth)
{
  bias <- mean(est) - truth
  variance <- var(est)
  mse <- mean((est - truth)^2)
  
  c(Bias = bias,
    Variance = variance,
    MSE = mse)
}

############################################################
# Results for A
############################################################

res.A.gauss <- performance(A.gauss, A.true)
res.A.trunc <- performance(A.trunc, A.true)

############################################################
# Results for k
############################################################

res.k.gauss <- performance(k.gauss, k.true)
res.k.trunc <- performance(k.trunc, k.true)

############################################################
# Summary tables
############################################################

table.A <- rbind(
  Gaussian = res.A.gauss,
  Truncated = res.A.trunc
)

table.k <- rbind(
  Gaussian = res.k.gauss,
  Truncated = res.k.trunc
)

cat("\n")
cat("========================================\n")
cat("Results for A\n")
cat("========================================\n")
print(round(table.A, 5))

cat("\n")
cat("========================================\n")
cat("Results for k\n")
cat("========================================\n")
print(round(table.k, 5))

############################################################
# Relative efficiency
############################################################

eff.A <- var(A.gauss) / var(A.trunc)

eff.k <- var(k.gauss) / var(k.trunc)

cat("\n")
cat("Relative Efficiency (A):", round(eff.A,4), "\n")
cat("Relative Efficiency (k):", round(eff.k,4), "\n")

############################################################
# Boxplots
############################################################

par(mfrow = c(1,2))

boxplot(
  A.gauss,
  A.trunc,
  names = c("Gaussian","Truncated"),
  main = expression("Estimator of " * A)
)

abline(h = A.true,
       lty = 2)

boxplot(
  k.gauss,
  k.trunc,
  names = c("Gaussian","Truncated"),
  main = expression("Estimator of " * k)
)

abline(h = k.true,
       lty = 2)

############################################################
# Histograms
############################################################

par(mfrow = c(2,2))

hist(A.gauss,
     main = "A: Gaussian",
     xlab = "")

abline(v = A.true,
       lwd = 2,
       lty = 2)

hist(A.trunc,
     main = "A: Truncated",
     xlab = "")

abline(v = A.true,
       lwd = 2,
       lty = 2)

hist(k.gauss,
     main = "k: Gaussian",
     xlab = "")

abline(v = k.true,
       lwd = 2,
       lty = 2)

hist(k.trunc,
     main = "k: Truncated",
     xlab = "")

abline(v = k.true,
       lwd = 2,
       lty = 2)

############################################################
# Reproduce manuscript-style summary
############################################################

overall.gauss <- c(
  Bias = mean(abs(c(
    mean(A.gauss)-A.true,
    mean(k.gauss)-k.true
  ))),
  
  Variance = mean(c(
    var(A.gauss),
    var(k.gauss)
  )),
  
  MSE = mean(c(
    mean((A.gauss-A.true)^2),
    mean((k.gauss-k.true)^2)
  ))
)

overall.trunc <- c(
  Bias = mean(abs(c(
    mean(A.trunc)-A.true,
    mean(k.trunc)-k.true
  ))),
  
  Variance = mean(c(
    var(A.trunc),
    var(k.trunc)
  )),
  
  MSE = mean(c(
    mean((A.trunc-A.true)^2),
    mean((k.trunc-k.true)^2)
  ))
)

summary.table <- rbind(
  Gaussian = overall.gauss,
  Truncated = overall.trunc
)

cat("\n")
cat("========================================\n")
cat("Overall Summary Table\n")
cat("========================================\n")

print(round(summary.table,4))

############################################################
# End
############################################################