library(simsalapar)
library(copula)
library(matrixStats) 
library(rugarch)

source("../LKOSsourceCode.R")


## first we will generate all the test statistics for a variety of null distributions that we consider in the study 

#want it to the nullDist.lim[,n,k] will return the object generated from 
#nullDistSim <- function(n, k, finite = FALSE, b = NULL, boot = 1000)
boot <- 1000
n.vals <- c(250)
k.vals <- c(2, 3, 5, 10)

nullDist.lim <- array(
  vector("list", length(n.vals) * length(k.vals)), 
  # initialize the array with n*k cells that each contain a list
  dim = c(length(n.vals), length(k.vals)),
  dimnames = list(
    n = as.integer(n.vals),
    k = as.integer(k.vals)
  )
)


b.vals <- c(10,30, 60, 120, 365) # increasing block sizes 

nullDist.fin <- array(
  vector("list", length(n.vals) * length(k.vals) * length(b.vals)),
  dim = c(length(n.vals), length(k.vals), length(b.vals)),
  dimnames = list(
    n = as.integer(n.vals),
    k = as.integer(k.vals),
    b = as.integer(b.vals)
  )
) 

# populate the array

# asymp null dist, only depends on n, k
set.seed(1) # reset seed 
for (n in n.vals) {
  for (k in k.vals) {
    nullDist.lim[[as.character(n), as.character(k)]] <-
      nullDistSim(n = n, k = k, boot = boot)
  }
}



saveRDS(nullDist.lim, file = "nullDist_lim150.rds") # save to be able to use later, 150 refering to the fact that this is samples of size 150 
saveRDS(nullDist.lim, file = "nullDist_lim250.rds") # save to be able to use later, 250 refering to the fact that this is samples of size 150 


nullDist.lim <- readRDS("Power study results/nullDist_lim150.rds")

set.seed(1) # reset seed 

# finite block size null dist, also needs b 
for (n in n.vals) {
  for (k in k.vals) {
    for (b in b.vals) {
      nullDist.fin[[as.character(n), as.character(k), as.character(b)]] <-
        nullDistSim(n = n, k = k, finite = TRUE, b = b, boot = boot)
    }
  }
}

saveRDS(nullDist.fin, file = "nullDist_fin150.rds") 
saveRDS(nullDist.fin, file = "nullDist_fin250.rds") 


nullDist.fin <- readRDS("Power study results/nullDist_fin150.rds")

# to extract the entire object of nullDist returned from nullDistSim, do nullDist.lim[["n","k"]]
# or nullDist.fin[["n","k","b"]]
# use as.character(n) if n is int 


## Now that these are stored, we can pass them on as frozen into the study 
## The null dist only depends on n, k, b so we can just use the same null dist at each respective grid point, rather than re-simulating from the null each time 


varList.level <- varlist(
  n.sim = list(type = "N", expr = quote(N[sim]), value = 1000),
  n = list(type = "grid", expr = quote(sample_size), value = n.vals), # sample size
  k = list(type = "grid", expr = quote(LKOS), value = k.vals), # largest k order statistics 2, 5
  b = list(type = "grid", expr = quote(block_size), value = b.vals), # block size 10, 30, 60, 120, 360, 1000
  nullDist.lim = list(type = "frozen", expr = quote(asympNullDist), value = nullDist.lim), # generated in advance 
  nullDist.fin = list(typee = "frozen", expr = quote(finNullDist), value = nullDist.fin)
)


### empirical size / level 

# at each grid point:
# computes the p-value for the Rosenblatt test associated with both the finite block size and asymptotic copula
# returns these in a vector of length 2
doOne.level <- function(n, k, b, nullDist.lim, nullDist.fin){
  # X <- matrix(runif(n*b), nrow = n, ncol = b, byrow = TRUE) # full sample of n blocks of size b
  # LKOS.sample <- t(apply(X, 1, function(x) sort(x, decreasing = TRUE)[1:k])) # sort each row and extract the largest k
  
  null.lim <- nullDist.lim[[as.character(n), as.character(k)]]
  # ^ what is returned from nullDistSim(n,k) so that we don't have to regenerate from the null at each grid point to run our test
  null.fin <- nullDist.fin[[as.character(n), as.character(k), as.character(b)]]
  
  # generate our sample 
  U <- rcopFin(n, k, b) # generates a sample of size n from the copula of the largest k order statistics of a block of size b
  Uhat <- pobs(U) # take pobs (because rosenblatt test expects pseudo-observations) 
  
  p_vals <- cbind(
    asympTest = rosenblattTest(Uhat, null.lim),
    finTest = rosenblattTest(Uhat, null.fin)
  )
  return(p_vals)
  #return(LKOS.sample)
}

set.seed(1)
results <- doLapply(varList.level, doOne = doOne.level)
pVals.level <- getArray(results) #dimensions are ordered as: null dim, output (asymp, fin), n, k, b, n.sim 


alphaHats <- apply(pVals.level, MARGIN = 2:5, FUN = function(x) mean(x < 0.05))


dimnames(alphaHats) <- list(
  test = c("asymptotic", "finite"),
  n = varList.level$n$value,
  k = varList.level$k$value,
  b = varList.level$b$value
)

save(pVals.level, alphaHats, file = "simResults_empLevel.RData")
save(pVals.level, alphaHats, file = "simResults_empLevel250.RData")


alphaHats[, "150", "2",]
alphaHats[, "150", "10",]


################################## empirical power ################################## 
# consider multiple alternatives(time series)


### Moving maxima with a \in (0,1) so that ext. index = 1/(1+a)

MM.sim.unif <- function(n,a){ #generates a sample of size n from moving max process with param a (unif margins)
  U <- (runif(n+1))
  pmax((U[1:n])^((a+1)/a), (U[2:(n+1)])^(a+1))
}
#Q: should i use the unif margins or the std. frechet margins? 

MM.sim <- function(n,a){ #generates a sample of size n from moving max process with std. frechet margins
  Z <- -1/log(runif(n+1))
  pmax((a/(a+1))*Z[1:n],(1/(a+1))*Z[2:(n+1)])
}


# n = sample size
# b = block size
# k = order statistics
# a = moving max parameter (ext. index = 1/(1+a)) 

a.vals <- c(0, 0.025, 0.05, 0.075, 0.1, 0.125, 0.15, 0.175, 0.2, 0.25, 0.3, 0.5, 0.75, 1) # various alternatives for MM process


varList.MM <- varlist(
  n.sim = list(type = "N", expr = quote(N[sim]), value = 1000),
  n = list(type = "grid", expr = quote(sample_size), value = n.vals), # sample size
  k = list(type = "grid", expr = quote(LKOS), value = k.vals), # largest k order statistics 2,3,5,10
  b = list(type = "grid", expr = quote(block_size), value = b.vals), # block size 10, 30, 60, 120, 365, 1000
  a = list(type = "grid", expr = quote(MM_param), value = a.vals),
  nullDist.lim = list(type = "frozen", expr = quote(asympNullDist), value = nullDist.lim), # generated in advance 
  nullDist.fin = list(typee = "frozen", expr = quote(finNullDist), value = nullDist.fin)
)


doOne.MM <- function(n, k, b, a, nullDist.lim, nullDist.fin){
  # extract null dist 
  null.lim <- nullDist.lim[[as.character(n), as.character(k)]]
  null.fin <- nullDist.fin[[as.character(n), as.character(k), as.character(b)]]
  
  # generate sample from the alternative 
  MM.sample <- matrix(MM.sim(n*b, a), nrow = n, ncol = b, byrow = TRUE) # full sample of n blocks of size b from MM 
  X <- t(apply(MM.sample, 1, function(x) sort(x, decreasing = TRUE)[1:k])) # sort each row and extract the largest k
  
  U <- pobs(X) # test must be taking in the pobs of our sample

  p_vals <- cbind(
    asympTest = rosenblattTest(U, null.lim),
    finTest = rosenblattTest(U, null.fin)
  )
  return(p_vals)
}


set.seed(1)
results.MM <- doLapply(varList.MM, doOne = doOne.MM)
pVals.MM <- getArray(results.MM) #dimensions are ordered as: null dim, output (asymp, fin), n, b, k, n.sim 

powerHats.MM <- apply(pVals.MM, MARGIN = 2:6, FUN = function(x) mean(x < 0.05))


dimnames(powerHats.MM) <- list(
  test = c("asymptotic", "finite"),
  n = varList.MM$n$value,
  k = varList.MM$k$value,
  b = varList.MM$b$value,
  a = varList.MM$a$value
)


save(pVals.MM, powerHats.MM, file = "simResults_MMpower.RData")


powerHats.MM[, "150", "2","30",]
powerHats.MM[, "150", "2","30", "0.1"] # rejects 50% of the time 
powerHats.MM[, "150", "2","30", "0.2"] # already rejects all 
powerHats.MM[, "150", "2","10", "0.2"] # asymp test has less power for smaller block size 


### ARMA(1,1) with gaussian innovations

## took out b = 1000 for speed cause its not really needed for the analysis 

varList.ARMA <- varlist(
  n.sim = list(type = "N", expr = quote(N[sim]), value = 1000),
  n = list(type = "grid", expr = quote(sample_size), value = n.vals), # sample size
  k = list(type = "grid", expr = quote(LKOS), value = k.vals), # largest k order statistics 2, 3, 5, 10
  b = list(type = "grid", expr = quote(block_size), value = b.vals), # block size 10, 30, 60, 120, 365 
  nullDist.lim = list(type = "frozen", expr = quote(asympNullDist), value = nullDist.lim), # generated in advance 
  nullDist.fin = list(type = "frozen", expr = quote(finNullDist), value = nullDist.fin)
)



doOne.ARMA <- function(n, k, b, nullDist.lim, nullDist.fin){
  # extract null dist
  null.lim <- nullDist.lim[[as.character(n), as.character(k)]]
  null.fin <- nullDist.fin[[as.character(n), as.character(k), as.character(b)]]
  
  # generate from the alternative
  arma.sample <-  matrix(arima.sim(
    model = list(ar = 0.6, ma = 0.5),
    n = n*b, # n blocks of size b
    #rand.gen = function(n) rt(n, df = 5) / sqrt(5/3) # t innovations scaled to have variance 1 
    sd = 1 # gaussian innovations
    ), nrow = n, ncol = b, byrow = TRUE) # full ARMA sample
  
  ## when extracting largest k do i need to worry about the fact that these could be pos or neg?
  # they are marginally normal so should i transform to a (0,1) scale before taking the largest k? 
  
  X <- t(apply(arma.sample, 1, function(x) sort(x, decreasing = TRUE)[1:k])) # sort each row and extract the largest k
  U <- pobs(X) 
  
  p_vals <- cbind(
    asympTest = rosenblattTest(U, null.lim),
    finTest = rosenblattTest(U, null.fin)
  )
  return(p_vals)
}

set.seed(1)
results.ARMA <- doLapply(varList.ARMA, doOne = doOne.ARMA)
pVals.ARMA <- getArray(results.ARMA) 

powerHats.ARMA <- apply(pVals.ARMA, MARGIN = 2:5, FUN = function(x) mean(x < 0.05))


dimnames(powerHats.ARMA) <- list(
  test = c("asymptotic", "finite"),
  n = varList.ARMA$n$value,
  k = varList.ARMA$k$value,
  b = varList.ARMA$b$value
)
## im getting empirical power is 1 despite extremal index 1 ?

save(pVals.ARMA, powerHats.ARMA, file = "simResults_ARMApower.RData")


### MA(1) process
# omit the autoregressive part 
# also has extremal index = 1 


varList.MA <- varlist(
  n.sim = list(type = "N", expr = quote(N[sim]), value = 1000),
  n = list(type = "grid", expr = quote(sample_size), value = n.vals), # sample size
  k = list(type = "grid", expr = quote(LKOS), value = k.vals), # largest k order statistics 2, 3, 5, 10
  b = list(type = "grid", expr = quote(block_size), value = b.vals), # block size 10, 30, 60, 120, 365 
  nullDist.lim = list(type = "frozen", expr = quote(asympNullDist), value = nullDist.lim), # generated in advance 
  nullDist.fin = list(type = "frozen", expr = quote(finNullDist), value = nullDist.fin)
)


doOne.MA <- function(n, k, b, nullDist.lim, nullDist.fin){
  # extract null dist
  null.lim <- nullDist.lim[[as.character(n), as.character(k)]]
  null.fin <- nullDist.fin[[as.character(n), as.character(k), as.character(b)]]
  
  # generate from the alternative
  ma.sample <-  matrix(arima.sim(
    model = list(ma = 0.5),
    n = n*b, # n blocks of size b
    #rand.gen = function(n) rt(n, df = 5) / sqrt(5/3) # t innovations scaled to have variance 1 
    sd = 1 # gaussian innovations
  ), nrow = n, ncol = b, byrow = TRUE) # full ARMA sample
  
  ## when extracting largest k do i need to worry about the fact that these could be pos or neg?
  # they are marginally normal so should i transform to a (0,1) scale before taking the largest k? 
  
  X <- t(apply(ma.sample, 1, function(x) sort(x, decreasing = TRUE)[1:k])) # sort each row and extract the largest k
  U <- pobs(X) 
  
  p_vals <- cbind(
    asympTest = rosenblattTest(U, null.lim),
    finTest = rosenblattTest(U, null.fin)
  )
  return(p_vals)
}

set.seed(1)
results.MA <- doLapply(varList.MA, doOne = doOne.MA)
pVals.MA <- getArray(results.MA) 

powerHats.MA <- apply(pVals.MA, MARGIN = 2:5, FUN = function(x) mean(x < 0.05))


dimnames(powerHats.MA) <- list(
  test = c("asymptotic", "finite"),
  n = varList.MA$n$value,
  k = varList.MA$k$value,
  b = varList.MA$b$value
)

save(pVals.MA, powerHats.MA, file = "simResults_MApower.RData")



## ARMA(1,1) with student-t innovations 
# can use the same varList
doOne.ARMAt <- function(n, k, b, nullDist.lim, nullDist.fin){
  # extract null dist
  null.lim <- nullDist.lim[[as.character(n), as.character(k)]]
  null.fin <- nullDist.fin[[as.character(n), as.character(k), as.character(b)]]
  
  # generate from the alternative
  arma.sample <-  matrix(arima.sim(
    model = list(ar = 0.6, ma = 0.5),
    n = n*b, # n blocks of size b
    rand.gen = function(n) rt(n, df = 5) / sqrt(5/3) # t innovations scaled to have variance 1 
  ), nrow = n, ncol = b, byrow = TRUE) # full ARMA sample
  
  ## when extracting largest k do i need to worry about the fact that these could be pos or neg?
  # they are marginally normal so should i transform to a (0,1) scale before taking the largest k? 
  
  X <- t(apply(arma.sample, 1, function(x) sort(x, decreasing = TRUE)[1:k])) # sort each row and extract the largest k
  U <- pobs(X) 
  
  p_vals <- cbind(
    asympTest = rosenblattTest(U, null.lim),
    finTest = rosenblattTest(U, null.fin)
  )
  return(p_vals)
}


set.seed(1)
results.ARMAt <- doLapply(varList.ARMA, doOne = doOne.ARMAt)
pVals.ARMAt <- getArray(results.ARMAt) 

powerHats.ARMAt <- apply(pVals.ARMAt, MARGIN = 2:5, FUN = function(x) mean(x < 0.05))


dimnames(powerHats.ARMAt) <- list(
  test = c("asymptotic", "finite"),
  n = varList.ARMA$n$value,
  k = varList.ARMA$k$value,
  b = varList.ARMA$b$value
)

save(pVals.ARMAt, powerHats.ARMAt, file = "simResults_ARMAtpower.RData")



#### ARCH(1) process

# generate n realizations from arch(1) with parameters omega and alpha 
# i will do my power study with varying levels of alpha
# ext index is function of alpha; higher alpha, more clustering of extremes 
rarch <- function(n, omega = 1, alpha){
  #model spec
  spec <- ugarchspec(
    variance.model = list(
      model = "sGARCH", # standard garch (i.e. symmetric response to pos/neg shocks)
      garchOrder = c(1,0) # GARCH(p,q) q = 0 means ARCH rather than generalized garch 
    ),
    mean.model = list(
      armaOrder = c(0,0),# default includes a mean model ARMA(1,1) which i don't want so need include mean = FALSE
      include.mean = FALSE
    ),
    distribution.model = "norm", # we want gaussian innovations 
    fixed.pars = list( # use these parameters 
      omega = omega,
      alpha1 = alpha
    )
  )
  
  # 500 burners to make sure we study the stationary series 
  sim <- ugarchpath(
    spec = spec,
    n.sim = n,
    n.start = 500,
    m.sim = 1
  )
  as.numeric(sim@path$seriesSim)
}

alpha.vals <- c(0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.99)
omega <- 1

varList.ARCH <- varlist(
  n.sim = list(type = "N", expr = quote(N[sim]), value = 1000),
  n = list(type = "grid", expr = quote(sample_size), value = n.vals), # sample size
  k = list(type = "grid", expr = quote(LKOS), value = k.vals), # largest k order statistics 2, 3, 5, 10
  b = list(type = "grid", expr = quote(block_size), value = b.vals), # block size 10, 30, 60, 120, 365
  omega = list(type = "frozen", expr = quote(omega), value = omega),
  alpha = list(type = "grid", expr = quote(alpha), value = alpha.vals), # varying levels of clustering (alpha affects how strong previous observation influences conditional variance) -> affects the extremal index 
  nullDist.lim = list(type = "frozen", expr = quote(asympNullDist), value = nullDist.lim), # generated in advance 
  nullDist.fin = list(type = "frozen", expr = quote(finNullDist), value = nullDist.fin)
)

doOne.ARCH <- function(n, k, b, omega, alpha, nullDist.lim, nullDist.fin){
  # extract null dist
  null.lim <- nullDist.lim[[as.character(n), as.character(k)]]
  null.fin <- nullDist.fin[[as.character(n), as.character(k), as.character(b)]]
  
  # generate from the alternative
  arch.sample <-  matrix(rarch(n*b, omega, alpha), nrow = n, ncol = b, byrow = TRUE) # full ARCH(1) sample
  
  ## when extracting largest k do i need to worry about the fact that these could be pos or neg?
  # they are marginally normal so should i transform to a (0,1) scale before taking the largest k? 
  
  X <- t(apply(arch.sample, 1, function(x) sort(x, decreasing = TRUE)[1:k])) # sort each row and extract the largest k
  U <- pobs(X) 
  
  p_vals <- cbind(
    asympTest = rosenblattTest(U, null.lim),
    finTest = rosenblattTest(U, null.fin)
  )
  return(p_vals)
}

set.seed(1)
results.ARCH <- doLapply(varList.ARCH, doOne = doOne.ARCH)
pVals.ARCH <- getArray(results.ARCH) 

powerHats.ARCH <- apply(pVals.ARCH, MARGIN = 2:6, FUN = function(x) mean(x < 0.05))


dimnames(powerHats.ARCH) <- list(
  test = c("asymptotic", "finite"),
  n = varList.ARCH$n$value,
  k = varList.ARCH$k$value,
  b = varList.ARCH$b$value,
  alpha = varList.ARCH$alpha$value
)

save(pVals.ARCH, powerHats.ARCH, file = "simResults_ARCHpower.RData")


################################ analysis of results ###################################


# load all the simulation results
load("Power study results/simResults_empLevel.RData")
load("Power study results/simResults_MMpower.RData")
load("Power study results/simResults_MApower.RData")
load("Power study results/simResults_ARMApower.RData")
load("Power study results/simResults_ARMAtpower.RData")
load("Power study results/simResults_ARCHpower.RData")

# how does empirical level change with block size ? 
k <- "2" # fix k 

empLevel <- as.numeric(alphaHats["finite", "150", k, ]) # all block size b, finite test because we want emp level

par(mar = c(5, 5.5, 4, 2) + 0.1)

plot(
  c(b.vals, 1000), empLevel,
  type = "b",
  pch = 19,
  xlab = "block size",
  ylab= expression(hat(alpha)),
  ylim = c(0, 0.2),
  main = bquote("k = " ~ .(k))
)


ft.lev <- ftable(alphaHats[,,dimnames(alphaHats)$k != "10", dimnames(alphaHats)$b != "1000",drop = FALSE], 
                 row.vars = c("test", "k"), col.vars = c("b"))
lev.table <- toLatex(ft.lev, fontsize = "scriptsize", caption = "Empirical level",
label = "tab:empLev")

#### Moving maxima results 

# extremal index theta = 1/(1+a)

b <- "30"
k <- "3"

#finite block size test always has more power, with the difference more noticeable for smaller block sizes
#with increasing k, the difference becomes more pronounced, even at larger block sizes

power.fin <- as.numeric(powerHats.MM["finite", "150", k, b, ]) 
power.asymp <- as.numeric(powerHats.MM["asymptotic", "150", k, b, ]) 
plot(
  a.vals, power.fin,
  type = "b",
  pch = 19,
  xlab = expression(a),
  ylab = expression(paste("Empirical power, ", hat(beta))),
  ylim = c(0,1),
  main = bquote("Moving Maxima process (" ~ n == .(b) ~ ", " ~ k == .(k) ~ ")")
)
lines(a.vals, power.asymp, type = "b", col = "blue", lty = 1:3)
curve(1/(1+x), 
      from = min(a.vals), 
      to = max(a.vals), 
      add = TRUE,
      col = "red",
      lty = 1,
      lwd = 2)
legend(
  "bottomright",
  legend = c("Finite block size test", "Asymptotic test", expression(theta == 1/(1+a))),
  col = c("black", "blue", "red"),
  lty = c(1, 1),
  lwd = 2
)

ft.MM <- ftable(powerHats.MM[,,dimnames(powerHats.MM)$k != "10", dimnames(powerHats.MM)$b != "1000",drop = FALSE,], 
                 row.vars = c("test", "k", "b"), col.vars = c("a"))
MM.table <- toLatex(ft.MM, fontsize = "scriptsize", caption = "Empirical power: MM",
                     label = "tab:MM")

a<-0.5

MM.sample <- matrix(MM.sim(150*30, a), nrow = 150, ncol = 30, byrow = TRUE) # full sample of n blocks of size b from MM 
X <- t(apply(MM.sample, 1, function(x) sort(x, decreasing = TRUE)[1:2])) # sort each row and extract the largest k

U<-pobs(X)
plot(U, xlab = expression(paste("Largest: ", X[(n)])), ylab = expression(paste("Second largest: ", X[(n-1)])), main = bquote(a == .(a)))# test must be taking in the pobs of our sample

plot(RtransLim(U), xlab = expression(R(X[(n)])), ylab = expression(R(X[(n-1)])), main = bquote(a == .(a)))

#### ARMA(1,1) process with Gaussian innovations
# extremal index here is 1, so we might expect low power? 

powerHats.ARMA["finite", "150", "2",]
powerHats.ARMA["asymptotic", "150", "2",]


ft.ARMA <- ftable(powerHats.ARMA[,,dimnames(powerHats.MM)$k != "10",drop = FALSE,],
                 row.vars = c("test", "k"), col.vars = c("b"))
ARMA.tab <- toLatex(ft.ARMA, fontsize = "scriptsize", caption = "Empirical power (ARMA(1,1) process)",
                     label = "tab:ARMA")

# has really good power, which makes sense since the pobs (emp copula plot) of a sample looks nothing like the iid case
# but weird because theta = 1
arma.sample <-  matrix(arima.sim(
  model = list(ar = 0.6, ma = 0.5),
  n = 150*365, # 150 blocks of size 30
  sd = 1 # gaussian innovations
), nrow = 150, ncol = 365, byrow = TRUE) 
plot(arma.sample)
X <- t(apply(arma.sample, 1, function(x) sort(x, decreasing = TRUE)[1:2])) # sort each row and extract the largest k
plot(X)
plot(pobs(X), xlab = expression(paste("Largest: " ,X[(n)]) ),  ylab = expression(paste("Second largest: ", X[(n-1)])), main = "Empirical copula - ARMA (block size, n = 365)" ) #looks nothing like iid case 
plot(RtransLim(pobs(X)), xlab = expression(R(X[(n)])),  ylab = expression(R(X[(n-1)])), main = expression(paste("Transformed, ", C[k] )) )

##### Moving average with Gaussian innovations
# also has extremal index theta = 1

powerHats.MA["finite", "150","2",]
powerHats.MA["asymptotic", "150", "2",]

plot(
  c(10,30,60,120,365), powerHats.MA["finite", "150","2",],
  type = "l",
  pch = 19,
  xlab = "block size",
  ylab = expression(paste("Empirical power, ", hat(beta))),
  ylim = c(0,1),
  main = bquote("MA, " ~ k == .(k) ~ ")")
)
# has worse power, which makes sense since extremal index = 1, so perhaps has a hard time distinguishing from iid case
# power decreases as block size increases, kinda makes sense since extInd is a nothing of asymptotic independence so this ind gets stronger as block size increases

ft.MA <- ftable(powerHats.MA[,,dimnames(powerHats.MA)$k != "10",drop = FALSE,],
                  row.vars = c("test", "k"), col.vars = c("b"))
MA.tab <- toLatex(ft.MA, fontsize = "scriptsize", caption = "Empirical power (MA(1) process)",
                    label = "tab:MA")


ma.sample <-  matrix(arima.sim(
  model = list(ma = 0.5),
  n = 150*30, # n blocks of size b
  sd = 1 # gaussian innovations
), nrow = 150, ncol = 30, byrow = TRUE) 

X <- t(apply(ma.sample, 1, function(x) sort(x, decreasing = TRUE)[1:2])) # sort each row and extract the largest k
plot(pobs(X), xlab = expression(paste("Largest: " ,X[(n)]) ),  ylab = expression(paste("Second largest: ", X[(n-1)])), main = "Empirical copula - MA (block size, n = 30)" ) #looks nothing like iid case 
plot(RtransLim(pobs(X)), xlab = expression(R(X[(n)])),  ylab = expression(R(X[(n-1)])), main = expression(paste("Transformed, ", C[k] )) )




### ARMA(1,1) with student-t innovations 
# extremal index < 1

powerHats.ARMAt["finite","150","2",]
powerHats.ARMAt["asymptotic","150","2",]
# has really good power
# makes sense because extremal index < 1
# and pobs looks nothing like iid 

armat.sample <-  matrix(arima.sim(
  model = list(ar = 0.6, ma = 0.5),
  n = 150*30, # n blocks of size b
  rand.gen = function(n) rt(n, df = 5) / sqrt(5/3) # t innovations scaled to have variance 1 
), nrow = 150, ncol = 30, byrow = TRUE) 

X <- t(apply(armat.sample, 1, function(x) sort(x, decreasing = TRUE)[1:2])) # sort each row and extract the largest k
plot(pobs(X))

###### arch(1) process with gaussian innovations 

b <- "365"
k <- "5"
theta.vals <- c(0.999,0.939, 0.835, 0.721, 0.612, 0.589, 0.571)


ft.ARCH <- ftable(powerHats.ARCH[,,dimnames(powerHats.ARCH)$k != "10",drop = FALSE,,], 
                row.vars = c("test", "k", "b"), col.vars = c("alpha"))
ARCH.table <- toLatex(ft.ARCH, fontsize = "scriptsize", caption = "Empirical power: ARCH(1)",
                    label = "tab:ARCH")


power.fin <- as.numeric(powerHats.ARCH["finite", "150", k, b, ]) 
power.asymp <- as.numeric(powerHats.ARCH["asymptotic", "150", k, b, ]) 
plot(
  alpha.vals, power.fin,
  type = "b",
  pch = 19,
  xlab = expression(alpha),
  ylab = expression(paste("Empirical power, ", hat(beta))),
  ylim = c(0,1),
  main = bquote("ARCH(1) process (" ~ n == .(b) ~ ", " ~ k == .(k) ~ ")")
)
lines(alpha.vals, power.asymp, col = "blue", type = "b", lty = 1)
lines(alpha.vals, theta.vals, col = "red", lty = 1, type = "b")
legend(
  "bottomright",
  legend = c("Finite block size test", "Asymptotic test", expression(theta)),
  col = c("black", "blue", "red"),
  lty = c(1, 1),
  lwd = 2
)

alpha <- 0.1

arch.sample <-  matrix(rarch(150*30, 1, alpha), nrow = 150, ncol = 30, byrow = TRUE) # full ARCH(1) sample

X <- t(apply(arch.sample, 1, function(x) sort(x, decreasing = TRUE)[1:2])) # sort each row and extract the largest k
U <- pobs(X) 
plot(U, xlab = expression(paste("Largest: ", (X[(n)])) ), ylab = expression(paste("Second largest: ", X[(n-1)] )), main = bquote(alpha == .(alpha)))

plot(RtransLim(U), xlab = expression(R(X[(n)])), ylab = expression( R(X[(n-1)] )), main = bquote("Transformed sample" ~ (alpha == .(alpha))))


