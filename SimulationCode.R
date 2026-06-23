#SYNAPSE Simulation Study Code-------
#Contact: libby.daniells@mrc-bsu.cam.ac.uk

#EXNEX (BDB) Model Simulation----------
Simulation <- function(M.treatment,nu.zeta,Sims,q0,K,sigma,m.control,sd.control,sd.treatment,Nobs,Basket,Tk,pi,m.alpha,nu.alpha,m.eta,nu.eta,m.nex,nu.nex,Basket2,Tk2,sd.control2,sd.treatment2,m.control2){
  m.treatment <- M.treatment
  post.prob <- matrix(NA,ncol=K,nrow=Sims)
  pointests <- matrix(NA,ncol=K,nrow=Sims)
  Nobs <- length(Basket)
  y <- rep(0,Nobs)
  Prob.fun <- function(x){fun<-sum(x>q0)/length(x)
  return(fun)}
  for(j in 1:Sims){
    set.seed(42+j)
    for(i in 1:Nobs){ #Generate Data for each individual i 
      if(Tk2[i]==0){
        y[i] <- rnorm(1,m.control2[Basket2[i]],sd=sd.control2[Basket2[i]])
      }else{
        y[i] <- rnorm(1,m.treatment[Basket2[i]],sd=sd.treatment2[Basket2[i]])
      }
    }
    jags.data <- list('K'=K,'Nobs'=Nobs,'y'=y,'Basket'=Basket,'T'=Tk,'pi'=pi,
                      'm.alpha'=m.alpha,'nu.alpha'=nu.alpha,'m.eta'=m.eta,'nu.eta'=nu.eta,
                      'nu.zeta'=nu.zeta,'m.nex'=m.nex,'nu.nex'=nu.nex)
    jags.fit <- jags.model(file='RandomizedControlledNormalEndpoint.txt',data=jags.data,n.adapt=10000,n.chains=4,quiet=T)
    samples <- coda.samples(jags.fit,variable.names=c('theta'),n.iter=10000,silent=T)
    samples <- as.matrix(samples[[1]])
    for(p in 1:K){
      post.prob[j,p] <- sum(samples[,p]>q0[p])/length(samples[,p])
    }
    #post.prob[j,] <- apply(samples,2,Prob.fun)
    pointests[j,] <- colMeans(samples)
    print(j)
  }
  mean.pointests <- colMeans(pointests)
  sd.pointests <- apply(pointests,2,sd)
  results <- list('PostProb'=post.prob,'Mean Point Estimates'=mean.pointests,'Sd Point Estimates'=sd.pointests)
  return(results)
}


#4-Basket Design
mu.hist <- c(3.044118,1.415254,2.472727,1.867925)
sigma2.hist <- c(133.8363,60.05638,79.52198,110.3033)
n.hist <- c(68,118,55,53)
power <- 0.5

K <- 4
sigma <- 9

SS <- c(24,36,16,14)
Basket <- c(rep(1,SS[1]),rep(2,SS[2]),rep(3,SS[3]),rep(4,SS[4]))
Tk <- c(rep(0,12),rep(1,12),rep(0,18),rep(1,18),rep(0,8),rep(1,8),rep(0,7),rep(1,7))


pi <- matrix(0.5,nrow=K,ncol=2)
pi.alpha <- matrix(0.5,nrow=K,ncol=2)
Nobs <- 90

m.alpha <- rep(0,K)
nu.alpha <- rep(100,K)
m.eta <- 0
nu.eta <- 10
m.nex <- rep(0,K)
nu.nex <- rep(10,K)
q0 <- rep(0,K)

m.control <- c(3.044118,1.415254,2.472727,1.867925)
sd.control <- rep(9,K)
sd.treatment <- rep(9,K)

Basket2 <- Basket
Tk2 <- Tk
m.control2 <- m.control
sd.control2 <- rep(9,4)
sd.treatment2 <- rep(9,4)


M.treatment <- list()
M.treatment[[1]] <- c(m.control[1],m.control[2],m.control[3],m.control[4])
M.treatment[[2]] <- c(m.control[1]+4.5,m.control[2],m.control[3],m.control[4])
M.treatment[[3]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[3],m.control[4])
M.treatment[[4]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[3]+4.5,m.control[4])
M.treatment[[5]] <- c(m.control[1],m.control[2]+4.5,m.control[3]+4.5,m.control[4]+4.5)
M.treatment[[6]] <- c(m.control[1]+4.5,m.control[2],m.control[3]+4.5,m.control[4]+4.5)
M.treatment[[7]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[3],m.control[4]+4.5)
M.treatment[[8]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[3]+4.5,m.control[4]+4.5)
M.treatment[[9]] <- c(m.control[1]+4.5,m.control[2]+2.7,m.control[3],m.control[4])
M.treatment[[10]] <- c(m.control[1]+4.5,m.control[2]+2.7,m.control[3]+2.7,m.control[4])
M.treatment[[11]] <- c(m.control[1]+4.5,m.control[2]+2.7,m.control[3],m.control[4]+4.5)
M.treatment[[12]] <- c(m.control[1]+2.7,m.control[2]+4.5,m.control[3]+2.7,m.control[4])

nsims <- 5000

task_id <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID", unset=1))
nu.zeta.vec <- c(1.5,1,0.5,0.33,0.25,0.125)
nu.zeta <- nu.zeta.vec[task_id]


Sim_EXNEX <-  mclapply(M.treatment,Simulation,nu.zeta=nu.zeta,Sims=nsims,q0,K,sigma,m.control,sd.control,sd.treatment,Nobs,Basket,Tk,pi,m.alpha,nu.alpha,m.eta,nu.eta,m.nex,nu.nex,Basket2,Tk2,sd.control2,sd.treatment2,m.control2,mc.cores=13)
saveRDS(Sim_EXNEX,file=paste0('Sim_4Baskets_EXNEX_zeta_',task_id,'.rds'))


#3-Basket Design
mu.hist <- c(3.044118,1.751445,1.867925)
sigma2.hist <- c(133.8363,66.48735,110.3033)
n.hist <- c(68,173,53)
power <- 0.5

K <- 3
sigma <- 9

SS <- c(24,36+16,14)
Basket <- c(rep(1,SS[1]),rep(2,SS[2]),rep(3,SS[3]))
Tk <- c(rep(0,12),rep(1,12),rep(0,18),rep(1,18),rep(0,8),rep(1,8),rep(0,7),rep(1,7))


pi <- matrix(0.5,nrow=K,ncol=2)
pi.alpha <- matrix(0.5,nrow=K,ncol=2)
Nobs <- 90

m.alpha <- rep(0,K)
nu.alpha <- rep(100,K)
m.eta <- 0
nu.eta <- 10
m.nex <- rep(0,K)
nu.nex <- rep(10,K)
q0 <- rep(0,K)

m.control <- c(3.044118,1.751445,1.867925)
sd.control <- rep(9,K)
sd.treatment <- rep(9,K)

Basket2 <- c(rep(1,SS[1]),rep(2,36),rep(3,16),rep(4,14))
Tk2 <- c(rep(0,12),rep(1,12),rep(0,18),rep(1,18),rep(0,8),rep(1,8),rep(0,7),rep(1,7))
m.control2  <- c(3.044118,1.751445,1.751445,1.867925)
sd.control2 <- rep(9,4)
sd.treatment2 <- rep(9,4)


M.treatment <- list()
M.treatment[[1]] <- c(m.control[1],m.control[2],m.control[2],m.control[3])
M.treatment[[2]] <- c(m.control[1]+4.5,m.control[2],m.control[2],m.control[3])
M.treatment[[3]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[2],m.control[3])
M.treatment[[4]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[2]+4.5,m.control[3])
M.treatment[[5]] <- c(m.control[1],m.control[2]+4.5,m.control[2]+4.5,m.control[3]+4.5)
M.treatment[[6]] <- c(m.control[1]+4.5,m.control[2],m.control[2]+4.5,m.control[3]+4.5)
M.treatment[[7]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[2],m.control[3]+4.5)
M.treatment[[8]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[2]+4.5,m.control[3]+4.5)
M.treatment[[9]] <- c(m.control[1]+4.5,m.control[2]+2.7,m.control[2],m.control[3])
M.treatment[[10]] <- c(m.control[1]+4.5,m.control[2]+2.7,m.control[2]+2.7,m.control[3])
M.treatment[[11]] <- c(m.control[1]+4.5,m.control[2]+2.7,m.control[2],m.control[3]+4.5)
M.treatment[[12]] <- c(m.control[1]+2.7,m.control[2]+4.5,m.control[2]+2.7,m.control[3])

nsims <- 5000

task_id <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID", unset=1))
nu.zeta.vec <- c(1.5,1,0.5,0.33,0.25,0.125)
nu.zeta <- nu.zeta.vec[task_id]


Sim_EXNEX <-  mclapply(M.treatment,Simulation,nu.zeta=nu.zeta,Sims=nsims,q0,K,sigma,m.control,sd.control,sd.treatment,Nobs,Basket,Tk,pi,m.alpha,nu.alpha,m.eta,nu.eta,m.nex,nu.nex,Basket2,Tk2,sd.control2,sd.treatment2,m.control2,mc.cores=13)
saveRDS(Sim_EXNEX,file=paste0('Sim_3Baskets_EXNEX_zeta_',task_id,'.rds'))

#2-Basket Design
mu.hist <- c(2.528926,1.751445)
sigma2.hist <- c(86.6367,66.48735)
n.hist <- c(121,173)
power <- 0.5

K <- 2
sigma <- 9

SS <- c(24+14,36+16)
Basket <- c(rep(1,SS[1]),rep(2,SS[2]))
Tk <- c(rep(0,12),rep(1,12),rep(0,7),rep(1,7),rep(0,18),rep(1,18),rep(0,8),rep(1,8))


Basket2 <- c(rep(1,24),rep(2,14),rep(3,36),rep(4,16))
Tk2 <- c(rep(0,12),rep(1,12),rep(0,7),rep(1,7),rep(0,18),rep(1,18),rep(0,8),rep(1,8))
m.control2  <- c(2.528926,2.528926,1.751445,1.751445)
sd.control2 <- rep(9,4)
sd.treatment2 <- rep(9,4)

pi <- matrix(0.5,nrow=K,ncol=2)
pi.alpha <- matrix(0.5,nrow=K,ncol=2)

Nobs <- 90

m.alpha <- rep(0,K)
nu.alpha <- rep(100,K)
m.eta <- 0
nu.eta <- 10
m.nex <- rep(0,K)
nu.nex <- rep(10,K)
q0 <- rep(0,K)

m.control <- c(2.528926,1.751445)
sd.control <- rep(9,K)
sd.treatment <- rep(9,K)

M.treatment <- list()
M.treatment[[1]] <- c(m.control[1],m.control[1],m.control[2],m.control[2])
M.treatment[[2]] <- c(m.control[1]+4.5,m.control[1],m.control[2],m.control[2])
M.treatment[[3]] <- c(m.control[1]+4.5,m.control[1],m.control[2]+4.5,m.control[2])
M.treatment[[4]] <- c(m.control[1]+4.5,m.control[1],m.control[2]+4.5,m.control[2]+4.5)
M.treatment[[5]] <- c(m.control[1],m.control[1]+4.5,m.control[2]+3.4,m.control[2]+4.5)
M.treatment[[6]] <- c(m.control[1]+4.5,m.control[1]+4.5,m.control[2],m.control[2]+4.5)
M.treatment[[7]] <- c(m.control[1]+4.5,m.control[1]+4.5,m.control[2]+4.5,m.control[2])
M.treatment[[8]] <- c(m.control[1]+4.5,m.control[1]+4.5,m.control[2]+4.5,m.control[2]+4.5)
M.treatment[[9]] <- c(m.control[1]+4.5,m.control[1],m.control[2]+2.7,m.control[2])
M.treatment[[10]] <- c(m.control[1]+4.5,m.control[1],m.control[2]+2.7,m.control[2]+2.7)
M.treatment[[11]] <- c(m.control[1]+4.5,m.control[1]+4.5,m.control[2]+2.7,m.control[2])
M.treatment[[12]] <- c(m.control[1]+2.7,m.control[1],m.control[2]+4.5,m.control[2]+2.7)

nsims <- 5000

task_id <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID", unset=1))
nu.zeta.vec <- c(1.5,1,0.5,0.33,0.25,0.125)
nu.zeta <- nu.zeta.vec[task_id]


Sim_EXNEX <-  mclapply(M.treatment,Simulation,nu.zeta=nu.zeta,Sims=nsims,q0,K,sigma,m.control,sd.control,sd.treatment,Nobs,Basket,Tk,pi,m.alpha,nu.alpha,m.eta,nu.eta,m.nex,nu.nex,Basket2,Tk2,sd.control2,sd.treatment2,m.control2,mc.cores=13)
saveRDS(Sim_EXNEX,file=paste0('Sim_2Baskets_EXNEX_zeta_',task_id,'.rds'))


#EXppNEX (BDB-HD) Model Simulation----------
Simulation <- function(M.treatment,nu.zeta,Sims,q0,K,sigma,m.control,sd.control,sd.treatment,Nobs,Basket,Tk,pi,m.alpha,nu.alpha,m.eta,nu.eta,m.nex,nu.nex,mu.hist,sigma2.hist,n.hist,power,pi.alpha,Basket2,Tk2,sd.control2,sd.treatment2,m.control2){
  m.treatment <- M.treatment
  post.prob <- matrix(NA,ncol=K,nrow=Sims)
  pointests <- matrix(NA,ncol=K,nrow=Sims)
  Nobs <- length(Basket)
  y <- rep(0,Nobs)
  Prob.fun <- function(x){fun<-sum(x>q0)/length(x)
  return(fun)}
  for(j in 1:Sims){
    for(i in 1:Nobs){ #Generate Data for each individual i 
      if(Tk2[i]==0){
        y[i] <- rnorm(1,m.control2[Basket2[i]],sd=sd.control2[Basket2[i]])
      }else{
        y[i] <- rnorm(1,m.treatment[Basket2[i]],sd=sd.treatment2[Basket2[i]])
      }
    }
    jags.data <- list('K'=K,'Nobs'=Nobs,'y'=y,'Basket'=Basket,'T'=Tk,'pi'=pi,
                      'm.alpha'=m.alpha,'nu.alpha'=nu.alpha,'m.eta'=m.eta,'nu.eta'=nu.eta,
                      'nu.zeta'=nu.zeta,'m.nex'=m.nex,'nu.nex'=nu.nex,'pi.alpha'=pi.alpha,
                      'mu.hist'=mu.hist,'sigma2.hist'=sigma2.hist,'n.hist'=n.hist,'power'=power)
    jags.fit <- jags.model(file='EXppNEX_synapse.txt',data=jags.data,n.adapt=10000,n.chains=4,quiet=T)
    samples <- coda.samples(jags.fit,variable.names=c('theta'),n.iter=10000,silent=T)
    samples <- as.matrix(samples[[1]])
    for(p in 1:K){
      post.prob[j,p] <- sum(samples[,p]>q0[p])/length(samples[,p])
    }
    #post.prob[j,] <- apply(samples,2,Prob.fun)
    pointests[j,] <- colMeans(samples)
    print(j)
  }
  mean.pointests <- colMeans(pointests)
  sd.pointests <- apply(pointests,2,sd)
  results <- list('PostProb'=post.prob,'Mean Point Estimates'=mean.pointests,'Sd Point Estimates'=sd.pointests)
  return(results)
}


#4-Basket design
mu.hist <- c(3.044118,1.415254,2.472727,1.867925)
sigma2.hist <- c(133.8363,60.05638,79.52198,110.3033)
n.hist <- c(68,118,55,53)
power <- 0.5

K <- 4
sigma <- 9

SS <- c(24,36,16,14)

Basket <- c(rep(1,SS[1]),rep(2,SS[2]),rep(3,SS[3]),rep(4,SS[4]))
Tk <- c(rep(0,8),rep(1,16),rep(0,12),rep(1,24),rep(0,5),rep(1,11),rep(0,5),rep(1,9))


pi <- matrix(0.5,nrow=K,ncol=2)
pi.alpha <- matrix(0.5,nrow=K,ncol=2)
Nobs <- 90

m.alpha <- rep(0,K)
nu.alpha <- rep(100,K)
m.eta <- 0
nu.eta <- 10
m.nex <- rep(0,K)
nu.nex <- rep(10,K)
q0 <- rep(0,K)

m.control <- c(3.044118,1.415254,2.472727,1.867925)
sd.control <- rep(9,K)
sd.treatment <- rep(9,K)

Basket2 <- Basket
Tk2 <- Tk
m.control2 <- m.control
sd.control2 <- rep(9,4)
sd.treatment2 <- rep(9,4)



M.treatment <- list()
M.treatment[[1]] <- c(m.control[1],m.control[2],m.control[3],m.control[4])
M.treatment[[2]] <- c(m.control[1]+4.5,m.control[2],m.control[3],m.control[4])
M.treatment[[3]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[3],m.control[4])
M.treatment[[4]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[3]+4.5,m.control[4])
M.treatment[[5]] <- c(m.control[1],m.control[2]+4.5,m.control[3]+4.5,m.control[4]+4.5)
M.treatment[[6]] <- c(m.control[1]+4.5,m.control[2],m.control[3]+4.5,m.control[4]+4.5)
M.treatment[[7]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[3],m.control[4]+4.5)
M.treatment[[8]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[3]+4.5,m.control[4]+4.5)
M.treatment[[9]] <- c(m.control[1]+4.5,m.control[2]+2.7,m.control[3],m.control[4])
M.treatment[[10]] <- c(m.control[1]+4.5,m.control[2]+2.7,m.control[3]+2.7,m.control[4])
M.treatment[[11]] <- c(m.control[1]+4.5,m.control[2]+2.7,m.control[3],m.control[4]+4.5)
M.treatment[[12]] <- c(m.control[1]+2.7,m.control[2]+4.5,m.control[3]+2.7,m.control[4])

nsims <- 5000

task_id <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID", unset=1))
nu.zeta.vec <- c(1.5,1,0.5,0.33,0.25,0.125)
nu.zeta <- nu.zeta.vec[task_id]


Sim_EXppNEX <-  mclapply(M.treatment,Simulation,nu.zeta=nu.zeta,Sims=nsims,q0,K,sigma,m.control,sd.control,sd.treatment,Nobs,Basket,Tk,pi,m.alpha,nu.alpha,m.eta,nu.eta,m.nex,nu.nex,mu.hist,sigma2.hist,n.hist,power,pi.alpha,Basket2,Tk2,sd.control2,sd.treatment2,m.control2,mc.cores=13)
saveRDS(Sim_EXppNEX,file=paste0('Sim_4Baskets_EXppNEX_zeta_',task_id,'.rds'))

#3-Basket Design
mu.hist <- c(3.044118,1.751445,1.867925)
sigma2.hist <- c(133.8363,66.48735,110.3033)
n.hist <- c(68,173,53)
power <- 0.5

K <- 3
sigma <- 9

SS <- c(24,36+16,14)
Basket <- c(rep(1,SS[1]),rep(2,SS[2]),rep(3,SS[3]))
Tk <- c(rep(0,8),rep(1,16),rep(0,12),rep(1,24),rep(0,5),rep(1,11),rep(0,5),rep(1,9))


pi <- matrix(0.5,nrow=K,ncol=2)
pi.alpha <- matrix(0.5,nrow=K,ncol=2)
Nobs <- 90

m.alpha <- rep(0,K)
nu.alpha <- rep(100,K)
m.eta <- 0
nu.eta <- 10
m.nex <- rep(0,K)
nu.nex <- rep(10,K)
q0 <- rep(0,K)


m.control <- c(3.044118,1.751445,1.867925)
sd.control <- rep(9,K)
sd.treatment <- rep(9,K)

Basket2 <- c(rep(1,SS[1]),rep(2,36),rep(3,16),rep(4,14))
Tk2 <- c(rep(0,8),rep(1,16),rep(0,12),rep(1,24),rep(0,5),rep(1,11),rep(0,5),rep(1,9))
m.control2  <- c(3.044118,1.751445,1.751445,1.867925)
sd.control2 <- rep(9,4)
sd.treatment2 <- rep(9,4)




M.treatment <- list()
M.treatment[[1]] <- c(m.control[1],m.control[2],m.control[2],m.control[3])
M.treatment[[2]] <- c(m.control[1]+4.5,m.control[2],m.control[2],m.control[3])
M.treatment[[3]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[2],m.control[3])
M.treatment[[4]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[2]+4.5,m.control[3])
M.treatment[[5]] <- c(m.control[1],m.control[2]+4.5,m.control[2]+4.5,m.control[3]+4.5)
M.treatment[[6]] <- c(m.control[1]+4.5,m.control[2],m.control[2]+4.5,m.control[3]+4.5)
M.treatment[[7]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[2],m.control[3]+4.5)
M.treatment[[8]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[2]+4.5,m.control[3]+4.5)
M.treatment[[9]] <- c(m.control[1]+4.5,m.control[2]+2.7,m.control[2],m.control[3])
M.treatment[[10]] <- c(m.control[1]+4.5,m.control[2]+2.7,m.control[2]+2.7,m.control[3])
M.treatment[[11]] <- c(m.control[1]+4.5,m.control[2]+2.7,m.control[2],m.control[3]+4.5)
M.treatment[[12]] <- c(m.control[1]+2.7,m.control[2]+4.5,m.control[2]+2.7,m.control[3])

nsims <- 5000

task_id <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID", unset=1))
nu.zeta.vec <- c(1.5,1,0.5,0.33,0.25,0.125)
nu.zeta <- nu.zeta.vec[task_id]


Sim_EXppNEX <-  mclapply(M.treatment,Simulation,nu.zeta=nu.zeta,Sims=nsims,q0,K,sigma,m.control,sd.control,sd.treatment,Nobs,Basket,Tk,pi,m.alpha,nu.alpha,m.eta,nu.eta,m.nex,nu.nex,mu.hist,sigma2.hist,n.hist,power,pi.alpha,Basket2,Tk2,sd.control2,sd.treatment2,m.control2,mc.cores=13)
saveRDS(Sim_EXppNEX,file=paste0('Sim_3Baskets_EXppNEX_zeta_',task_id,'.rds'))

#2-Basket design
mu.hist <- c(2.528926,1.751445)
sigma2.hist <- c(86.6367,66.48735)
n.hist <- c(121,173)
power <- 0.5

K <- 2
sigma <- 9

SS <- c(24+14,36+16)
Basket <- c(rep(1,SS[1]),rep(2,SS[2]))
Tk <- c(rep(0,8),rep(1,16),rep(0,5),rep(1,9),rep(0,12),rep(1,24),rep(0,5),rep(1,11))


pi <- matrix(0.5,nrow=K,ncol=2)
pi.alpha <- matrix(0.5,nrow=K,ncol=2)
Nobs <- 90

m.alpha <- rep(0,K)
nu.alpha <- rep(100,K)
m.eta <- 0
nu.eta <- 10
m.nex <- rep(0,K)
nu.nex <- rep(10,K)
q0 <- rep(0,K)


m.control <- c(2.528926,1.751445)
sd.control <- rep(9,K)
sd.treatment <- rep(9,K)

Basket2 <- c(rep(1,24),rep(2,14),rep(3,36),rep(4,16))
Tk2 <- c(rep(0,8),rep(1,16),rep(0,5),rep(1,9),rep(0,12),rep(1,24),rep(0,5),rep(1,11))
m.control2  <- c(2.528926,2.528926,1.751445,1.751445)
sd.control2 <- rep(9,4)
sd.treatment2 <- rep(9,4)



M.treatment <- list()
M.treatment[[1]] <- c(m.control[1],m.control[1],m.control[2],m.control[2])
M.treatment[[2]] <- c(m.control[1]+4.5,m.control[1],m.control[2],m.control[2])
M.treatment[[3]] <- c(m.control[1]+4.5,m.control[1],m.control[2]+4.5,m.control[2])
M.treatment[[4]] <- c(m.control[1]+4.5,m.control[1],m.control[2]+4.5,m.control[2]+4.5)
M.treatment[[5]] <- c(m.control[1],m.control[1]+4.5,m.control[2]+3.4,m.control[2]+4.5)
M.treatment[[6]] <- c(m.control[1]+4.5,m.control[1]+4.5,m.control[2],m.control[2]+4.5)
M.treatment[[7]] <- c(m.control[1]+4.5,m.control[1]+4.5,m.control[2]+4.5,m.control[2])
M.treatment[[8]] <- c(m.control[1]+4.5,m.control[1]+4.5,m.control[2]+4.5,m.control[2]+4.5)
M.treatment[[9]] <- c(m.control[1]+4.5,m.control[1],m.control[2]+2.7,m.control[2])
M.treatment[[10]] <- c(m.control[1]+4.5,m.control[1],m.control[2]+2.7,m.control[2]+2.7)
M.treatment[[11]] <- c(m.control[1]+4.5,m.control[1]+4.5,m.control[2]+2.7,m.control[2])
M.treatment[[12]] <- c(m.control[1]+2.7,m.control[1],m.control[2]+4.5,m.control[2]+2.7)

nsims <- 5000

task_id <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID", unset=1))
nu.zeta.vec <- c(1.5,1,0.5,0.33,0.25,0.125)
nu.zeta <- nu.zeta.vec[task_id]


Sim_EXppNEX <-  mclapply(M.treatment,Simulation,nu.zeta=nu.zeta,Sims=nsims,q0,K,sigma,m.control,sd.control,sd.treatment,Nobs,Basket,Tk,pi,m.alpha,nu.alpha,m.eta,nu.eta,m.nex,nu.nex,mu.hist,sigma2.hist,n.hist,power,pi.alpha,Basket2,Tk2,sd.control2,sd.treatment2,m.control2,mc.cores=13)
saveRDS(Sim_EXppNEX,file=paste0('Sim_2Baskets_EXppNEX_zeta_',task_id,'.rds'))


#Pooled Design ---------
Simulation <- function(M.treatment,Sims,q0,K,sigma,m.control,sd.control,sd.treatment,Nobs,Basket,Tk,m.alpha,nu.alpha,m.nex,nu.nex){
  m.treatment <- M.treatment
  post.prob <- matrix(NA,ncol=K,nrow=Sims)
  pointests <- matrix(NA,ncol=K,nrow=Sims)
  Nobs <- length(Basket)
  y <- rep(0,Nobs)
  Prob.fun <- function(x){fun<-sum(x>q0)/length(x)
  return(fun)}
  true <- as.numeric(m.treatment-m.control>0)
  for(j in 1:Sims){
    for(i in 1:Nobs){ #Generate Data for each individual i 
      if(Tk[i]==0){
        y[i] <- rnorm(1,m.control[Basket[i]],sd=sd.control[Basket[i]])
      }else{
        y[i] <- rnorm(1,m.treatment[Basket[i]],sd=sd.treatment[Basket[i]])
      }
    }
    jags.data <- list('sigma'=sigma,'Nobs'=length(Tk),'y'=y,'T'=Tk,
                      'm.alpha'=m.alpha,'nu.alpha'=nu.alpha,
                      'm.nex'=m.nex,'nu.nex'=nu.nex)
    jags.fit <- jags.model(file='CompletePooling.txt',data=jags.data,n.adapt=10000,n.chains=4,quiet=T)
    samples <- coda.samples(jags.fit,variable.names=c('theta'),n.iter=10000,silent=T)
    samples <- as.matrix(samples[[1]])
    post.prob[j,] <- apply(samples,2,Prob.fun)
    pointests[j,] <- colMeans(samples)
    print(j)
    
  }
  mean.pointests <- colMeans(pointests)
  sd.pointests <- apply(pointests,2,sd)
  results <- list('PostProb'=post.prob,'Mean Point Estimates'=mean.pointests,'Sd Point Estimates'=sd.pointests)
  return(results)
}

K <- 4
sigma <- 9

SS <- c(24,36,16,14)
Basket <- c(rep(1,SS[1]),rep(2,SS[2]),rep(3,SS[3]),rep(4,SS[4]))
Tk <- c(rep(0,12),rep(1,12),rep(0,18),rep(1,18),rep(0,8),rep(1,8),rep(0,7),rep(1,7))

Nobs <- 90

m.alpha <- 0
nu.alpha <- 100
m.nex <- 0
nu.nex <- 10
q0 <- rep(0,K)


m.control <- c(3.044118,1.415254,2.472727,1.867925)
sd.control <- rep(9,K)
sd.treatment <- rep(9,K)


M.treatment <- list()
M.treatment[[1]] <- c(m.control[1],m.control[2],m.control[3],m.control[4])
M.treatment[[2]] <- c(m.control[1]+4.5,m.control[2],m.control[3],m.control[4])
M.treatment[[3]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[3],m.control[4])
M.treatment[[4]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[3]+4.5,m.control[4])
M.treatment[[5]] <- c(m.control[1],m.control[2]+4.5,m.control[3]+4.5,m.control[4]+4.5)
M.treatment[[6]] <- c(m.control[1]+4.5,m.control[2],m.control[3]+4.5,m.control[4]+4.5)
M.treatment[[7]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[3],m.control[4]+4.5)
M.treatment[[8]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[3]+4.5,m.control[4]+4.5)
M.treatment[[9]] <- c(m.control[1]+4.5,m.control[2]+2.7,m.control[3],m.control[4])
M.treatment[[10]] <- c(m.control[1]+4.5,m.control[2]+2.7,m.control[3]+2.7,m.control[4])
M.treatment[[11]] <- c(m.control[1]+4.5,m.control[2]+2.7,m.control[3],m.control[4]+4.5)
M.treatment[[12]] <- c(m.control[1]+2.7,m.control[2]+4.5,m.control[3]+2.7,m.control[4])


nsims <- 5000

Sim_Ind <- mclapply(M.treatment,Simulation,Sims=nsims,q0,K,sigma,m.control,sd.control,sd.treatment,Nobs,Basket,Tk,m.alpha,nu.alpha,m.nex,nu.nex,mc.cores = 6)
save(Sim_Ind,file='Sim_Pooled_Jan26_HistoricMeans.RData')


#Independent Model---------
Simulation <- function(M.treatment,Sims,q0,K,sigma,m.control,sd.control,sd.treatment,Nobs,Basket,Tk,m.alpha,nu.alpha,m.nex,nu.nex,Basket2,Tk2,sd.control2,sd.treatment2,m.control2){
  m.treatment <- M.treatment
  post.prob <- matrix(NA,ncol=K,nrow=Sims)
  pointests <- matrix(NA,ncol=K,nrow=Sims)
  Nobs <- length(Basket)
  y <- rep(0,Nobs)
  Prob.fun <- function(x){fun<-sum(x>q0)/length(x)
  return(fun)}
  true <- as.numeric(m.treatment-m.control>0)
  for(j in 1:Sims){
    set.seed(j+42)
    for(i in 1:Nobs){ #Generate Data for each individual i 
      if(Tk[i]==0){
        y[i] <- rnorm(1,m.control2[Basket2[i]],sd=sd.control2[Basket2[i]])
      }else{
        y[i] <- rnorm(1,m.treatment[Basket2[i]],sd=sd.treatment2[Basket2[i]])
      }
    }
    jags.data <- list('K'=K,'sigma'=sigma,'Nobs'=length(Tk),'y'=y,'Basket'=Basket,'T'=Tk,
                      'm.alpha'=m.alpha,'nu.alpha'=nu.alpha,
                      'm.nex'=m.nex,'nu.nex'=nu.nex)
    jags.fit <- jags.model(file='IndNormalRandomized.txt',data=jags.data,n.adapt=10000,n.chains=4,quiet=T)
    samples <- coda.samples(jags.fit,variable.names=c('theta'),n.iter=10000,silent=T)
    samples <- as.matrix(samples[[1]])
    post.prob[j,] <- apply(samples,2,Prob.fun)
    pointests[j,] <- colMeans(samples)
    print(j)
    
  }
  mean.pointests <- colMeans(pointests)
  sd.pointests <- apply(pointests,2,sd)
  results <- list('PostProb'=post.prob,'Mean Point Estimates'=mean.pointests,'Sd Point Estimates'=sd.pointests)
  return(results)
}

#4 Baskets
K <- 4
sigma <- 9

SS <- c(24,36,16,14)
Basket <- c(rep(1,SS[1]),rep(2,SS[2]),rep(3,SS[3]),rep(4,SS[4]))
Tk <- c(rep(0,12),rep(1,12),rep(0,18),rep(1,18),rep(0,8),rep(1,8),rep(0,7),rep(1,7))

pi <- matrix(0.5,nrow=K,ncol=2)
pi.alpha <- matrix(0.5,nrow=K,ncol=2)

Nobs <- 90

m.alpha <- rep(0,K)
nu.alpha <- rep(100,K)
m.eta <- 0
nu.eta <- 10
m.nex <- rep(0,K)
nu.nex <- rep(10,K)
q0 <- rep(0,K)


m.control <- c(3.044118,1.415254,2.472727,1.867925)
sd.control <- rep(9,K)
sd.treatment <- rep(9,K)

M.treatment <- list()
M.treatment[[1]] <- c(m.control[1],m.control[2],m.control[3],m.control[4])
M.treatment[[2]] <- c(m.control[1]+4.5,m.control[2],m.control[3],m.control[4])
M.treatment[[3]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[3],m.control[4])
M.treatment[[4]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[3]+4.5,m.control[4])
M.treatment[[5]] <- c(m.control[1],m.control[2]+4.5,m.control[3]+4.5,m.control[4]+4.5)
M.treatment[[6]] <- c(m.control[1]+4.5,m.control[2],m.control[3]+4.5,m.control[4]+4.5)
M.treatment[[7]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[3],m.control[4]+4.5)
M.treatment[[8]] <- c(m.control[1]+4.5,m.control[2]+4.5,m.control[3]+4.5,m.control[4]+4.5)
M.treatment[[9]] <- c(m.control[1]+4.5,m.control[2]+2.7,m.control[3],m.control[4])
M.treatment[[10]] <- c(m.control[1]+4.5,m.control[2]+2.7,m.control[3]+2.7,m.control[4])
M.treatment[[11]] <- c(m.control[1]+4.5,m.control[2]+2.7,m.control[3],m.control[4]+4.5)
M.treatment[[12]] <- c(m.control[1]+2.7,m.control[2]+4.5,m.control[3]+2.7,m.control[4])


nsims <- 5000

Basket2 <- Basket
Tk2 <- Tk
m.control2 <- m.control
sd.control2 <- rep(9,4)
sd.treatment2 <- rep(9,4)
#
Sim_Ind <- mclapply(M.treatment,Simulation,Sims=nsims,q0,K,sigma,m.control,sd.control,sd.treatment,Nobs,Basket,Tk,m.alpha,nu.alpha,m.nex,nu.nex,Basket2,Tk2,sd.control2,sd.treatment2,m.control2,mc.cores = 6)
save(Sim_Ind,file='Sim_Independent_4Baskets_HistoricMeans.RData')