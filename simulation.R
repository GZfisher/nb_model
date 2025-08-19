#   Project     : Airsupra/PT027
#   Indication  : Asthma
#   Study       : adolescents, China join
#   Program     : pt027_adolescent_cn_impact.R
#   Author      : Ales Kotalik, Chloe Wu
#   Environment : Desktop RStudio v4 above
#   Description : impact of China join to overall Bayesian power


library(MASS)
library(RBesT)
library(dplyr)


#analysis with CN
#assumptions in adolescents
RR_null <- 1 #null hypothesis
RR <- 0.75 #assumed rate ratio in ex_cn population
RR_cn <- 0.875 #assumed rate ratio in cn population
plrate <- 0.6 #annualized event rate in control arm
pdropout <- 0.1 #drop out rate
disp <- 2 #dispersion parameter
n <- 400 #overall sample size
n_cn <- 80 #China sample size
p <- 1/2 #proportion of sample size in trt arm
w=0.5 #prior weight
method="RMP_pac"

#Variables for simulations
index <- 0
nsim <- 1
out <- matrix(NA, nrow = nsim, ncol = 8)

#simulation for OCs
for(i in 1:nsim){
  index <- index+1
  
  #simulate non-Chinese data:
  bt <- log(RR)
  b0 <- log(plrate)
  
  trt <- rep(0, n-n_cn)
  trt[sample(1:(n-n_cn), size=(n-n_cn)*p, replace=F)] <- 1
  
  ##simulate follow-up time
  t <- rep(1,n-n_cn)
  shortFup <- runif(n-n_cn)<pdropout
  t[shortFup] <- runif(sum(shortFup))
  xb <- t*exp(b0+bt*trt)
  
  ##outcome
  Y <- rnbinom(n = n-n_cn, mu = xb, size = 1/disp)
  primary_ex_cn <- data.frame(Y,trt,t)
  
  
  #simulate Chinese data:
  bt_cn <- log(RR_cn)
  
  trt_cn <- rep(0, n_cn)
  trt_cn[sample(1:n_cn, size=n_cn*p, replace=F)] <- 1
  
  ##simulate follow-up time
  t_cn <- rep(1,n_cn)
  shortFup_cn <- runif(n_cn)<pdropout
  t_cn[shortFup_cn] <- runif(sum(shortFup_cn))
  xb_cn <- t_cn*exp(b0+bt_cn*trt_cn)
  
  ##outcome
  Y_cn <- rnbinom(n = n_cn, mu = xb_cn, size = 1/disp)
  primary_cn <- data.frame(Y_cn,trt_cn,t_cn)
  primary_cn <- primary_cn %>% 
    rename("Y" = "Y_cn",
           "trt" = "trt_cn",
           "t" = "t_cn")
  
  
  #combine ex_cn and cn data
  primary <- rbind(primary_ex_cn, primary_cn)
  
  
  #analysis
  if(method == "RMP_pac") {
    #RMP implementation using package
    #get the informative prior
    
    # plug in real Mandala results:
    #efficacy estimand:
    # m_adult <- log(0.76);
    # v_adult <- ((log(0.93)-log(0.76))/qnorm(0.975))^2
    
    #trt policy:
    m_adult <- log(0.75);
    v_adult <- ((log(0.91)-log(0.75))/qnorm(0.975))^2
    
    
    #get the pediatric values
    fmla <- as.formula(
      paste(c("Y~trt+offset(log(t))"), 
            collapse=" + "))
    fit2<- glm.nb(fmla, data=primary)
    y_ped <- summary(fit2)$coefficients[2,1]
    v_ped <- (summary(fit2)$coefficients[2,2])^2
    
    pointest_kid <- exp(y_ped)
    
    #set non-informative prior pars
    m_weak=0
    v_weak=v_ped*nrow(primary)
    
    
    # robust mixture prior
    adult.prior <- mixnorm(adult=c(1, m_adult, sqrt(v_adult)), sigma=sqrt(v_weak))
    #instead of just using the 12+ results can yield the single prior result using MAP or something- probably doesn't make difference
    
    robust.mix.prior <- robustify(adult.prior, weight=(1-w), m=0, n=1)
    # calculate posterior
    ped.posterior <- postmix(robust.mix.prior, m=y_ped, se=sqrt(v_ped))
    pointest <- exp(qmix(ped.posterior, c(0.5)))
    CrI <- exp(qmix(ped.posterior, c(0.025, 0.975)))
    ess <- ess(ped.posterior,  method = "elir")
    evt_nb <- sum(primary$Y)
    
    
  } else if(method == "PRIMARY2") {
    #traditional frequentist analysis
    fmla <- as.formula(
      paste(c("Y~trt+offset(log(t))"), 
            collapse=" + "))
    #fit a traditional NB model, if it has convergence issues, default to poisson model- this mimics the behavior of SAS
    fit1<- glm.nb(fmla, data=primary)
    
    pointest_kid <- coef(fit1)[2]
    CI <- confint(fit1, level = 0.95)[2,]
    ess=0
    
  }
  
  out[index,1] <- w
  out[index,2] <- n
  out[index,3] <- pointest_kid
  out[index,4] <- pointest
  out[index,5] <- CrI[1]
  out[index,6] <- CrI[2]
  out[index,7] <- ess
  out[index,8] <- evt_nb
} 

##Summarize the operating characteristics 
out <- data.frame(out)  
colnames(out) <- c("weight", "SS", "RR.nb", "RR.Post", "CrI.lower", "CrI.upper", "ESS", "events")

OCs <- out %>% summarise(Type1_1 = mean(CrI.upper < 1),
                         Type1_2 = mean(CrI.upper < 1) + mean(CrI.lower > 1),
                         Power_min = mean(CrI.upper < 1),
                         MeanObs = mean(RR.nb),
                         MeanPost = mean(RR.Post),
                         WorstWin = max(RR.nb[CrI.upper < 1]),
                         MeanESS = mean(ESS),
                         MeanEbSS = mean(ESS-SS),
                         PctEbSS = MeanEbSS/MeanESS*100)







#analysis without CN
#assumptions in adolescents
RR_null <- 1 #null hypothesis
RR <- 0.75 #assumed rate ratio in ex_cn population
#RR_cn <- 1 #assumed rate ratio in cn population
plrate <- 0.6 #annualized event rate in control arm
pdropout <- 0.1 #drop out rate
disp <- 2 #dispersion parameter
n <- 400 #overall sample size
n_cn <- 40 #China sample size
p <- 1/2 #proportion of sample size in trt arm
w=0.5 #prior weight
method="RMP_pac"

#Variables for simulations
index <- 0
nsim <- 10000
out <- matrix(NA, nrow = nsim, ncol = 8)

#simulation for OCs
for(i in 1:nsim){
  index <- index+1
  
  #simulate non-Chinese data:
  bt <- log(RR)
  b0 <- log(plrate)
  
  trt <- rep(0, n-n_cn)
  trt[sample(1:(n-n_cn), size=(n-n_cn)*p, replace=F)] <- 1
  
  ##simulate follow-up time
  t <- rep(1,n-n_cn)
  shortFup <- runif(n-n_cn)<pdropout
  t[shortFup] <- runif(sum(shortFup))
  xb <- t*exp(b0+bt*trt)
  
  ##outcome
  Y <- rnbinom(n = n-n_cn, mu = xb, size = 1/disp)
  primary_ex_cn <- data.frame(Y,trt,t)
  
  primary <- primary_ex_cn
  
  #analysis
  if(method == "RMP_pac") {
    #RMP implementation using package
    #get the informative prior
    
    # plug in real Mandala results:
    #efficacy estimand:
    # m_adult <- log(0.76);
    # v_adult <- ((log(0.93)-log(0.76))/qnorm(0.975))^2
    
    #trt policy:
    m_adult <- log(0.75);
    v_adult <- ((log(0.91)-log(0.75))/qnorm(0.975))^2
    
    
    #get the pediatric values
    fmla <- as.formula(
      paste(c("Y~trt+offset(log(t))"), 
            collapse=" + "))
    fit2<- glm.nb(fmla, data=primary)
    y_ped <- summary(fit2)$coefficients[2,1]
    v_ped <- (summary(fit2)$coefficients[2,2])^2
    
    pointest_kid <- exp(y_ped)
    
    #set non-informative prior pars
    m_weak=0
    v_weak=v_ped*nrow(primary)
    
    
    # robust mixture prior
    adult.prior <- mixnorm(adult=c(1, m_adult, sqrt(v_adult)), sigma=sqrt(v_weak))
    #instead of just using the 12+ results can yield the single prior result using MAP or something- probably doesn't make difference
    
    robust.mix.prior <- robustify(adult.prior, weight=(1-w), m=0, n=1)
    # calculate posterior
    ped.posterior <- postmix(robust.mix.prior, m=y_ped, se=sqrt(v_ped))
    pointest <- exp(qmix(ped.posterior, c(0.5)))
    CrI <- exp(qmix(ped.posterior, c(0.025, 0.975)))
    ess <- ess(ped.posterior,  method = "elir")
    evt_nb <- sum(primary$Y)
    
    
  } else if(method == "PRIMARY2") {
    #traditional frequentist analysis
    fmla <- as.formula(
      paste(c("Y~trt+offset(log(t))"), 
            collapse=" + "))
    #fit a traditional NB model, if it has convergence issues, default to poisson model- this mimics the behavior of SAS
    fit1<- glm.nb(fmla, data=primary)
    
    pointest_kid <- coef(fit1)[2]
    CI <- confint(fit1, level = 0.95)[2,]
    ess=0
    
  }
  
  out[index,1] <- w
  out[index,2] <- n-n_cn
  out[index,3] <- pointest_kid
  out[index,4] <- pointest
  out[index,5] <- CrI[1]
  out[index,6] <- CrI[2]
  out[index,7] <- ess
  out[index,8] <- evt_nb
} 

##Summarize the operating characteristics 
out <- data.frame(out)  
colnames(out) <- c("weight", "SS", "RR.nb", "RR.Post", "CrI.lower", "CrI.upper", "ESS", "events")

OCs <- out %>% summarise(Type1_1 = mean(CrI.upper < 1),
                         Type1_2 = mean(CrI.upper < 1) + mean(CrI.lower > 1),
                         Power_min = mean(CrI.upper < 1),
                         MeanObs = mean(RR.nb),
                         MeanPost = mean(RR.Post),
                         WorstWin = max(RR.nb[CrI.upper < 1]),
                         MeanESS = mean(ESS),
                         MeanEbSS = mean(ESS-SS),
                         PctEbSS = MeanEbSS/MeanESS*100)