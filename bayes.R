source("nb_model.R")
library(RBesT)

mu_infor <- log(0.76)
se_infor <- (log(0.93) - mu_infor)/qnorm(0.975)

mu_model <- summary(reg_nb)$coefficients[2,1]
se_model <- summary(reg_nb)$coefficients[2,2]

mu_ninfo <- 0
se_ninfo <- se_model*sqrt(nrow(aaer))

w = 0.3

prior <- mixnorm(c(1, mu_infor, se_infor))
robust.mix.prior <- robustify(prior, weight=(1-w), m=0, n=1, sigma=se_ninfo)
posterior <- postmix(robust.mix.prior, m=mu_model, se=se_model)
pointest <- exp(qmix(posterior, c(0.5)))
CrI <- exp(qmix(posterior, c(0.025, 0.975)))
ess <- ess(posterior,  method = "elir", sigma=se_ninfo)
prob_0.9 <- pmix(posterior, log(0.9))
prob_1 <- pmix(posterior, 0)
c(pointest, CrI, ess, prob_0.9, prob_1)
