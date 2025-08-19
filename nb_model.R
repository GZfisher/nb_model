source("preprocess.R")

# Fit model
reg_nb <- glm.nb(
  n_events ~ treatment + strata + offset(log(time_at_risk/365.25)), 
  data = aaer
  # ,family = negative.binomial(1)
  # 和SAS的区别：计算NB分布的theta时，用MLE估计出来的值会有差异。
  # NB是一种超额离散建模，var = u + u^2/theta，theta越大，NB分布越接近泊松分布（u=var）
  # 当theta超过10时，可以直接用泊松回归进行建模，说明样本间的异质性不大（每个患者单位时间内的发病数比较接近）
  # 当theta比较小时，说明样本较强离散，模型能更好捕捉高事件数的个体。
)

# Results
summary(reg_nb, infer = TRUE, conf.int = TRUE)

emmeans_fit <- emmeans::emmeans(reg_nb, spec = "treatment", offset = log(1))
sum_emmeans <- summary(emmeans_fit)
emmeans_contrasts <- emmeans::contrast(emmeans_fit, method = "trt.vs.ctrl", ref = "AS MDI", level = 0.95)
sum_contrasts <- summary(
  emmeans_contrasts,
  # Derive confidence intervals, t-tests and p-values.
  infer = TRUE,
  # Do not adjust the p-values for multiplicity.
  adjust = "none"
)
