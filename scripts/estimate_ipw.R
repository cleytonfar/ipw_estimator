# attaching packages:
library(dplyr)
library(purrr)
library(stringr)
library(ggplot2)
library(patchwork)
library(cobalt)

# Helper functions ----

# Function to simulate data:
simulate_data = function(n = 10000, ate = 10, subset_col = F) {
  # Simulating covariates
  coefs = c(-3.356872, -9.026512, -1.217066,  5.238513, -5.572188, -1.126686, -4.336238,  5.069192,  9.107510, 3.233129)
  p = length(coefs)
  
  # simulating data:
  X <- matrix(rnorm(n * p), nrow = n, ncol = p)
  colnames(X) <- paste0("X", 1:p)
  df <- as_tibble(X)
  
  # calculating X*Beta: 
  # columns that have an impact on D:
  if (subset_col) {
    idx = seq(1, p, by = 3)
  } else {
    idx = seq(1, p, by = 1)
  }
  #print(idx)
  linpred <- as.vector(X[, idx] %*% coefs[idx])
  # Calculating P(D = 1 | X) = f(X*Beta):
  p_treat <- 1 / (1 + exp(-linpred))
  
  # Determining treatment:
  D <- rbinom(n, 1, p_treat)
  # Resultado com efeito causal + outras variáveis relevantes
  Y <- ate * D + X[,3] + 0.8 * X[,7] - 1.1 * X[,10] + rnorm(n)
  
  # KPI for falsification test: It only depends on X, not D:
  # Fator não observado (viola CIA)
  #U <- rnorm(n) 
  Y_fals <- 1.5*X[,4] - 0.7*X[,7] + rnorm(n)
  # treat column
  df$D <- D
  # Dependent column
  df$Y <- Y
  # falsification column
  df$Y_fals <- Y_fals
  
  # ordering columns:
  df = df %>% select(Y, D, everything())
  
  return(df)
}

## function to calculate IPW estimator:
estimate_ipw = function(df, y_col, treat_col, cov_col, trimming=T) {
  
  # 1. Estimating the propensity score:
  fml = str_c(treat_col, ' ~ ', str_c(cov_col, collapse = ' + '))
  ps_model = glm(as.formula(fml), data = df, family = binomial(link='logit'))
  # add  ps to tbl:
  df = df %>% 
    mutate(pscore = predict(ps_model, type='response'))
  
  # 2. Trimming observations [Crump et al (2009)]
  if (trimming) {
    df = df %>% 
      filter(between(pscore, .1, .9))
  }
  
  # 2. Estimating ATE IPW:
  ## weight for treat
  w1 = df[[treat_col]] / df[['pscore']]
  w1_n = w1 / mean(w1)
  ## weight for control
  w0 = (1 - df[[treat_col]]) / (1 - df[['pscore']])
  w0_n = w0 / mean(w0)
  # Hájek IPW ATE estimator:
  ate_ipw = mean(w1_n*df[[y_col]]) - mean(w0_n*df[[y_col]])
  ate_ipw
  
  # Testing for balancing on observables:
  
  # 1. F-test for joint orthogonality
  fml = str_c(treat_col, ' ~ ', str_c(cov_col, collapse = ' + '))
  fstat_ = summary(lm(as.formula(fml), data = df, weights = w1_n + w0_n))$fstatistic
  p_fstat_ = pf(fstat_[[1]], fstat_[[2]], fstat_[[3]], lower.tail = F)
  
  # 2. SMD balance:
  smd_ = bal.tab(
    df %>% select(all_of(cov_col)),
    treat = df[[treat_col]], 
    weights = w1_n + w0_n, 
    stats = c("mean.diffs"),
    s.d.denom = 'pooled',
    un=T, thresholds = c(m=.1)
  )
  smd_avg = mean(abs(smd_$Balance$Diff.Adj))

  # returning results
  list(ate_ipw = ate_ipw, pvalue_balance = p_fstat_, smd_avg=smd_avg)
}

# 1. CIA: ----
## 1.1 Perfect CIA: Observe Xs ----
## controlling for all covariates that affect D and Y:
sim_cia = vector('list', 1000) 
for(i in seq_along(sim_cia)) {
  sim_cia[[i]] = list(
    Y = estimate_ipw(df = simulate_data(), y_col = 'Y', treat_col = 'D', cov_col = str_c('X', 1:10)),
    falsification = estimate_ipw(df = simulate_data(), y_col = 'Y_fals', treat_col = 'D', cov_col = str_c('X', 1:10))
  )   
}

p11 = tibble(ate = sim_cia %>% map('Y') %>% map_dbl('ate_ipw')) %>% 
  ggplot(aes(x = ate)) + 
  geom_histogram(colour = 'white', fill = 'gray50') + 
  geom_vline( aes(xintercept = 10,color = 'True Effect'), size=1) +
  geom_vline(
    aes(xintercept = sim_cia %>% map('Y') %>% map_dbl('ate_ipw') %>% mean, color = 'Average Estimated Effect'),
    size=1) + 
  theme_bw(base_size = 15) +
  theme(legend.position = 'bottom') + 
  labs(title = 'Distribution of Estimated effect', color = '', y='', x = 'ATE')
ggsave(plot = p11, "plots/sim_cia_1.png", dpi = 600, height = 6, width = 10, units = "in")


p12 = tibble(pvalue = sim_cia %>% map('Y') %>% map_dbl('pvalue_balance')) %>% 
  ggplot(aes(x = pvalue)) + 
  geom_histogram(colour = 'white', fill = 'gray50') + 
  geom_vline(aes(xintercept = .1, color = 'p-value threshold'), size=1) + 
  theme_bw(base_size = 15) +
  theme(legend.position = 'bottom') + 
  labs(title = str_wrap('Distribution of p-values of joint orthogonality test', 30), color = '', y='', x = 'ATE')

p13 = tibble(smd = sim_cia %>%  map('Y') %>% map_dbl('smd_avg')) %>% 
  ggplot(aes(x = smd)) + 
  geom_histogram(colour = 'white', fill = 'gray50') + 
  geom_vline(aes(xintercept = .1, color = 'SMD threshold'), size=1) + 
  geom_vline(
    aes(xintercept = sim_cia %>%  map('Y') %>% map_dbl('smd_avg') %>% mean, color = 'average SMD'),
    size=1
  ) +
  theme_bw(base_size = 15) +
  theme(legend.position = 'bottom') + 
  labs(title = str_wrap('Distribution of SMD values', 30), color = '', y='', x = 'ATE')
ggsave(plot = p12 + p13, "plots/sim_cia_2.png", dpi = 600, height = 6, width = 10, units = "in")

# 
p14 = tibble(ate = sim_cia %>% map('falsification') %>% map_dbl('ate_ipw')) %>% 
  ggplot(aes(x = ate)) + 
  geom_histogram(colour = 'white', fill = 'gray50') + 
  geom_vline(aes(xintercept = 0, color = 'True Effect'), size=1) + 
  geom_vline(aes(xintercept = sim_cia %>% map('falsification') %>% map_dbl('ate_ipw') %>% mean, color = 'Estimated Effect'), size=1) + 
  theme_bw(base_size = 15) +
  theme(legend.position = 'bottom') + 
  labs(title = 'Distribution of estimaded placebo effects', color = '', y='', x = 'ATE')
ggsave(plot = p14, "plots/sim_cia_3.png", dpi = 600, height = 6, width = 10, units = "in")

## 1.2. Almost perfect CIA: Observe Zs ----
## add more variables than necessary
## controlling for all covariates, but only a few affect D.
sim_cia2 = vector('list', 1000) 
for(i in seq_along(sim_cia)) {
  sim_cia2[[i]] = list(
    Y = estimate_ipw(df = simulate_data(subset_col = T), y_col = 'Y', treat_col = 'D', cov_col = str_c('X', 1:10)),
    falsification = estimate_ipw(df = simulate_data(subset_col = T), y_col = 'Y_fals', treat_col = 'D', cov_col = str_c('X', 1:10))
  )   
}

p21 = tibble(ate = sim_cia2 %>% map('Y') %>% map_dbl('ate_ipw')) %>% 
  ggplot(aes(x = ate)) + 
  geom_histogram(colour = 'white', fill = 'gray50') + 
  geom_vline( aes(xintercept = 10,color = 'True Effect'), size=1) +
  geom_vline(
    aes(xintercept = sim_cia2 %>% map('Y') %>% map_dbl('ate_ipw') %>% mean, color = 'Average Estimated Effect'),
    size=1) + 
  theme_bw(base_size = 15) +
  theme(legend.position = 'bottom') + 
  labs(title = 'Distribution of Estimated effect', color = '', y='', x = 'ATE')
p21
ggsave(plot = p21, "plots/sim_cia2_1.png", dpi = 600, height = 6, width = 10, units = "in")

  

p22 = tibble(pvalue = sim_cia2 %>% map('Y') %>% map_dbl('pvalue_balance')) %>% 
  ggplot(aes(x = pvalue)) + 
  geom_histogram(colour = 'white', fill = 'gray50') + 
  geom_vline(aes(xintercept = .1, color = 'p-value threshold'), size=1) + 
  theme_bw(base_size = 15) +
  theme(legend.position = 'bottom') + 
  labs(title = str_wrap('Distribution of p-values of joint orthogonality test', 30), color = '', y='', x = 'ATE')
p22 

p23 = tibble(smd = sim_cia2 %>%  map('Y') %>% map_dbl('smd_avg')) %>% 
  ggplot(aes(x = smd)) + 
  geom_histogram(colour = 'white', fill = 'gray50') + 
  geom_vline(aes(xintercept = .1, color = 'SMD threshold'), size=1) + 
  geom_vline(
    aes(xintercept = sim_cia2 %>%  map('Y') %>% map_dbl('smd_avg') %>% mean, color = 'average SMD'),
    size=1
  ) +
  theme_bw(base_size = 15) +
  theme(legend.position = 'bottom') + 
  labs(title = str_wrap('Distribution of SMD values', 30), color = '', y='', x = 'ATE')
p23

ggsave(plot = p22 + p23, "plots/sim_cia2_2.png", dpi = 600, height = 6, width = 10, units = "in")

# 
p24 = tibble(ate = sim_cia2 %>% map('falsification') %>% map_dbl('ate_ipw')) %>% 
  ggplot(aes(x = ate)) + 
  geom_histogram(colour = 'white', fill = 'gray50') + 
  geom_vline(aes(xintercept = 0, color = 'True Effect'), size=1) + 
  geom_vline(aes(xintercept = sim_cia2 %>% map('falsification') %>% map_dbl('ate_ipw') %>% mean, color = 'Estimated Effect'), size=1) + 
  theme_bw(base_size = 15) + 
  theme(legend.position = 'bottom') + 
  labs(title = 'Distribution of estimaded placebo effects', color = '', y='', x = 'ATE')
p24
ggsave(plot = p2, "plots/sim_cia2_3.png", dpi = 600, height = 6, width = 10, units = "in")

# 2. Without CIA: ----
## 2.1 Subset of Xs ----
## controling/observing only for a subset of covariates (violation of CIA) that 
## affect treatment. 
sim_no_cia = vector('list', 1000) 
set.seed(10)
cov_nm = str_c('X', sample(1:10, size=5, replace=F))
#cov_nm
for(i in seq_along(sim_no_cia)) {
  sim_no_cia[[i]] = list(
    Y = estimate_ipw(df = simulate_data(), y_col = 'Y', treat_col = 'D', cov_col = cov_nm)
    , falsification = estimate_ipw(df = simulate_data(), y_col = 'Y_fals', treat_col = 'D', cov_col = cov_nm)
  )
}

p31 = tibble(ate = sim_no_cia %>% map('Y') %>% map_dbl('ate_ipw')) %>% 
  ggplot(aes(x = ate)) + 
  geom_histogram(colour = 'white', fill = 'gray50') + 
  geom_vline( aes(xintercept = 10,color = 'True Effect'), size=1) +
  geom_vline(
    aes(xintercept = sim_no_cia %>% map('Y') %>% map_dbl('ate_ipw') %>% mean, color = 'Average Estimated Effect'),
    size=1) + 
  theme_bw(base_size = 15) + 
  theme(legend.position = 'bottom') + 
  labs(title = 'Distribution of Estimated effect', color = '', y='', x = 'ATE')
p31 
ggsave(plot = p31, "plots/sim_no_cia_1.png", dpi = 600, height = 6, width = 10, units = "in")


p32 = tibble(pvalue = sim_no_cia %>% map('Y') %>% map_dbl('pvalue_balance')) %>% 
  ggplot(aes(x = pvalue)) + 
  geom_histogram(colour = 'white', fill = 'gray50') + 
  geom_vline(aes(xintercept = .1, color = 'p-value threshold'), size=1) + 
  theme_bw(base_size = 15) +
  theme(legend.position = 'bottom') + 
  labs(title = str_wrap('Distribution of p-values of joint orthogonality test', 30), color = '', y='', x = 'ATE')
p32

p33 = tibble(smd = sim_no_cia %>%  map('Y') %>% map_dbl('smd_avg')) %>% 
  ggplot(aes(x = smd)) + 
  geom_histogram(colour = 'white', fill = 'gray50') + 
  geom_vline(aes(xintercept = .1, color = 'SMD threshold'), size=1) + 
  geom_vline(
    aes(xintercept = sim_no_cia %>%  map('Y') %>% map_dbl('smd_avg') %>% mean, color = 'average SMD'),
    size=1
  ) +
  theme_bw(base_size = 15) +
  theme(legend.position = 'bottom') + 
  labs(title = 'Distribution of SMD values', color = '', y='', x = 'ATE')
p33
ggsave(plot = p32 + p33, "plots/sim_no_cia_2.png", dpi = 600, height = 6, width = 10, units = "in")

# 
p34 = tibble(ate = sim_no_cia %>% map('falsification') %>% map_dbl('ate_ipw')) %>% 
  ggplot(aes(x = ate)) + 
  geom_histogram(colour = 'white', fill = 'gray50') + 
  geom_vline(aes(xintercept = 0, color = 'True Effect'), size=1) + 
  geom_vline(aes(xintercept = sim_no_cia %>% map('falsification') %>% map_dbl('ate_ipw') %>% mean, color = 'Estimated Effect'), size=1) + 
  theme_bw(base_size = 15) +
  theme(legend.position = 'bottom') + 
  labs(title = 'Distribution of estimaded placebo effects', color = '', y='', x = 'ATE')
p34
ggsave(plot = p34, "plots/sim_no_cia_3.png", dpi = 600, height = 6, width = 10, units = "in")

## 2.2 Subset of Zs ----
## controling/observing only for a subset of covariates (violation of CIA) that 
## may affect treatment. 
sim_no_cia2 = vector('list', 1000) 
#set.seed(10)
cov_nm = str_c('X', sample(1:10, size=5, replace=F))
for(i in seq_along(sim_no_cia)) {
  sim_no_cia2[[i]] = list(
    Y = estimate_ipw(df = simulate_data(subset_col = T), y_col = 'Y', treat_col = 'D', cov_col = cov_nm)
    , falsification = estimate_ipw(df = simulate_data(subset_col = T), y_col = 'Y_fals', treat_col = 'D', cov_col = cov_nm)
  )
}

p41 = tibble(ate = sim_no_cia2 %>% map('Y') %>% map_dbl('ate_ipw')) %>% 
  ggplot(aes(x = ate)) + 
  geom_histogram(colour = 'white', fill = 'gray50') + 
  geom_vline(aes(xintercept = 10, color = 'True Effect'), size=1) + 
  geom_vline(aes(xintercept = sim_no_cia2 %>% map('Y') %>% map_dbl('ate_ipw') %>% mean, color = 'Estimated Effect'), size=1) + 
  theme_bw(base_size = 15) +
  theme(legend.position = 'bottom') + 
  labs(title = 'Distribution of Estimated effect', color = '', y='', x = 'ATE')
p41
ggsave(plot = p41, "plots/sim_no_cia2_1.png", dpi = 600, height = 6, width = 10, units = "in")

p42 = tibble(pvalue = sim_no_cia2 %>% map('Y') %>% map_dbl('pvalue_balance')) %>% 
  ggplot(aes(x = pvalue)) + 
  geom_histogram(colour = 'white', fill = 'gray50') + 
  geom_vline(xintercept = .1, color = 'red', size=1) + 
  theme_bw(base_size = 15) +
  theme(legend.position = 'bottom') + 
  labs(title = str_wrap('Distribution of p-values of joint orthogonality test', 30), color = '', y='', x = 'ATE')
p42

p43 = tibble(smd = sim_no_cia2 %>%  map('Y') %>% map_dbl('smd_avg')) %>% 
  ggplot(aes(x = smd)) + 
  geom_histogram(colour = 'white', fill = 'gray50') + 
  geom_vline(xintercept = .1, color = 'red', size=1) + 
  theme_bw(base_size = 15) +
  theme(legend.position = 'bottom') + 
  labs(title = 'Distribution of SMD values', color = '', y='', x = 'ATE')
p42 + p43
ggsave(plot = p42 + p43, "plots/sim_no_cia2_2.png", dpi = 600, height = 6, width = 10, units = "in")

p44 = tibble(ate = sim_no_cia2 %>% map('falsification') %>% map_dbl('ate_ipw')) %>% 
  ggplot(aes(x = ate)) + 
  geom_histogram(colour = 'white', fill = 'gray50') + 
  geom_vline(aes(xintercept = 0, color = 'True Effect'), size=1) + 
  geom_vline(aes(xintercept = sim_no_cia2 %>% map('falsification') %>% map_dbl('ate_ipw') %>% mean, color = 'Estimated Effect'), size=1) + 
  theme_bw(base_size = 15) +
  theme(legend.position = 'bottom') + 
  labs(title = 'Distribution of estimaded placebo effects', color = '', y='', x = 'ATE')
p44
ggsave(plot = p44, "plots/sim_no_cia2_3.png", dpi = 600, height = 6, width = 10, units = "in")
