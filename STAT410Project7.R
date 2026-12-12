
set.seed(410)
n_gyms<- 20
members_per_gym<- 150
N<- n_gyms*members_per_gym

member_id<- seq_len(N)
gym_id<- rep(seq_len(n_gyms), each = members_per_gym)

groups <- data.frame(
  workouts = rep(c("1-2", "3-5", "6-7"), each = 3),
  protein = rep(c("Low", "Medium", "High"), times = 3),
  size = c(350, 350, 200, 400, 550, 350, 200, 350, 250),
  baseline_lb = c(1.0, 1.5, 1.8, 2.0, 3.0, 3.5, 2.0, 3.0, 3.5),
  individual_sd_lb = c(1.0, 1.3, 1.5, 1.4, 1.8, 2.1, 1.6, 2.2, 2.5)
)

groups$stratum <- paste(groups$workouts, groups$protein)
group_id <- rep(seq_len(nrow(groups)), times = groups$size)
group_id <- sample(group_id, size = N, replace = FALSE)

gym_effect <- rnorm(n_gyms, mean = 0, sd = 0.6)
individual_effect <- rnorm(
  N,mean= 0,sd =groups$individual_sd_lb[group_id]
)
muscle_gain <- groups$baseline_lb[group_id]+gym_effect[gym_id] + individual_effect

pop <- data.frame(
  member_id = member_id,
  gym_id = gym_id,
  stratum = groups$stratum[group_id],
  muscle_gain_6mo_lb = round(muscle_gain, 2)
)

dim(pop)    
head(pop)
table(pop$stratum)
true_mean <- mean(pop$muscle_gain_6mo_lb)
true_mean

#SRSWOR
set.seed(411)

y <- pop$muscle_gain_6mo_lb
N <- length(y)
n <- 300
B <- 10000

Ybar_U <- mean(y)
S2 <- stats::var(y)
fpc <- 1 - n / N
z <- qnorm(0.975)
theoretical_var <- (S2 / n) * fpc
srswor_sim <- replicate(B, {
  s <- sample(y, size = n, replace = FALSE)
  ybar <- mean(s)
  s2 <- stats::var(s)

  estimated_var <- (s2 / n) * fpc
  se <- sqrt(estimated_var)
  lower <- ybar-z* se
  upper <- ybar+z* se

  c(
    ybar = ybar,
    lower = lower,
    upper = upper,
    covered = lower <= Ybar_U && Ybar_U <= upper
  )
})

ybars <- srswor_sim["ybar", ]
empirical_var <- stats::var(ybars)

srswor_results <- data.frame(
  method = "SRSWOR", empirical_bias = mean(ybars) - Ybar_U,
  theoretical_var =theoretical_var,empirical_var = empirical_var,
  coverage_percent =100*mean(srswor_sim["covered", ])
)
set.seed(412)

srswr_theoretical_var <- ((N - 1) / N) * S2 / n
srswr_sim <- replicate(B, {
  s <- sample(y, size = n, replace = TRUE)
  ybar <- mean(s)

  estimated_var <- stats::var(s) / n
  se <- sqrt(estimated_var)
  lower <- ybar-z *se
  upper <- ybar + z * se
  covered <-lower <= Ybar_U && Ybar_U <= upper
  c(ybar = ybar, lower = lower, upper = upper, covered = covered)
})

srswr_ybars <- srswr_sim["ybar", ]
srswr_results <- data.frame(
  method = "SRSWR",
  empirical_bias = mean(srswr_ybars) - Ybar_U, theoretical_var = srswr_theoretical_var,
  empirical_var = stats::var(srswr_ybars), coverage_percent= 100 *mean(srswr_sim["covered", ])
)
# Systematic sampling 
set.seed(413)

frame_order <- order(pop$stratum, pop$member_id)
y_sys <- y[frame_order]
k<-N/ n                           

possible_means <- sapply(seq_len(k), function(start) {
  selected <- seq.int(from = start, by = k, length.out = n)
  mean(y_sys[selected])
})

sys_theoretical_var <- mean((possible_means - Ybar_U)^2)

sys_sim <- replicate(B, {
  start <- sample.int(k, size = 1)
  selected <- seq.int(from = start,by=k,length.out = n)
  s <- y_sys[selected]
  ybar <- mean(s)

  estimated_var <- (1- n/ N) * stats::var(s) / n
  se <- sqrt(estimated_var)
  lower <- ybar-z*se
  upper <- ybar+z*se
  covered <- lower <= Ybar_U && Ybar_U <= upper
  c(ybar =ybar,lower =lower,upper= upper,covered =covered)
})
sys_ybars <- sys_sim["ybar", ]

systematic_results <- data.frame(
  method = "Systematic", empirical_bias = mean(sys_ybars) - Ybar_U,
  theoretical_var = sys_theoretical_var, empirical_var = stats::var(sys_ybars),
  coverage_percent = 100 * mean(sys_sim["covered", ])
)

#Stratified sampling
strata <- split(
  pop$muscle_gain_6mo_lb,
  factor(pop$stratum, levels = groups$stratum)
)
Nh <- lengths(strata)               
Wh <- Nh / sum(Nh)              
Sh2 <- vapply(strata, stats::var, numeric(1)) 
Sh <- sqrt(Sh2)
nh_prop <- as.integer(round(n * Wh))

neyman_exact <- n * Nh *Sh /sum(Nh * Sh)
nh_neyman <- floor(neyman_exact)

remaining <- n - sum(nh_neyman)
remainder_order <- order(neyman_exact - nh_neyman, decreasing = TRUE)
extra <- remainder_order[seq_len(remaining)]
nh_neyman[extra] <- nh_neyman[extra] + 1

allocation_table <- data.frame(
  stratum = names(strata), population_size = as.integer(Nh),
  proportional = nh_prop, neyman = as.integer(nh_neyman)
)

run_stratified <- function(nh, method_name) {
  variance_weights <- Wh^2 * (1 - nh / Nh) / nh
  theoretical_var <- sum(variance_weights * Sh2)

  strat_sim <- replicate(B, {
    samples <- Map(
      function(values, size) sample(values, size = size, replace = FALSE),
      strata, nh
    )
    ybar_h <- vapply(samples, mean, numeric(1))
    s2_h <- vapply(samples, stats::var, numeric(1))

    ybar <- sum(Wh * ybar_h)
    estimated_var <-sum(variance_weights* s2_h)
    margin<- z * sqrt(estimated_var)
    covered<-(ybar - margin <= Ybar_U) &&(Ybar_U<= ybar+ margin)

    c(ybar = ybar, covered = covered)
  })

  ybars <- strat_sim["ybar", ]

  data.frame(
    method = method_name, empirical_bias = mean(ybars) - Ybar_U, theoretical_var = theoretical_var,
    empirical_var = stats::var(ybars), coverage_percent = 100 * mean(strat_sim["covered", ])
  )
}

set.seed(414)
proportional_results <- run_stratified(nh_prop, "Stratified - Proportional")

set.seed(415)
neyman_results <- run_stratified(nh_neyman, "Stratified - Neyman")

all_results <- rbind(
  srswor_results, srswr_results,systematic_results, proportional_results, neyman_results
)
all_results

srswor_var <- all_results$empirical_var[all_results$method == "SRSWOR"]
comparison <- data.frame(
  method = all_results$method, empirical_var = round(all_results$empirical_var, 5),
  pct_change_vs_SRSWOR = round(100 * (all_results$empirical_var / srswor_var - 1), 1
  )
)
comparison
