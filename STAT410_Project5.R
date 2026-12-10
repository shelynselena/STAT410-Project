# STAT 410 - Project 5
# Comparing sampling methods using Auto MPG

getwd()

cars <- read.table(
  "auto-mpg.data", header = FALSE, na.strings = "?",
  col.names = c("mpg", "cylinders", "displacement", "horsepower",
                "weight", "acceleration", "model_year", "origin", "car_name")
)

N <- nrow(cars)
mu <- mean(cars$mpg)
S2 <- stats::var(cars$mpg)

stopifnot(N == 398, !anyNA(cars$mpg))
print(head(cars))
print(dim(cars))
print(summary(cars$mpg))
print(c(N = N, population_mean = mu, population_variance = S2))
print(colSums(is.na(cars)))
print(table(cars$origin))
print(table(cars$model_year))
print(is.unsorted(cars$model_year))

plot(cars$model_year, type = "l", col = "blue",
     xlab = "List Position", ylab = "Model Year",
     main = "Model Year Against List Position")

plot(cars$mpg, type = "l", col = "steelblue",
     xlab = "List Position", ylab = "MPG",
     main = "MPG Against List Position")

trend_model <- lm(cars$mpg ~ seq_len(N))
abline(trend_model, col = "red", lwd = 2)

acf(cars$mpg, lag.max = 50, main = "Autocorrelation Function of MPG")

detrended_mpg <- residuals(trend_model)
acf(detrended_mpg, lag.max = 50, main = "ACF of Detrended MPG")

n <- 40
k <- N / n

set.seed(123)
r <- runif(1, 0, k)

sys_indices <- floor(r + (0:(n - 1)) * k) + 1
sys_sample <- cars[sys_indices, ]
sys_mean <- mean(sys_sample$mpg)

stopifnot(length(unique(sys_indices)) == n,
          all(sys_indices >= 1 & sys_indices <= N))

print(c(n = n, k = k, random_start = r, sample_mean = sys_mean,
        estimation_error = sys_mean - mu))
print(sys_indices)

plot(cars$mpg, type = "l", col = "gray",
     xlab = "List Position", ylab = "MPG",
     main = "Systematic Sample of MPG")

points(sys_indices, sys_sample$mpg, col = "red", pch = 19)

legend("topleft", legend = c("Population", "Systematic Sample"),
       col = c("gray", "red"), lty = c(1, NA), pch = c(NA, 19))

starts <- seq(0.025, k, by = 0.05)

all_sys_indices <- lapply(starts, function(r) {
  floor(r + (0:(n - 1)) * k) + 1
})

stopifnot(length(starts) == 199,
          all(vapply(all_sys_indices, function(x) {
            length(unique(x)) == n && all(x >= 1 & x <= N)
          }, logical(1))))

sys_means <- vapply(all_sys_indices, function(indices) {
  mean(cars$mpg[indices])
}, numeric(1))

print(summary(sys_means))
print(range(sys_means))
print(c(number_of_samples = length(sys_means),
        average_of_sample_means = mean(sys_means)))

stopifnot(isTRUE(all.equal(mean(sys_means), mu)))

plot(starts, sys_means, type = "l", col = "steelblue", lwd = 2,
     xlab = "Random Starting Point", ylab = "Systematic Sample Mean",
     main = "Systematic Sample Means Across Random Starts")

abline(h = mu, col = "red", lty = 2, lwd = 2)

legend("topright", legend = c("Sample Mean", "Population Mean"),
       col = c("steelblue", "red"), lty = c(1, 2))

V_sys <- mean((sys_means - mu)^2)
SE_sys <- sqrt(V_sys)

print(c(V_sys = V_sys, SE_sys = SE_sys))

inclusion_counts <- tabulate(unlist(all_sys_indices), nbins = N)

print(unique(inclusion_counts))
print(unique(inclusion_counts / length(starts)))
print(n / N)

stopifnot(all(inclusion_counts == 20),
          isTRUE(all.equal(unique(inclusion_counts / length(starts)), n / N)))

V_srs <- (1 - n / N) * S2 / n
SE_srs <- sqrt(V_srs)

print(c(V_srs = V_srs, SE_srs = SE_srs))

Nh <- table(cars$origin)
mean_h <- tapply(cars$mpg, cars$origin, mean)
S2h <- tapply(cars$mpg, cars$origin, stats::var)
Sh <- sqrt(S2h)

origin_summary <- data.frame(
  Origin = c("USA", "Europe", "Japan"),
  Population = as.numeric(Nh),
  Mean_MPG = as.numeric(mean_h),
  Variance = as.numeric(S2h),
  SD = as.numeric(Sh)
)

print(origin_summary)

boxplot(mpg ~ origin, data = cars, names = c("USA", "Europe", "Japan"),
        col = c("lightblue", "lightgreen", "lightpink"),
        xlab = "Origin", ylab = "MPG",
        main = "Distribution of MPG by Origin")

abline(h = mu, col = "red", lty = 2)

nh <- round(n * Nh / N)
Wh <- Nh / N

stopifnot(sum(nh) == n)
print(nh)

set.seed(123)

strat_indices <- unlist(lapply(1:3, function(h) {
  indices <- which(cars$origin == h)
  sample(indices, size = nh[h], replace = FALSE)
}))

strat_sample <- cars[strat_indices, ]

stopifnot(nrow(strat_sample) == n)
print(table(strat_sample$origin))

ybar_h <- tapply(strat_sample$mpg, strat_sample$origin, mean)
strat_mean <- sum(Wh * ybar_h)

s2h <- tapply(strat_sample$mpg, strat_sample$origin, stats::var)
Vhat_strat <- sum(Wh^2 * (1 - nh / Nh) * s2h / nh)

V_strat <- sum(Wh^2 * (1 - nh / Nh) * S2h / nh)
SE_strat <- sqrt(V_strat)

print(c(strat_mean = strat_mean,
        estimation_error = strat_mean - mu,
        Vhat_strat = Vhat_strat,
        V_strat = V_strat,
        SE_strat = SE_strat))

Nh_year <- table(cars$model_year)
mean_year <- tapply(cars$mpg, cars$model_year, mean)
S2h_year <- tapply(cars$mpg, cars$model_year, stats::var)

print(Nh_year)
print(mean_year)
print(S2h_year)

boxplot(mpg ~ model_year, data = cars, col = "lightblue",
        xlab = "Model Year", ylab = "MPG",
        main = "Distribution of MPG by Model Year")

abline(h = mu, col = "red", lty = 2)

allocation_year <- n * Nh_year / N
nh_year <- floor(allocation_year)
remaining <- n - sum(nh_year)

if (remaining > 0) {
  idx <- order(allocation_year - nh_year,
               decreasing = TRUE)[seq_len(remaining)]
  nh_year[idx] <- nh_year[idx] + 1
}

stopifnot(sum(nh_year) == n, all(nh_year > 0))
print(nh_year)

set.seed(123)

year_indices <- unlist(lapply(names(Nh_year), function(h) {
  indices <- which(cars$model_year == as.numeric(h))
  sample(indices, size = nh_year[h], replace = FALSE)
}))

year_sample <- cars[year_indices, ]

stopifnot(nrow(year_sample) == n)
print(table(year_sample$model_year))

Wh_year <- Nh_year / N
ybar_year <- tapply(year_sample$mpg, year_sample$model_year, mean)
year_mean <- sum(Wh_year * ybar_year)

V_year <- sum(Wh_year^2 * (1 - nh_year / Nh_year) * S2h_year / nh_year)
SE_year <- sqrt(V_year)

print(c(year_mean = year_mean,
        V_year = V_year,
        SE_year = SE_year))

DEFF_srs <- 1
DEFF_sys <- V_sys / V_srs
DEFF_strat <- V_strat / V_srs
DEFF_year <- V_year / V_srs

comparison_final <- data.frame(
  Method = c("SRS", "Systematic", "Stratified by Origin", "Stratified by Year"),
  Sample_Size = rep(n, 4),
  Variance = c(V_srs, V_sys, V_strat, V_year),
  Standard_Error = c(SE_srs, SE_sys, SE_strat, SE_year),
  Design_Effect = c(DEFF_srs, DEFF_sys, DEFF_strat, DEFF_year)
)

print(comparison_final)

print(data.frame(
  Method = comparison_final$Method,
  Relative_Efficiency = V_srs / comparison_final$Variance,
  Variance_Reduction_vs_SRS = 100 * (1 - comparison_final$Design_Effect)
))

print(c(
  Systematic_reduction_vs_origin = 100 * (1 - V_sys / V_strat),
  Systematic_reduction_vs_year = 100 * (1 - V_sys / V_year)
))

barplot(comparison_final$Variance,
        names.arg = c("SRS", "Systematic", "By Origin", "By Year"),
        col = c("gray", "steelblue", "lightgreen", "wheat"),
        ylab = "Exact Sampling Variance",
        main = "Comparison of Sampling Designs",
        ylim = c(0, max(comparison_final$Variance) * 1.2))