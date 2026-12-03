source("src/growth-model.R")

# note you can use a one sided test, and the calculation is still correct for 
# r < 0 or r > 0 regardless of q0, because the negative in Za "cancel out" in 
# the right way. Note this depends on "not" setting level "correctly" when r < 0
power_nopt_growth_adv <- function(tmax, q0, r, power=0.8, level=0.05) {
    s2 <- var_growth_adv(tmax, q0, r)
    Za <- qnorm(1-level) # notice one sided this time
    Zb <- qnorm(power)
    s2 / r^2 * (Za + Zb)^2
}

power_growth_adv <- function(n, tmax, q0, r, level=0.05) {
    std_r <- sqrt(var_growth_adv(tmax, q0, r)/n)
    Za <- qnorm(1-level)
    if (r < 0)
        return(pnorm(-Za - r/std_r))
    return(1 - pnorm(Za - r/std_r))
}

## 4/27: commenting this out because I'm not positive its still correct, and its
## not worth taking the time to double check at the moment
# wald_stat <- function(tmax, q0, r, M) {
#     vc <- diag(map2_dbl(q0, r, ~var_growth_adv(tmax, .x, .y)))
#     C <- cbind(rep(-1, M-1), diag(1, M-1))
#     W <- solve(C %*% vc %*% t(C))
#     t(C %*% r) %*% W %*% (C %*% r) # test statistic with n=1 samples
# }
# 
# nopt_power_multiple_regions <- function(tmax, q0, r_alt, M, n_prop=rep(1/M, M), power=0.8, level=0.05) {
#     if (!isTRUE(all.equal(sum(n_prop), 1)))
#         stop("n_prop must be a valid probability vector")
#     if (length(r_alt) == 1) {
#         r_alt <- rep(r_alt, M)
#     }
#     if (length(q0) == 1)
#         q0 <- rep(q0, M)
#     if (length(r_alt) != M | length(q0) != M | length(n_prop) != M)
#         stop("incompatible number of regions across r, q0, n_prop")
#     
#     vc <- diag(map2_dbl(q0, r_alt, ~var_growth_adv(tmax, .x, .y)))
#     C <- cbind(rep(-1, M-1), diag(1, M-1))
#     W <- solve(C %*% (vc/n_prop) %*% t(C))
#     tstat <- t(C %*% r_alt) %*% W %*% (C %*% r_alt) # test statistic with n=1 samples
#     crit_t <- qchisq(1-level, M-1) # critical value we need tstat to exceed to reject null
#     
#     n <- 1
#     # to update the tstat, multiply by n cause can pull out the inverse C * Sigma C'
#     target_prob <- pchisq(crit_t, M-1, ncp=n*tstat, lower.tail=FALSE)
#     while (target_prob < power) {
#         n <- 2*n
#         target_prob <- pchisq(crit_t, M-1, ncp=n*tstat, lower.tail=FALSE)
#     }
#     
#     n_rem <- n - n/2
#     n <- n - floor(n_rem/2) # half point between n (too big) and n/2 (too small)
#     while (n_rem > 1) {
#         target_prob <- pchisq(crit_t, M-1, ncp=n*tstat, lower.tail=FALSE)
#         if (target_prob > power) # n too big
#             n <- n - n_rem
#         else # n too small
#             n <- n + n_rem
#         n_rem <- floor(n_rem/2)
#     }
#     
#     return(n)
# }

