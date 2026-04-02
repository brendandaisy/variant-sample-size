
# compute variance of growth, prevalence, dominance time, or generic--------------
# things of interest--------------------------------------------------------------
var_growth_adv <- function(tmax, q0, r) {
    a <- 1/q0 - 1
    ts <- 0:tmax
    Ir <- sum(ts^2 * (a*exp(-r*ts)) / (1 + a*exp(-r*ts))^2)
    return(1 / Ir)
}

var_generic <- function(tmax_obs, q0, r, dgdr, t_est, b=1, tau=0) {
    vr <- var_growth_adv(tmax_obs-tau, (b*q0) / ((b-1)*q0 + 1), r)
    vr * dgdr(t_est, q0, r)^2
}

var_prev <- function(tmax_obs, q0, r, t_est=tmax_obs, b=1, tau=0) 
    var_generic(tmax_obs, q0, r, dprev_dr, t_est, b, tau)

var_dom_time <- function(tmax_obs, q0, r, b=1, tau=0) 
    var_generic(tmax_obs, q0, r, ddom_dr, NULL, b, tau) # dom time doesn't depend on t_est

# optimal sample size for growth, prevalence, dominance time, or generic given----
# a target error and confidence level---------------------------------------------
nopt_growth_adv <- function(tmax, q0, r, error=0.15, level=0.05, b=1, tau=0) {
    q0 <- (b*q0) / ((b-1)*q0 + 1)
    vr <- var_growth_adv(tmax-tau, q0, r)
    
    Z <- qnorm(1 - level/2)
    err_abs <- error*r
    return((Z/err_abs)^2 * vr)
}

nopt_growth_adv_qmax <- function(qmax, q0, r, error=0.15, level=0.05, b=1, tau=0) {
    tmax <- find_tmax(qmax, q0, r, round=TRUE)
    nopt_growth_adv(tmax, q0, r, error, level, b, tau)
}

nopt_generic <- function(tmax_obs, q0, r, dgdr, t_est, error, level=0.05, b=1, tau=0) {
    vg <- var_generic(tmax_obs, q0, r, dgdr, t_est, b, tau)
    Z <- qnorm(1 - level/2)
    return((Z/error)^2 * vg)
}

nopt_prev <- function(tmax, q0, r, error=0.15, level=0.05, b=1, tau=0) {
    qmax <- final_prevalence(tmax, q0, r)
    err_abs <- error*qmax
    nopt_generic(tmax, q0, r, dprev_dr, tmax, err_abs, level, b, tau)
}

nopt_prev_qmax <- function(qmax, q0, r, error=0.15, level=0.05, b=1, tau=0) {
    tmax_obs <- find_tmax(qmax, q0, r)
    t_est <- find_tmax(qmax, q0, r, round=FALSE)
    err_abs <- error*qmax
    nopt_generic(tmax_obs, q0, r, dprev_dr, t_est, err_abs, level, b, tau)
}

nopt_dom_time <- function(tmax, q0, r, error=0.15, level=0.05, b=1, tau=0) {
    dom_time <- dom_time(q0, r, round=FALSE)
    err_abs_q_dom <- dom_time-find_tmax(0.5-0.5*error, q0, r, round=FALSE)
    
    nopt_generic(tmax, q0, r, ddom_dr, tmax, err_abs_q_dom, level, b, tau)
}

nopt_dom_time_qmax <- function(qmax, q0, r, error=0.15, level=0.05, b=1, tau=0) {
    tmax <- find_tmax(qmax, q0, r, round=TRUE)
    nopt_dom_time(tmax, q0, r, error, level, b, tau)
}

nopt_prev_classic <- function(q, error=0.15, level=0.05) {
    Z <- qnorm(1 - level/2)
    err_abs <- error*q
    (Z/err_abs)^2 * q * (1 - q)
}

# Solving for the observation period given n and desired accuracy-----------------
tmin_growth_adv <- function(n, q0, r, error=0.15, level=0.05, b=1, tau=0, max_search=1e4) {
    q0 <- (b*q0) / ((b-1)*q0 + 1)
    err_abs <- r*error
    
    fun <- function(t) 
        (qnorm(1 - level/2)*sqrt(var_growth_adv(t - tau, q0, r)/n)) <= err_abs
    
    tmin <- binary_search(fun, max_search)
    if (is.na(tmin))
        warning("Maximum search value exceeded. This likely means n is too small to reach target accuracy in finite time. Returning NA")
    return(tmin)
}

# TODO: currently, error cannot depend on t, so this function can't be used for prevalence
tmin_generic <- function(n, q0, r, dgdr, error, level=0.05, b=1, tau=0, max_search=1e4) {
    fun <- function(t) 
        (qnorm(1 - level/2)*sqrt(var_generic(t, q0, r, dgdr, t, b, tau)/n)) <= error
    
    tmin <- binary_search(fun, max_search)
    if (is.na(tmin))
        warning("Maximum search value exceeded. This likely means n is too small to reach target accuracy in finite time. Returning NA")
    return(tmin)
}

tmin_prev <- function(n, q0, r, error=0.15, level=0.05, b=1, tau=0, max_search=1e4) {
    fun <- function(t) {
        q <- final_prevalence(t, q0, r)
        err_abs <- error*q
        (qnorm(1 - level/2)*sqrt(var_generic(t, q0, r, dprev_dr, t, b, tau)/n)) <= err_abs
    }
    
    tmin <- binary_search(fun, max_search)
    if (is.na(tmin))
        warning("Maximum search value exceeded. This likely means n is too small to reach target accuracy in finite time. Returning NA")
    return(tmin)
}

tmin_dom_time <- function(n, q0, r, error=0.15, level=0.05, b=1, tau=0, max_search=1e4) {
    dom_time <- dom_time(q0, r, round=FALSE)
    err_abs_q_dom <- dom_time-find_tmax(0.5-0.5*error, q0, r, round=FALSE)
    tmin_generic(n, q0, r, ddom_dr, err_abs_q_dom, level, b, tau, max_search)
}

binary_search <- function(f_big_enough, max_search) {
    ret <- 1
    
    while (!f_big_enough(ret)) {
        ret <- 2*ret
        if (ret >= max_search)
            return(NA)
    }
    
    width <- ret - ret/2
    ret <- ret - floor(width/2) # half point between ret (too big) and ret/2 (too small)
    while (width > 1) {
        if (f_big_enough(ret))
            ret <- ret - width
        else # t too small
            ret <- ret + width
        width <- floor(width/2)
    }
    
    return(ret)
}

nopt_tmin <- function(n, q0, r, do_prev=FALSE, error=0.15*r, level=0.05, max_search=1e4) {
    if (!do_prev) {
        t_big <- function(tmax) 
            (qnorm(1 - level/2)*sqrt(var_growth_adv(tmax, q0, r)/n)) <= error
    } else {
        t_big <- function(tmax) {
            prev <- final_prevalence(tmax, q0, r) # find prevalence for current t
            err <- prev * error # find the error required for current prevalence
            se <- sqrt(var_growth_adv(tmax, q0, r)/n)*dprev_dr(tmax, q0, r)
            qnorm(1 - level/2) * se <= err
        }
    }
    
    t <- 1
    while (!t_big(t)) {
        t <- 2*t
        if (t >= max_search) {
            warning("Maximum allowed time value exceeded. Returning NA")
            return(NA)
        }
    }
    
    t_rem <- t - t/2
    t <- t - floor(t_rem/2) # half point between t (too big) and t/2 (too small)
    while (t_rem > 1) {
        if (t_big(t))
            t <- t - t_rem
        else # t too small
            t <- t + t_rem
        t_rem <- floor(t_rem/2)
    }
    
    return(t)
}


nopt_g_single_param <- function(t, q0, r, dgdr, error=0.15*r, level=0.05, b=1, tmax=t) { # generally would assume we only observe up to t as well
    vr <- var_growth_adv(tmax, (b*q0) / ((b-1)*q0 + 1), r)
    vg <- vr * dgdr(t, q0, r)^2
    Z <- qnorm(1 - level/2)
    return((Z/error)^2 * vg)
}

