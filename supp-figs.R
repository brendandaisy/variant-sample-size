library(tidyverse)
library(cowplot)

source("src/growth-model.R")
source("src/accuracy-calculator.R")

theme_set(theme_half_open())

pal_discrete <- c("#008080", "#70a494", "#b4c8a8", "#f6edbd", "#ebaa6aff", "#de8a5a", "#ca562cff")

# Comparing asymptotic and Monte Carlo error as n increases-----------------------
mc_err_single_param <- function(sim, r_bound=c(-2, 2), level=0.95) {
    r_mle <- with(sim, {
        map_dbl(y, \(.y) {
            # if (all(.y == 0)) { # incorrect
            #     return(0)
            # }
            fun <- function(r) sum(dbinom(.y, n, growth_model2(tmax, t0, q0, r), log=TRUE))
            optimize(fun, r_bound, maximum=TRUE)$maximum
        })
    })
    
    quants <- c((1 - level)/2, (1 + level)/2)
    ci <- quantile(r_mle, quants)
    max(abs(ci - sim$r))
}

q0 <- 1e-4
# r <- c(0.07, 0.12) * 7
r <- 0.12*7
tmax <- 8

# approx_err <- map2_dfr(params$qmax, params$r, \(qT, r) {
#     tmax <- find_tmax(qT, 0, q0, r)
#     Z <- -qnorm((1 - 0.95)/2)
#     ns <- seq(10, 100, 1)
#     map_dfr(ns, \(n) {
#         tibble(
#             tmax=tmax, qmax=qT, r=r, n=n,
#             err=Z * sqrt(var_single_param(n, tmax, 0, q0, r))
#         )
#     })
# })
# 
# ggplot(approx_err, aes(n, err, col=factor(r), linetype=factor(qmax))) +
#     geom_line() +
#     scale_linewidth_manual(values=c("1", "31")) +
#     # scale_color_manual(values=c("darkorange1", "#35A0ABFF")) +
#     labs(
#         x="sequences per day",
#         y="error (95% CI)"
#         # col="selection\ncoefficient",
#     ) +
#     theme_half_open()

Z <- -qnorm((1 - 0.95)/2)
err_form <- expand_grid(r, ns=seq(1, 100, 1)) |> 
    rowwise() |> 
    mutate(
        n=ns,
        err_raw={
            vars <- var_single_param(tmax, q0, r)
            Z * sqrt(vars/n)
        },
        err=err_raw / r * 100
    )

err_mc <- expand_grid(tmax, ns=c(3, seq(5, 90, 5))) |> 
    rowwise() |> 
    mutate(
        n=ns,
        sim=list(simulate_data(tmax, n, 0, q0, r, nsim=5000)),
        err_mc_raw=mc_err_single_param(sim, r_bound=c(-0.25, 0.25)),
        err_mc=err_mc_raw / r * 100
    )

# for presentation:
sd1 <- sqrt(var_single_param(20, tmax[2], 0, q0, r))

sim <- simulate_data(tmax[2], 20, 0, q0, r, nsim=5000)

sim_bad <- err_mc |>
    filter(tmax == 76, n == 3) |> 
    pull(sim)

r_mle <- with(sim_bad[[1]], {
    map_dbl(y, \(.y) {
        fun <- function(r) sum(dbinom(.y, 20, growth_model2(tmax, t0, q0, r), log=TRUE))
        optimize(fun, c(-0.25, 0.25), maximum=TRUE)$maximum
    })
})

ggplot() +
    geom_histogram(aes(r_mle, after_stat(density)), tibble(r_mle), bins=50, col="gray20", fill="gray70") +
    # stat_function(fun=~dnorm(., r, sd1), n=500, linewidth=1.2, col="#35A0ABFF") +
    # xlim(0.04, 0.1) +
    labs(x="estimated growth rate", y=NULL) +
    theme_half_open()

# ggsave("figs/example-asymp-approx.pdf", width=3.6, height=3.6)

# panel B:
ggplot(err_form, aes(n, err, col=r)) +
    # geom_hline(yintercept=25, col="gray70", linewidth=1.2, linetype="dashed") +
    geom_hline(yintercept=15, col="gray70", linewidth=1.2, linetype="dashed") +
    # geom_point(aes(y=err_mc), err_mc) +
    # geom_line(aes(y=err_mc), err_mc, linetype="dashed") +
    geom_line(linewidth=1.2, col="#F6B245") +
    scale_y_continuous(labels=scales::label_percent(scale=1)) +
    # scale_color_manual(values=c("darkorange1", "#35A0ABFF")) +
    labs(x="sequences per week", y="error", col="final\nprevalence") +
    # coord_cartesian(ylim=c(0, 100)) +
    theme_half_open()

ggsave("figs/error-vs-n.pdf", width=2.5, height=2.4)

ggsave("figs/error-asymp-vs-mc-2.pdf", width=5, height=3.5)

# Appendix B.1: total sequences by prevalence are similar for different r---------
library(pracma)
library(glue)

find_near_r <- function(qmax, q0, r) {
    a <- 1/q0 - 1
    tmax <- find_tmax(qmax, q0, r, round=TRUE)
    -1/tmax * log((1-qmax)/(a*qmax))
}

find_near_qmax <- function(qmax, q0, r) {
    a <- 1/q0 - 1
    tmax <- find_tmax(qmax, q0, r, round=TRUE)
    exp(r*tmax)/(a + exp(r*tmax))
}

info_tau <- function(tau, q0, r) {
    a <- 1/q0 - 1
    (tau^2 / r^2) * (a*exp(-tau)) / (1 + a*exp(-tau))^2
}

# warnings are from bad logic in polylog, but are OK for q0 less than around 0.35
info_tau_int <- function(q, q0, r) {
    a <- 1/q0 - 1
    aq <- a*q
    # ret <- log((1-q)/aq) * q*log((1-q)/aq) + 2*log(1/(1-q))
    ret <- log(a) - log(1 - q) + log(q)
    ret <- ret * ((q + 2)*log(a) - 2*log(-a/(q - 1)) - q*log(1 - q) + q*log(q))
    ret <- ret - 2*polylog(q/(q-1), 2) + 2*polylog(-1/a, 2)
    ret
}

## panel A: scaled information as a function of tau
q0 <- 1e-4
qmax <- 0.6
r <- c(0.01, 0.2, 0.6)

info_times <- expand_grid(qmax, q0, r) |> 
    rowwise() |> 
    mutate(
        qmax=find_near_qmax(qmax, q0, r),
        tmax=find_tmax(qmax, q0, r),
        ts=list(1:tmax),
        info=list(info_per_t(ts, q0, r)),
        info_tau=list(info_tau(ts*r, q0, r))
    ) |> 
    unnest(cols=c(ts, info, info_tau))

# total information is proportional to r^3:
info_times |> 
    group_by(r, q0, tmax) |> 
    reframe(sinfo=sum(info)) |> # * r : difference between tau steps
    mutate(c=sinfo * r^3)

p1 <- info_times |>
    ggplot(aes(ts*r, info * r^(2), col=as.factor(r))) +
    geom_step(direction="vh", linewidth=1.01) +
    geom_vline(
        aes(xintercept=tmax*r), 
        col="gray70", linetype="dashed", linewidth=1
    ) +
    scale_color_manual(values=pal_discrete[c(1, 3, 5)]) +
    labs(x="time * r", y="scaled information", col="growth\nadvantage")

## panel B: difference between limiting integral and the sum
qmax <- c(0.05, 0.15, 0.3)
q0 <- c(0.01, 1e-3, 1e-4)
r <- seq(0.45, 0.01, length.out=60)

info_dec_r <- expand_grid(qmax, q0, r) |> 
    rowwise() |> 
    mutate(
        r=find_near_r(qmax, q0, r),
        tmax=find_tmax(qmax, q0, r),
        ts=list(1:tmax),
        info=list(info_per_t(ts, q0, r))
    ) |> 
    unnest(cols=c(ts, info))

p2 <- info_dec_r |> 
    group_by(r, q0, qmax, tmax) |> 
    reframe(sinfo=sum(info)) |> 
    rowwise() |> 
    mutate(info_ana=info_tau_int(qmax, q0, r)*r^(-3)) |> 
    ungroup() |> 
    arrange(q0, qmax, r) |> 
    filter(sinfo <= lag(sinfo)) |> 
    mutate(
        rel_diff=abs(sinfo-info_ana)/sinfo,
        label=glue("q_tol={qmax}, q_0=1e{as.integer(log10(q0))}")
    ) |> 
    filter(label %in% c(
        "q_tol=0.05, q_0=1e-3",
        "q_tol=0.15, q_0=1e-4",
        "q_tol=0.3, q_0=1e-2",
        "q_tol=0.3, q_0=1e-4"
    )) |> 
    ggplot(aes(r, rel_diff, col=label)) +
    geom_line(linewidth=1.01) +
    labs(x="r", y="relative difference", col=NULL) +
    scale_y_continuous(labels=scales::label_percent()) +
    scale_x_reverse() +
    scale_color_manual(values=pal_discrete[c(6, 2, 3, 7)]) +
    theme(
        legend.position="inside",
        legend.position.inside=c(0.65, 0.75),
        plot.margin=margin(0.175, 2.5, 0, 0.1, "cm")
    )

plot_grid(p1, p2, rel_widths=c(1, 0.9), labels="AUTO", align="h", axis="b")
ggsave("figs/ntot-ana-supp-fig.pdf", width=10, height=3.9)

## graceyard for this section:
# r <- 0.12
# q0 <- 1e-4
# qmax <- seq(0.01, 0.99, length.out=80)
# # note we're already accounting for 'rounding' to the nearest tmax:
# tmax <- find_tmax(qmax, q0, r) |> unique()
# 
# plot(map_dbl(tmax, ~var_prev(., q0, r)/final_prevalence(., q0, r)^2))
# plot(map_dbl(tmax, ~nopt_prev_denom(., q0, r)))
# 
# nopt_prev_ana <- function(tmax, q0, r) {
#     a <- 1/q0 - 1
#     ts <- 1:tmax
#     num <- tmax^2*a^2*exp(-2*r*tmax) * (1 + a*exp(-r*tmax))^(-2)
#     denom <- sum((ts^2*a*exp(-r*ts)) / (1+a*exp(-r*ts))^2)
#     return(num / denom)
# }
# 
# nopt_prev_ana_num <- function(tmax, q0, r) {
#     a <- 1/q0 - 1
#     a*exp(-r*tmax)
# }
# 
# nopt_prev_denom <- function(tmax, q0, r) {
#     a <- 1/q0 - 1
#     ts <- 1:(tmax-1)
#     1 + sum((ts^2*exp(-r*ts)) / (1+a*exp(-r*ts))^2) * (1+a*exp(-r*tmax))^2/(tmax^2)
# }
# 
# nopt_prev_ana2 <- function(tmax, q0, r) {
#     a <- 1/q0 - 1
#     ts <- 1:(tmax-1)
#     num <- a*exp(-r*tmax)
#     denom <- 1 + sum((ts^2*exp(-r*ts)) / (1+a*exp(-r*ts))^2) * (1+a*exp(-r*tmax))^2/(tmax^2*exp(-r*tmax))
#     return(num / denom)
# }
# 
# polylog(1/(1/q0-1), 2)
# map_dbl(seq(q0, 0.3, length.out=20), ~polylog(./(.-1), 2))
# 
# seq(q0, 0.3, length.out=20) / (seq(q0, 0.3, length.out=20)-1)
# 
# tibble(tmax) |> 
#     rowwise() |> 
#     mutate(
#         nopt_prev=nopt_prev(tmax, q0, r),
#         nopt_prev_ana=nopt_prev_ana2(tmax, q0, r),
#         const=nopt_prev / nopt_prev_ana
#     ) |> 
#     ungroup() |> 
#     ggplot(aes(tmax, nopt_prev_ana)) +
#     geom_point()

# is adding a given number of sequences better as another day or as spread--------
# over the current interval?------------------------------------------------------

# only add one day, where the n (spread or added) is increasing
# choice of particular n doesn't matter for % difference, and is only used to compute
# relative n between the wide and tall strategies
q0 <- 1e-4
qmax_tall <- seq(0.01, 0.99, length.out=60)
r <- c(0.01, 0.07, 0.12, 0.18, 0.24, 0.3)
n_wide <- 1

# pct difference in error when keeping n total constant
err_wait_comp <- expand_grid(n_wide, qmax_tall, r, q0) |> 
    rowwise() |> 
    mutate(
        tmax_tall=find_tmax(qmax_tall, q0, r),
        tmax_wide=tmax_tall+1,
        n_tall=n_wide + n_wide/tmax_tall,
        err_tall=qnorm(1 - 0.05/2)*sqrt(var_single_param(tmax_tall, q0, r)/n_tall),
        err_wide=qnorm(1 - 0.05/2)*sqrt(var_single_param(tmax_wide, q0, r)/n_wide),
        pct_diff=(err_wide-err_tall)/err_tall
    ) |> 
    group_by(tmax_tall, r, q0) |>
    slice_min(qmax_tall, n=1) |>
    ungroup()

# rephrase: how many more sequences are necessary with tall strat to achieve the same error?
n_wait_comp <- expand_grid(qmax_tall, r, q0) |> 
    rowwise() |> 
    mutate(
        tmax_tall=find_tmax(qmax_tall, q0, r),
        tmax_wide=tmax_tall+1,
        ntot_tall=nopt_single_param(tmax_tall, q0, r)*tmax_tall,
        ntot_wide=nopt_single_param(tmax_wide, q0, r)*tmax_wide,
        n_diff_tall=ntot_tall-ntot_wide
        # var_tall=var_single_param(tmax_tall, q0, r),
        # var_wide=var_single_param(tmax_wide, q0, r),
        # n_diff_tall=var_tall/var_wide*tmax_tall - tmax_tall - 1
    ) |> 
    group_by(tmax_tall, r, q0) |>
    slice_min(qmax_tall, n=1) |>
    ungroup()

## for text: savings for an Omicron-like variant at around 10% prevalence:
n_wait_comp |> 
    filter(r %in% c(0.07, 0.12, 0.18)) |> 
    filter(near(qmax_tall, 0.11, tol=0.01))

p1 <- ggplot(err_wait_comp, aes(qmax_tall, pct_diff)) +
    geom_line(aes(col=as.factor(r), group=as.factor(r)), linewidth=1.3) +
    # geom_line(aes(col=r), filter(err_wait_comp, qmax_tall == 0.01), linewidth=1) +
    # geom_vline(
    #     aes(xintercept=max_info_prev), max_info, 
    #     linetype="dashed", col="gray70", linewidth=1.01
    # ) +
    geom_vline(xintercept=0.006, col="white", linewidth=1) +
    geom_vline(xintercept=0, col="gray70", linetype="dashed") +
    scale_x_continuous(labels=scales::label_percent()) +
    scale_y_continuous(labels=scales::label_percent()) +
    scale_color_manual(values=pal_discrete[1:6]) +
    labs(x="current prevalence", y="error difference", color="growth\nadvantage") +
    theme(
        panel.grid.major=element_line(color="gray70", linetype="dashed"), 
        legend.position="none"
    )

p2 <- ggplot(n_wait_comp, aes(qmax_tall, n_diff_tall)) +
    geom_line(aes(col=as.factor(r), group=as.factor(r)), linewidth=1.3) +
    geom_vline(xintercept=0.006, col="white", linewidth=1) +
    geom_vline(xintercept=0, col="gray70", linetype="dashed") +
    scale_x_continuous(labels=scales::label_percent()) +
    # scale_y_continuous(transform="log", labels=scales::label_log()) +
    scale_color_manual(values=pal_discrete[1:6]) +
    labs(x="current prevalence", y="addtl. total sequences", color="growth\nadvantage") +
    coord_cartesian(ylim=c(0, 250)) +
    theme(panel.grid.major=element_line(color="gray70", linetype="dashed"))

plot_grid(p1, p2, nrow=1, rel_widths=c(0.85, 1), labels="AUTO")
ggsave("figs/err-wait-compare-4.pdf", width=8.3, height=3.5)

## alternative version with time instead of prevalence horizontal axis
p1 <- ggplot(err_wait_comp, aes(tmax_tall, pct_diff)) +
    geom_line(aes(col=as.factor(r), group=as.factor(r)), linewidth=1.2) +
    geom_vline(xintercept=0.006, col="white", linewidth=1) +
    geom_vline(xintercept=0, col="gray70", linetype="dashed") +
    scale_y_continuous(labels=scales::label_percent()) +
    scale_color_manual(values=pal_discrete[1:6]) +
    labs(x="current time", y="error difference", color="growth\nadvantage") +
    theme_half_open() +
    theme(panel.grid.major=element_line(color="gray70", linetype="dashed"), legend.position="none")

p2 <- ggplot(n_wait_comp, aes(tmax_tall, n_diff_tall)) +
    geom_line(aes(col=as.factor(r), group=as.factor(r)), linewidth=1.2) +
    geom_vline(xintercept=0.006, col="white", linewidth=1) +
    geom_vline(xintercept=0, col="gray70", linetype="dashed") +
    scale_color_manual(values=pal_discrete[1:6]) +
    labs(x="current time", y="addtl. total sequences", color="growth\nadvantage") +
    theme_half_open() +
    theme(panel.grid.major=element_line(color="gray70", linetype="dashed"))

plot_grid(p1, p2, nrow=1, rel_widths=c(0.85, 1), labels="AUTO")

# total sequences as function of qmax while varying q0----------------------------

q0 <- 10^(-6:-3)
r <- c(0.05, 0.30)
qmax <- seq(0.01, 0.9, length.out=60)

nopt_qmax_q0 <- expand_grid(qmax, r, q0) |>
    rowwise() |>
    mutate(
        tmax=find_tmax(qmax, q0, r),
        nopt=nopt_single_param(tmax, q0, r, error=r*0.15),
        nopt_tot=nopt*tmax
    ) |> 
    group_by(tmax, r, q0) |>
    slice_min(qmax, n=1) |>
    ungroup()

slice_min(nopt_qmax_q0, nopt_tot)

nopt_qmax_q0 |>
    ggplot(aes(qmax, nopt_tot, group=factor(q0), col=factor(q0))) +
    geom_line(linewidth=1.2) +
    facet_wrap(~r, nrow=1, labeller=label_both) +
    scale_color_manual(values=pal_discrete[c(1, 3, 5, 7)], labels=c("1e-6", "1e-5", "1e-4", "1e-3")) +
    scale_y_continuous(transform="log", breaks=10^(1:4), limits=c(10, NA)) +
    scale_x_continuous(transform="log", breaks=c(0.01, 0.03, 0.10, 0.3, 0.9), labels=scales::label_percent()) +
    # scale_x_continuous(transform="logit", breaks=c(0.01, seq(0.1, 0.9, 0.2), 0.99)) +
    labs(x="prevalence threshold", y="total sequences", col="initial\nprevalence") +
    theme_half_open() +
    theme(
        legend.position="right",
        panel.grid.major=element_line(color="gray70", linetype="dashed"),
        axis.text=element_text(size=rel(0.8))
    )

ggsave("figs/nopt-qmax-varq0.pdf", width=6.5, height=3.6)

# information provided per observation and other analytic derivations-------------
# currently not referenced in the manuscript--------------------------------------
nopt_pct_decrease <- function(t, r, q0) {
    1 - 1 / (1 + info_per_t(t, r, q0) / sum(info_per_t(0:(t-1), r, q0)))
}

q0 <- 1e-3
r <- c(0.07, 0.12)
tmax <- 140

max_info_res <- expand_grid(t=1:tmax, r) |> 
    rowwise() |> 
    mutate(
        dom=dom_time(q0, r),
        info=info_per_t(t, r, q0),
        nopt=nopt_single_param(t, q0, r, error=0.15*r),
        pct_decrease=map_dbl(t, nopt_pct_decrease, r, q0)
    ) |> 
    mutate(r=as.factor(r))

tail(max_info_res)

ymax <- max(max_info_res$info)

p1 <- map_dfr(r, \(r) {
    q <- growth_model(tmax, q0, r)
    tibble(r, t=0:tmax, q)
}) |> 
    ggplot(aes(t, q, col=factor(r), group=factor(r))) +
    geom_vline(aes(xintercept=dom, col=r), max_info_res, linetype="dashed") +
    geom_line(linewidth=1.05) +
    scale_color_manual(values=c(pal_discrete[1], pal_discrete[6])) +
    labs(x=NULL, y="variant\nproportion") +
    theme_half_open() +
    theme(legend.position="none")

p2 <- ggplot(max_info_res, aes(t, col=r, group=r)) +
    geom_vline(aes(xintercept=dom, col=r), linetype="dashed", show.legend=FALSE) +
    geom_line(aes(y=info), linewidth=1.05) +
    scale_color_manual(values=c(pal_discrete[1], pal_discrete[6])) +
    labs(
        x=NULL, 
        y="information\nper sequence",
        col="growth\nadvantage"
    ) +
    theme_half_open() +
    theme(legend.position="none")

p3 <- ggplot(max_info_res, aes(t, col=r, group=r)) +
    geom_vline(aes(xintercept=dom, col=r), linetype="dashed", show.legend=FALSE) +
    geom_line(aes(y=nopt), linewidth=1.05) +
    scale_color_manual(values=c(pal_discrete[1], pal_discrete[6])) +
    scale_y_log10(n.breaks=6) +
    # coord_cartesian(ylim=c(0, 100)) +
    labs(
        x=NULL, 
        y="sample\nsize"
    ) +
    theme_half_open() +
    theme(legend.position="none")

p4 <- ggplot(max_info_res, aes(t, col=r, group=r)) +
    geom_vline(aes(xintercept=dom, col=r), linetype="dashed", show.legend=FALSE) +
    geom_line(aes(y=pct_decrease), linewidth=1.05) +
    scale_color_manual(values=c(pal_discrete[1], pal_discrete[6])) +
    scale_y_continuous(labels=scales::label_percent()) +
    labs(
        x="days of observation", 
        y="% decrease\nsample size",
        col="growth\nadvantage"
    ) +
    theme_half_open() +
    theme(legend.position="none")

legend <- get_legend(p2 + theme(legend.position="right"))

plot_grid(
    plot_grid(p1, p2, p3, p4, nrow=4, align="v", axis="l", labels="AUTO"),
    legend,
    nrow=1, rel_widths=c(1, 0.2)
)

ggsave("figs/info-per-t.pdf", width=5.7, height=8)


#  Prevalence uncertainty and sample size for increasing t------------------------
# r <- 0.12 # daily sequencing for this example (cleaner curve)
# q0 <- 5e-3
# tmax <- find_tmax(0.99, q0, r)
# n <- 6
# 
# var_prev_t <- tibble(t=1:tmax, q=growth_model(tmax, q0, r)[-1]) |>
#     rowwise() |>
#     mutate(
#         vr=var_single_param(t, q0, r)/n,
#         vprev=vr * d_prev_single_param(t, q0, r)^2,
#         ymin=qnorm(0.025, q, sqrt(vprev)), 
#         ymax=qnorm(0.975, q, sqrt(vprev)),
#         dprev=d_prev_single_param(t, q0, r)
#     ) |> 
#     ungroup()
# 
# p1 <- ggplot(var_prev_t) +
#     stat_function(
#         fun=\(x) dnorm(x, r, sqrt(var_single_param(30, q0, r)/n)), 
#         col=pal_discrete[1], linewidth=1.2
#         # geom="area", fill=pal_discrete[1]
#     ) +
#     stat_function(
#         fun=\(x) dnorm(x, r, sqrt(var_single_param(55, q0, r)/n)), 
#         col=pal_discrete[6], linewidth=1.2
#         # geom="area", fill=pal_discrete[1]
#     ) +
#     xlim(r+c(-0.04, 0.04)) +
#     labs(x="growth advantage", y="density") +
#     theme_half_open()
# 
# mdprev <- max(var_prev_t$dprev)
# 
# p2 <- ggplot(var_prev_t, aes(t)) +
#     geom_vline(xintercept=30, linetype="dashed", linewidth=1.2, col=pal_discrete[1]) +
#     geom_vline(xintercept=55, linetype="dashed", linewidth=1.2, col=pal_discrete[6]) +
#     geom_line(aes(y=dprev/mdprev), col="gray50", linewidth=1.1, linetype="dotted") +
#     geom_ribbon(aes(ymin=ymin, ymax=ymax), fill=pal_discrete[3], col=NA, alpha=0.65) +
#     geom_line(aes(y=q), col=pal_discrete[3], linewidth=1.2) +
#     scale_y_continuous(sec.axis=sec_axis(transform=~.*mdprev, name="derivative")) +
#     # scale_x_continuous(breaks=c(0, 5, 10)) +
#     labs(x="days", y="prevalence") +
#     coord_cartesian(ylim=c(0, 1)) +
#     theme_half_open()
# 
# plot_grid(p1, p2, nrow=1, rel_widths=c(0.4, 0.6), labels=c("A", "B"))
# 
# ggsave("figs/delta-method-ex.pdf", width=8, height=3.4)
