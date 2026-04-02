library(tidyverse)
library(cowplot)
library(geomtextpath)

source("src/growth-model.R")
source("src/accuracy-calculator.R")

pal_discrete <- c("#008080", "#70a494", "#b4c8a8", "#f6edbd", "#ebaa6aff", "#de8a5a", "#ca562cff")

# weekly example in the results---------------------------------------------------
r <- 0.12*7
q0 <- 1e-4
tmax <- 8

## growth advantage
nopt_single_param(tmax, q0, r)
nopt_growth_adv(tmax, q0, r)

# incorporating sampling bias
nopt_single_param(tmax, 1.37*q0, r)
nopt_growth_adv(tmax, q0, r, b=1.37)

# incorporating TATs and bias
nopt_single_param(tmax-2, 1.37*q0, r)
nopt_growth_adv(tmax, q0, r, b=1.37, tau=2)

## prevalence

# for reference, what prevalence is after tmax weeks
final_prevalence(tmax, q0, r)

nopt_prev_classic(final_prevalence(tmax, q0, r))
nopt_prev(tmax, q0, r)
nopt_prev(tmax, q0, r, b=1.37)
nopt_prev(tmax, q0, r, b=1.37, tau=2)

# TODO any more for the example paragraph you want to write?
nopt_prev(tmax, q0, r, b=1.37, tau=2, error=0.3)

# Top-line rules of thumb----------------------------------------------------------

## TODO Table S1: conservative weekly sequencing recommendations for a moderately
## growing VOI within {X or Y} weeks of it reaching 0.1%
## under two surveillance goals: 1) I want a catch all size for prevalence, dom, and r,
## but with lower accuracy, or 2) I want a highly accurate r estimate

r <- 0.1*7
q0 <- 1e-3
tmax <- c(4, 8)

b <- 1.37
tat <- 2

map_dfr(tmax, \(tm) {
    tibble(
        prev=final_prevalence(tm, q0, r),
        growth_high_acc=nopt_growth_adv(tm, q0, r, b=b, tau=tat),
        prev_lower_acc=nopt_prev(tm, q0, r, error=0.25, level=0.2, b=b, tau=tat),
        dom_lower_acc=nopt_dom_time(tm, q0, r, error=0.25, level=0.2, b=b, tau=tat)
    )
})

# growth advantage
# r <- 0.05*7
# q0 <- 0.01
# 
# nopt_single_param(4, q0, r)
# nopt_single_param(4, q0, r, error=0.25*r, level=0.2)
# nopt_single_param(8, q0, r)
# 
# # prevalence
# r <- 0.*7
# q0 <- 0.01
# 
# (q4wk <- final_prevalence(4, q0, r))
# (q8wk <- final_prevalence(8, q0, r))
# 
# nopt_g_single_param(4, q0, r, d_prev_single_param, error=0.15*q4wk)
# nopt_g_single_param(4, q0, r, d_prev_single_param, error=0.25*q4wk, level=0.2)
# nopt_g_single_param(8, q0, r, d_prev_single_param, error=0.15*q8wk)
# 
# nopt_single_param(4, q0, r)
# nopt_g_single_param(4, q0, r, )
# nopt_prev_classic(4, q0, r, error=0.15*final_prevalence(4, q0, r))
# 
# nopt_single_param(8, q0, r)
# nopt_g_single_param(8, q0, r, d_prev_single_param, error=0.15*final_prevalence(8, q0, r))
# nopt_prev_classic(8, q0, r, error=0.15*final_prevalence(8, q0, r))

## total sequencing versions for a XXX surveillance network
r <- 0.01
q0 <- 1e-4
qmax <- c(0.1, 0.3)

map_dfr(qmax, \(qm) {
    tmax <- find_tmax(qm, q0, r)
    tibble(
        qmax=qm,
        tmax=tmax,
        dom_time=dom_time(q0, r, round=FALSE),
        dom_err=dom_time-find_tmax(0.5-0.5*0.25, q0, r, round=FALSE),
        growth=nopt_single_param(tmax, q0, r, error=0.15*r) * tmax,
        prev=nopt_g_single_param(tmax, q0, r, d_prev_single_param, error=0.25*qm, level=0.2) * tmax,
        dom=nopt_g_single_param(tmax, q0, r, d_dom_single_param, error=dom_err, level=0.2) * tmax
    )
})
    
# plots for desired prevalence on log-log scale-----------------------------------
q0 <- 1e-4
# qmax <- c(0.02, 0.1)
# r <- seq(0.05, 0.3, length.out=60)
qmax <- seq(0.01, 0.99, length.out=60)
r <- c(0.01, 0.07, 0.12, 0.18, 0.24, 0.3)

nopt_grid_qmax <- expand_grid(qmax, r) |>
    rowwise() |>
    mutate(
        tmax=find_tmax(qmax, q0, r),
        nopt=nopt_growth_adv(tmax, q0, r, error=0.15),
        nopt_tot=nopt*tmax
    ) |> 
    group_by(tmax, r) |>
    slice_min(qmax, n=1) |>
    ungroup()

lm_n <- lm(log(nopt) ~ log(qmax), nopt_grid_qmax)
lm_ntot <- lm(log(nopt_tot) ~ log(qmax), nopt_grid_qmax)

# percentage decrease in daily samples needed for a 1% increase in prevalence
(1.01^(lm_n$coefficients[2]) - 1) * 100
# percentage decrease in total samples needed for a 1% increase in prevalence
(1.01^(lm_ntot$coefficients[2]) - 1) * 100

p1 <- nopt_grid_qmax |>
    # mutate(label=paste0("q[T]=", qmax)) |>
    filter(nopt >= 1/7) |>
    ggplot(aes(qmax, nopt, group=factor(r), col=factor(r))) +
    geom_line(linewidth=1.2) +
    scale_color_manual(values=pal_discrete[1:6]) +
    scale_y_continuous(transform="log", breaks=c(1, 10, 100, 200)) +
    scale_x_continuous(transform="log", breaks=c(0.01, 0.03, 0.10, 0.3, 0.9), labels=scales::label_percent()) +
    # scale_x_continuous(transform="logit", breaks=c(0.01, seq(0.1, 0.9, 0.2), 0.99)) +
    labs(x="prevalence threshold", y="sequences per day", col="growth\nrate") +
    theme_half_open() +
    theme(
        legend.position="none",
        panel.grid.major=element_line(color="gray70", linetype="dashed"),
        axis.text=element_text(size=rel(0.8))
    )

p2 <- ggplot(nopt_grid_qmax, aes(qmax, nopt_tot, group=factor(r), col=factor(r))) +
    geom_line(linewidth=1.2) +
    # geom_segment(x=log(0.02), xend=log(0.2), y=log(700), yend=log(700) - 1.151*(log(0.2)-log(0.02)), linewidth=1.1, linetype="dotted", col="gray50") +
    # annotate("text", 0.18, 550, label="∇ ≈ -1.15", size=8, col="gray50") +
    scale_color_manual(values=pal_discrete[1:6]) +
    scale_y_continuous(transform="log", breaks=c(1, 100, 500, c(1, 2, 4)*1000)) +
    scale_x_continuous(transform="log", breaks=c(0.01, 0.03, 0.10, 0.3, 0.9), labels=scales::label_percent()) +
    labs(x="prevalence threshold", y="total sequences", col="growth\nadvantage") +
    theme_half_open() +
    theme(
        legend.position="right",
        panel.grid.major=element_line(color="gray70", linetype="dashed"),
        axis.text=element_text(size=rel(0.8))
    )

plot_grid(p1, p2, nrow=1, rel_widths=c(1, 1.33), labels="AUTO")
ggsave("figs/nopt-single-param-qmax.pdf", width=8.1, height=3.6)

# Figure 4 alternative: same as before but with new domination time line in B-----
r <- 0.12
q0 <- 5e-3
tmax <- find_tmax(0.99, q0, r)
n <- 6

var_prev_t <- tibble(t=1:tmax, q=growth_model(tmax, q0, r)[-1]) |>
    rowwise() |>
    mutate(
        # vr=var_single_param(t, q0, r)/n,
        # vprev=vr * d_prev_single_param(t, q0, r)^2,
        vprev=var_prev(t, q0, r)/n,
        ymin=qnorm(0.025, q, sqrt(vprev)), 
        ymax=qnorm(0.975, q, sqrt(vprev)),
        ymin_classic=qnorm(0.025, q, sqrt(q*(1-q)/n)),
        ymax_classic=qnorm(0.975, q, sqrt(q*(1-q)/n)),
        dprev=dprev_dr(t, q0, r)
    ) |> 
    ungroup()

pinset <- ggplot() +
    stat_function(
        fun=\(x) dnorm(x, r, sqrt(var_growth_adv(30, q0, r)/n)), 
        col=pal_discrete[5], 
        # col="gray60",
        linetype="dotted", linewidth=0.9
        # geom="area", fill=pal_discrete[1]
    ) +
    stat_function(
        fun=\(x) dnorm(x, r, sqrt(var_growth_adv(55, q0, r)/n)), 
        col=pal_discrete[5], 
        linetype="dashed", linewidth=0.9
        # geom="area", fill=pal_discrete[1]
    ) +
    scale_x_continuous(breaks=c(0.08, 0.12, 0.16), limits=r+c(-0.04, 0.04)) +
    labs(x="est. growth advantage", y="density") +
    theme_half_open(10) +
    theme(
        axis.text.y=element_blank(),
        axis.ticks.y=element_blank(),
        panel.background=element_rect(fill="white")
    )

pmain <- ggplot(var_prev_t, aes(t)) +
    # geom_vline(xintercept=30, linetype="dashed", linewidth=1.1, col=pal_discrete[3]) +
    # geom_vline(xintercept=55, linetype="dashed", linewidth=1.1, col=pal_discrete[5]) +
    geom_segment(x=30, xend=30, y=-Inf, yend=final_prevalence(30, q0, r), linetype="dotted", linewidth=1, col=pal_discrete[5]) +
    geom_segment(x=55, xend=55, y=-Inf, yend=final_prevalence(55, q0, r), linetype="dashed", linewidth=1, col=pal_discrete[5]) +
    geom_ribbon(aes(ymin=ymin_classic, ymax=ymin), fill=pal_discrete[1], col=NA, alpha=0.65) +
    geom_ribbon(aes(ymin=ymax, ymax=ymax_classic), fill=pal_discrete[1], col=NA, alpha=0.65) +
    geom_ribbon(aes(ymin=ymin, ymax=ymax), fill=pal_discrete[7], col=NA, alpha=0.65) +
    geom_line(aes(y=q), col=pal_discrete[7], linewidth=1.2) +
    # scale_y_continuous(sec.axis=sec_axis(transform=~.*mdprev, name="derivative")) +
    scale_y_continuous(breaks=c(0, 0.25, 0.5, 0.75, 1.0)) +
    labs(x="days", y="estimated prevalence") +
    # coord_cartesian(ylim=c(0, 1)) +
    theme_half_open() +
    theme(plot.margin=unit(c(1, 4, 1, 1), "mm"))

p1 <- ggdraw(pmain) + draw_plot(pinset, 0.175, 0.62, 0.37, 0.37)

# plot_grid(p1, p2, nrow=1, rel_widths=c(0.4, 0.6), labels=c("A", "B"))
# ggsave("figs/delta-method-ex.pdf", width=4.1, height=3.7)

## Now compare prevalence with cross sectional and other things of interest
r <- 0.12
q0 <- 1e-4
qmax <- seq(0.01, 0.99, length.out=80)

nopt_prev_comp <- tibble(qmax) |> 
    rowwise() |> 
    mutate(
        tmax=find_tmax(qmax, q0, r),
        nopt_prev_xs=nopt_prev_classic(qmax, error=0.15),
        nopt_prev_per=nopt_prev_qmax(qmax, q0, r),
        nopt_r=nopt_growth_adv_qmax(qmax, q0, r),
        nopt_dom=nopt_dom_time_qmax(qmax, q0, r)
        # dom_time=dom_time(q0, r, round=FALSE),
        # dom_err=dom_time-find_tmax(0.5-0.5*0.15, q0, r, round=FALSE),
        # nopt_prev_xs=nopt_prev_classic(tmax, q0, r, error=qmax*0.25),
        # nopt_prev_per=nopt_g_single_param(tmax, q0, r, d_prev_single_param, error=qmax*0.15),
        # nopt_r=nopt_single_param(tmax, q0, r, error=r*0.15),
        # nopt_dom=nopt_g_single_param(
        #     tmax, q0, r, d_dom_single_param, error=dom_err
        # )
    ) |> 
    group_by(tmax) |>
    slice_min(qmax, n=1) |>
    ungroup()

p2 <- nopt_prev_comp |> 
    pivot_longer(contains("nopt")) |> 
    mutate(name=fct_inorder(name)) |> 
    filter(value >= 1/7) |> 
    ggplot(aes(qmax, value, col=name)) +
    geom_line(linewidth=1.3) +
    # geom_vline(xintercept=0.01, linetype="dashed", linewidth=1.04, col="gray50") +
    scale_y_continuous(transform="log", breaks=10^(0:5), labels=scales::label_comma()) +
    scale_x_continuous(
        breaks=c(0.01, 0.25, 0.5, 0.75, 0.99), 
        labels=scales::label_percent()
    ) +
    scale_color_manual(
        values=c(pal_discrete[c(1, 7, 5, 3)]),
        labels=c("prevalence - cross sect.", "prevalence - periodic", "growth advantage", "dominance time")
    ) +
    # xlim(c(0, 180)) +
    labs(x="prevalence", y="sequences per day", col=NULL) +
    theme(
        legend.position=c(0.42, 0.84), axis.text=element_text(size=rel(0.8)), 
        legend.box.background=element_rect(fill="white", color="white"),
        panel.grid.major=element_line(color="gray70", linetype="dashed"),
        legend.text=element_text(size=rel(0.85)), 
        plot.margin=unit(c(0.1, 1.8, 0.1, 0.1), "cm"),
    )

plot_grid(p1, p2, nrow=1, labels="AUTO", rel_widths=c(0.85, 1))
ggsave("figs/nopt-compare-all-3.pdf", width=8.4, height=4)
