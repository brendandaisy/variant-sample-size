library(tidyverse)
library(cowplot)

source("src/accuracy-calculator.R")
source("src/power-calculator.R")

# TODO add these as tests
power_nopt_growth_adv(4, 0.9, -0.2)
power_nopt_growth_adv(4, 0.1, 0.2)

# "achieving power is harder when q0 is low and r < 0"
power_nopt_growth_adv(4, 0.1, -0.2)

##
theme_set(theme_half_open())

pal_discrete <- c("#008080", "#70a494", "#b4c8a8", "#f6edbd", "#ebaa6aff", "#de8a5a", "#ca562cff")

q0 <- 0.9
r <- -0.35
tmax <- 4

nopt_growth_adv(tmax, q0, r, error=0.15)
power_nopt_growth_adv(tmax, q0, r, power=0.8, level=0.05)

# plot confirming the claimed bounds on q0 and r
nopt_measles <- expand_grid(q0=seq(0.5, 0.9, length.out=60), r=-c(0.2, 0.35, 0.5)) |> 
    rowwise() |> 
    mutate(
        nopt_acc=nopt_growth_adv(tmax, q0, r, error=0.15),
        nopt_power=power_nopt_growth_adv(tmax, q0, r, power=0.8)
    ) |> 
    ungroup()

p1 <- ggplot(nopt_measles, aes(q0, nopt_power, col=as.factor(r))) +
    geom_line(linewidth=1.1) +
    scale_color_manual(values=pal_discrete[c(1, 3, 6)]) +
    labs(
        x="initial prevalence", col="growth\nadvantage", 
        y="sequences per week"
    ) +
    theme(panel.grid.major=element_line(color="gray70", linetype="dashed"))

# ggsave("figs/measles-power-check-bounds.pdf", width=5.1, height=3.2)

q0 <- 0.8
r <- -0.35
n <- 1

pow_measles_lowsamp <- map(
    2:10, 
    \(tmax) tibble_row(
        tmax, 
        q=final_prevalence(tmax, q0, r),
        var_r=var_growth_adv(tmax, q0, r)/n,
        power=power_growth_adv(n, tmax, q0, r, level=0.05)
    )
) |> 
    list_rbind() |> 
    mutate(
        ymin=qnorm(0.025, r, sqrt(var_r)),
        ymax=qnorm(0.975, r, sqrt(var_r))
    )

pow_measles_lowsamp$ysamp <- c(Inf, Inf, -Inf, Inf, -Inf, Inf, -Inf, -Inf, -Inf)

# Extract primary boundaries
min_val <- min(pow_measles_lowsamp$ymin)
max_val <- max(pow_measles_lowsamp$ymax)
range_val <- max_val - min_val

p2 <- ggplot(pow_measles_lowsamp, aes(tmax)) +
    annotate("rect", xmin=-Inf, xmax=Inf, ymin=-Inf, ymax=0, fill="gray80") +
    geom_ribbon(aes(ymin=ymin, ymax=ymax), fill=pal_discrete[3], alpha=0.8) +
    geom_hline(yintercept=r, col="#7c916e") +
    geom_hline(yintercept=0.8*range_val + min_val, linetype="dashed", col="tomato") +
    geom_line(aes(y=power*range_val + min_val), color="tomato", linewidth=1.1) +
    geom_point(aes(y=ysamp), shape=1) +
    scale_y_continuous(
        name = "est. growth advantage",
        sec.axis = sec_axis(
            transform = ~ (. - min_val) / range_val,
            name = "power"
        )
    ) +
    scale_x_continuous(breaks=2:10, name="weeks", expand=expansion()) +
    coord_cartesian(clip="off") +
    theme(
        axis.line.y.right=element_line(color="tomato"),
        axis.ticks.y.right=element_line(color="tomato")
    )

plot_grid(p1, p2, labels=c("A", "B"), rel_widths=c(1.15, 1))

ggsave("figs/measles-two-panel.pdf", width=8.5, height=4)

# ggplot(nopt_measles, aes(q0, r)) +
#     geom_raster(aes(fill=nopt_power), interpolate=TRUE) +
#     geom_contour(aes(z=log(nopt_power)), col="gray80") +
#     scale_fill_viridis_c(
#         option="mako"
#         # breaks=c(2, 5.5, 9),
#         # 
#     ) +
#     scale_x_continuous(expand=expansion()) +
#     scale_y_continuous(expand=expansion()) +
#     labs(
#         x="initial prevalence", y="growth advantage", 
#         fill="sequences\nper week"
#     )

# ggsave("figs/measles-power-check-bounds.pdf", width=5.5, height=4.3)
