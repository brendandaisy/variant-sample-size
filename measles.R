library(tidyverse)
library(cowplot)

source("src/growth-model.R")
source("src/nopt-single-param.R")

theme_set(theme_half_open())

q0 <- 0.5
r <- -0.05*7
tmax <- 4


nopt_single_param(tmax, q0, r, error=0.15*abs(r))
nopt_power(tmax, q0, r, power=0.8)

# plot confirming the claimed bounds on q0 and r
# note how 
nopt_measles <- expand_grid(q0=seq(0.5, 0.9, length.out=60), r=seq(-0.35, -1, length.out=60)) |> 
    rowwise() |> 
    mutate(
        nopt_acc=nopt_single_param(tmax, q0, r, error=0.15*abs(r)),
        nopt_power=nopt_power(tmax, q0, r, power=0.8)
    ) |> 
    ungroup()


ggplot(nopt_measles, aes(q0, r)) +
    geom_raster(aes(fill=nopt_power), interpolate=TRUE) +
    geom_contour(aes(z=nopt_power), col="gray80") +
    scale_fill_viridis_c(
        option="mako",
        breaks=c(2, 5.5, 9)
    ) +
    scale_x_continuous(expand=expansion()) +
    scale_y_continuous(expand=expansion()) +
    labs(
        x="initial prevalence", y="growth advantage", 
        fill="sequences\nper week"
    )

ggsave("figs/measles-power-check-bounds.pdf", width=5.5, height=4.3)
