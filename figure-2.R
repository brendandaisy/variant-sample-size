library(tidyverse)
library(cowplot)

source("src/growth-model.R")
source("src/nopt-single-param.R")

theme_set(theme_half_open())

pal_discrete <- c("#008080", "#70a494", "#b4c8a8", "#f6edbd", "#ebaa6aff", "#de8a5a", "#ca562cff")

# Panel A: example logistic curves with different selection coefficients----------
q0 <- 1e-4
# qmax <- c(0.01, 0.1)
r <- c(0.07, 0.12)
# params <- expand_grid(qmax, r)

curves <- map_dfr(r, \(r) {
    q <- growth_model(120, q0, r)
    obs10 <- rbinom(length(q), 10, q) / 10
    obs100 <- rbinom(length(q), 100, q) / 100
    tibble(r, t=0:120, q, `10`=obs10, `100`=obs100)
})

## version for Inkscape
# curves |> 
#     filter(r == 0.12) |> 
#     ggplot(aes(t, q)) +
#     geom_line(col="gray60", linewidth=1.6) +
#     theme_half_open() +
#     theme(
#         axis.title=element_blank(),
#         axis.text=element_blank(),
#         axis.ticks=element_blank(),
#         axis.line=element_line(color="gray70", linewidth=1)
#     )
# 
# ggsave("figs/logistic-growth-blank.pdf", width=4.5, height=2.9)

p_text <- function() theme(
    text=element_text(size=12),
    axis.text=element_text(size=10),
    legend.text=element_text(size=10),
)

theme_blank <- function() theme(
    legend.position="none",
    axis.title=element_blank(),
    axis.text=element_blank(),
    axis.ticks=element_blank()
)

curves |> 
    pivot_longer(c(`10`, `100`)) |> 
    ggplot(aes(t, q, col=factor(r), group=factor(r))) +
    geom_line() +
    geom_point(aes(y=value, shape=name), alpha=0.6) +
    scale_shape_manual(values=c(1, 16)) +
    scale_color_manual(values=c(pal_discrete[1], pal_discrete[6])) +
    labs(
        x="days since variant introduction", y="variant proportion",
        col="growth\nadvantage", shape="sample\nsize"
    ) +
    theme_blank() +
    theme(axis.line=element_blank())
    # guides(color=guide_legend(order=1))
    # theme(
    #       legend.key.height=unit(0.8, "cm"), 
    #       plot.margin=unit(c(10, 0, 5, 0), "mm"),
    #       legend.key.spacing.y=unit(-2.5, "mm"),
    #       legend.spacing=unit(1, "mm")
    # )

ggsave("figs/pres-versions/background.pdf", width=7, height=4.5)

# alternative panel A showing effect of each input--------------------------------
q0 <- 1e-2
r <- 0.1
tmax <- find_tmax(0.7, q0, r)

curve_base <- tibble(
    t=0:tmax,
    q=growth_model(tmax, q0, r)
)

curve_obs <- curve_base |> 
    filter(t %% 2 == 0) |> 
    mutate(
        `10`=rbinom(length(q), 10, q) / 10,
        `100`=rbinom(length(q), 100, q) / 100
    ) |> 
    pivot_longer(c(`10`, `100`))

# curves_alt <- bind_rows(
#     tibble(g="r", t=0:(tmax-12), q=growth_model(max(t), q0, r+0.06)),
#     tibble(g="q0", t=0:(tmax-10), q=growth_model(max(t), 4*q0, r)),
#     tibble(g="T", t=tmax:(tmax+15), q=final_prevalence(t, q0, r))
# )

curve_r <- tibble(t=0:25, q=growth_model(max(t), q0, r+0.06))
curve_q0 <- tibble(t=0:(tmax-12), q=growth_model(max(t), 4*q0, r))
curve_tmax <- tibble(t=tmax:(tmax+15), q=final_prevalence(t, q0, r))

ggplot(curve_base, aes(t, q)) +
    geom_line(col=pal_discrete[7], linewidth=1.1) +
    geom_point(aes(y=value, shape=name), curve_obs, col=pal_discrete[7], alpha=0.5) +
    geom_line(aes(group=g, color=g), curves_alt, linewidth=1, show.legend=FALSE) +
    scale_color_manual(values=pal_discrete[c(1, 5, 3)]) +
    scale_shape_manual(values=c(1, 16)) +
    labs(
        x="days since variant introduction", y="variant proportion",
        shape="sequences\nper day"
    )

pbase <- ggplot(curve_base, aes(t, q)) +
    geom_line(col="gray70", linewidth=1.15) +
    geom_point(aes(y=value, shape=name), curve_obs, col="gray70", alpha=0.5) +
    scale_shape_manual(values=c(1, 16)) +
    scale_y_continuous(limits=c(0, 1), labels=scales::label_percent()) +
    xlim(0, max(curve_tmax$t)) +
    labs(
        x="days since variant introduction", y="variant proportion",
        shape="sequences\nper day"
    )

ggsave("figs/pres-versions/curve4.pdf", p3, width=5.5, height=3.1)

p1 <- pbase + # TODO for figure, don't want the legend
    geom_line(data=curve_r, col=pal_discrete[7], linewidth=1.15)

p2 <- pbase + geom_line(data=curve_q0, col=pal_discrete[7], linewidth=1.15)

p3 <- pbase + geom_line(data=curve_tmax, col=pal_discrete[7], linewidth=1.15)

## random figure for CSTE AMD presentation
r <- c(0.08, 0.11, 0.178)
curve_qmax <- tibble(r, tmax=find_tmax(0.5, q0, r)) |> 
    rowwise() |> 
    mutate(
        t=list(0:tmax),
        q=list(final_prevalence(t, q0, r))
    ) |> 
    unnest()

ggplot(curve_qmax, aes(t, q, group=as.factor(r))) +
    geom_line(col=pal_discrete[7], linewidth=1.15) +
    geom_segment(
        aes(x=tmax, xend=tmax, y=0, yend=0.5), 
        col=pal_discrete[7], linewidth=1, linetype="dotted"
    ) +
    geom_hline(yintercept=0.5, col="gray70", linetype="dashed", linewidth=1.15) +
    scale_y_continuous(limits=c(0, 1), labels=scales::label_percent()) +
    xlim(0, max(curve_tmax$t)) +
    labs(x="days since variant introduction", y="variant proportion")

ggsave("figs/pres-versions/curve-qmax.pdf", width=4.4, height=3.1)

## nopt for different settings
nopt_grid1 <- expand_grid(tmax=10:70, r=seq(0.05, 0.3, length.out=60)) |>
    rowwise() |>
    mutate(
        nopt=max(nopt_single_param(tmax, q0=1e-4, r, error=r*0.15), 1),
        nopt_total=nopt*tmax,
    )

nopt_grid2 <- expand_grid(r=seq(0.05, 0.3, length.out=60), qm=seq(-5, -2, length.out=60)) |>
    rowwise() |>
    mutate(
        nopt=max(nopt_single_param(tmax=30, q0=10^qm, r, error=r*0.15), 1),
        nopt_total=nopt*tmax,
    )

nopt_grid3 <- expand_grid(tmax=10:70, qm=seq(-5, -2, length.out=60)) |>
    rowwise() |>
    mutate(
        nopt=max(nopt_single_param(tmax, q0=10^qm, r=0.12, error=r*0.15), 1),
        nopt_total=nopt*tmax,
    )

pal_lim <- max(max(nopt_grid1$nopt), max(nopt_grid2$nopt), max(nopt_grid3$nopt))

p2 <- ggplot(nopt_grid1, aes(tmax, r)) +
    geom_raster(aes(fill=nopt), interpolate=TRUE) +
    geom_contour(aes(z=log10(nopt)), col="gray80", bins=8) +
    # geom_hline(yintercept=r, col="gray70", linetype="31", linewidth=1.05) +
    scale_fill_viridis_c(option="mako", transform="log", breaks=scales::breaks_log(7), labels=scales::label_comma(), limits=c(NA, pal_lim)) +
    scale_x_continuous(expand=expansion()) +
    scale_y_continuous(expand=expansion()) +
    labs(
        x="days of observation", 
        y="growth advantage", 
        fill="sequences\nper day"
    ) +
    p_text() +
    theme(legend.position="none")

p3 <- ggplot(nopt_grid2, aes(qm, r)) +
    geom_raster(aes(fill=nopt), interpolate=TRUE) +
    geom_contour(aes(z=log10(nopt)), col="gray80", bins=8) +
    # geom_hline(yintercept=r, col="gray70", linetype="31", linewidth=1.05) +
    scale_fill_viridis_c(option="mako", transform="log", breaks=scales::breaks_log(7), labels=scales::label_comma(), limits=c(NA, pal_lim)) +
    scale_x_continuous(expand=expansion(), labels=c("1e-5", "1e-4", "1e-3", "1e-2")) +
    scale_y_continuous(expand=expansion()) +
    labs(
        x="initial proportion", 
        y="growth advantage", 
        fill="sequences per day"
    ) +
    p_text() +
    theme(legend.position="none")

p4 <- ggplot(nopt_grid3, aes(tmax, qm)) +
    geom_raster(aes(fill=nopt), interpolate=TRUE) +
    geom_contour(aes(z=log10(nopt)), col="gray80", bins=8) +
    # geom_hline(yintercept=r, col="gray70", linetype="31", linewidth=1.05) +
    scale_fill_viridis_c(option="mako", transform="log", breaks=scales::breaks_log(7), labels=scales::label_comma()) +
    scale_x_continuous(expand=expansion()) +
    scale_y_continuous(expand=expansion(), labels=c("1e-5", "1e-4", "1e-3", "1e-2")) +
    labs(
        x="days of observation", 
        y="initial proportion", 
        fill="sequences\nper day"
    ) +
    p_text() +
    theme(legend.position="none", plot.background=element_rect(fill="transparent", color=NA))

legend <- get_legend(
    p2 + theme(
        legend.position="right", 
        legend.key.height=unit(0.7, "cm"),
        legend.margin=margin(0, 5, 15, 0, "mm")
    )
)

plot_grid(plot_grid(
    plot_grid(NULL, p1, NULL, nrow=1, rel_widths=c(0.1, 0.8, 0.1), labels=c("", "A", "")),
    plot_grid(
        p2, p3, p4, NULL, legend,
        nrow=1,
        rel_widths=c(1, 1, 1, 0.25, 0.09),
        labels=c("B", "C", "D", "", "")
    ),
    nrow=2, rel_heights=c(1, 0.8)
), NULL, nrow=1, rel_widths=c(1, 0.05))

ggsave("figs/nopt-r-first-plot.pdf", width=7.2, height=5)

nopt_grid2 |>
    filter(isTRUE(all.equal(r, 0.10084746, tol=0.01)) | r == 0.3) |> 
    ggplot(aes(qm, nopt, col=r, group=r)) +
    geom_line()

nopt_grid4 |>
    ggplot(aes(rel_err, nopt, col=r, group=r)) +
    geom_line()

plot_grid(p1, p2, nrow=1, rel_widths=c(0.55, 0.45), labels=c("A", "B"))

ggsave("figs/nopt-first-fig.pdf", width=4.7, height=3.2)