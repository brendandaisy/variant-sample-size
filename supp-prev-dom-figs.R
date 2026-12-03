# let's separate the supplemental figures a bit.
# this one will contain all the ones related to sample sizes for prevalence
# and/or dominance time
library(tidyverse)
library(cowplot)

source("src/growth-model.R")
source("src/accuracy-calculator.R")

pal_discrete <- c("#008080", "#70a494", "#b4c8a8", "#f6edbd", "#ebaa6aff", "#de8a5a", "#ca562cff")

theme_set(theme_half_open())

# Figure S3: sample sizes for prevalence and dominance time for varying r---------
# highlighting differences between daily and total sequences----------------------
q0 <- 1e-4
r <- seq(0.05, 0.20, length.out=100)
qmax <- seq(0.05, 0.95, length.out=100) # prevalence to estimate / observe until

nopt_prev_dom_grid <- expand_grid(r, qmax) |> 
    rowwise() |> 
    mutate(
        tmax=find_tmax(qmax, q0, r),
        nopt_r=nopt_growth_adv(tmax, q0, r), # for next fig
        nopt_prev=nopt_prev(tmax, q0, r),
        nopt_prev_tot=nopt_prev*tmax,
        nopt_dom=nopt_dom_time(tmax, q0, r),
        nopt_dom_tot=nopt_dom*tmax
    ) |> 
    ungroup()

nopt_prev_dom_sm <- select(nopt_prev_dom_grid, qmax, r)

nopt_prev_dom_sm$nopt_prev <- predict(
    loess(log(nopt_prev) ~ r + qmax, nopt_prev_dom_grid),
    nopt_prev_dom_grid
)

nopt_prev_dom_sm$nopt_dom <- predict(
    loess(log(nopt_dom) ~ r + qmax, nopt_prev_dom_grid),
    nopt_prev_dom_grid
)

nopt_prev_dom_sm$nopt_prev_tot <- predict(
    loess(log(nopt_prev_tot) ~ r + qmax, nopt_prev_dom_grid),
    nopt_prev_dom_grid
)

nopt_prev_dom_sm$nopt_dom_tot <- predict(
    loess(log(nopt_dom_tot) ~ r + qmax, nopt_prev_dom_grid),
    nopt_prev_dom_grid
)

p1 <- nopt_prev_dom_grid |> 
    pivot_longer(c(nopt_prev, nopt_dom)) |>
    mutate(name=fct_inorder(name)) |> 
    ggplot(aes(qmax, r)) +
    geom_raster(aes(fill=value), interpolate=FALSE) +
    geom_contour(
        aes(z=value),
        mutate(pivot_longer(nopt_prev_dom_sm, c(nopt_prev, nopt_dom)), name=fct_inorder(name)),
        col="gray80", breaks=log(c(1, 10, 30, 100))
    ) +
    facet_wrap(
        ~name, nrow=1,
        labeller=labeller(name=c(nopt_prev="prevalence", nopt_dom="dominance time"))
    ) +
    scale_fill_viridis_c(
        option="mako", transform="log",
        breaks=c(1/7, 1, 10, 100), labels=c("1/7", "1", "10", "100")
        # breaks=scales::breaks_log(), labels=scales::label_number(1)
    ) +
    scale_x_continuous(
        expand=expansion(),
        breaks=c(0.05, 0.25, 0.5, 0.75, 0.95),
        labels=scales::label_percent()
    ) +
    scale_y_continuous(expand=expansion()) +
    labs(
        x="observation threshold",
        y="growth advantage",
        fill="sequences\nper day"
    ) +
    theme(axis.line=element_blank(), panel.spacing=unit(8, "mm"))

p2 <- nopt_prev_dom_grid |> 
    pivot_longer(c(nopt_prev_tot, nopt_dom_tot)) |>
    mutate(name=fct_inorder(name)) |> 
    ggplot(aes(qmax, r)) +
    geom_raster(aes(fill=value), interpolate=FALSE) +
    geom_contour(
        aes(z=value),
        mutate(pivot_longer(nopt_prev_dom_sm, c(nopt_prev_tot, nopt_dom_tot)), name=fct_inorder(name)),
        col="gray80", breaks=log(c(100, 1000, 3000, 10000))
    ) +
    facet_wrap(
        ~name, nrow=1,
        labeller=labeller(name=c(nopt_prev_tot="prevalence", nopt_dom_tot="dominance time"))
    ) +
    scale_fill_viridis_c(
        option="magma", transform="log",
        breaks=scales::breaks_log(), labels=scales::label_number(1)
    ) +
    scale_x_continuous(
        expand=expansion(),
        breaks=c(0.05, 0.25, 0.5, 0.75, 0.95),
        labels=scales::label_percent()
    ) +
    scale_y_continuous(expand=expansion()) +
    labs(
        x="observation threshold",
        y="growth advantage",
        fill="total\nsequences"
    ) +
    theme(axis.line=element_blank(), panel.spacing=unit(8, "mm"))

plot_grid(p1, p2, labels="AUTO", nrow=2)
ggsave("figs/supp-prev-dom-grid-2.pdf", width=8, height=7.4)

# p1 <- nopt_prev_dom_grid |> 
#     ggplot(aes(qmax, r)) +
#     geom_raster(aes(fill=nopt_prev), interpolate=FALSE) +
#     geom_contour(aes(z=nopt_prev_sm), col="gray80", bins=6) +
#     scale_fill_viridis_c(
#         option="mako", transform="log",
#         breaks=scales::breaks_log(), labels=scales::label_number(1)
#     ) +
#     scale_x_continuous(
#         expand=expansion(),
#         breaks=c(0.05, 0.25, 0.5, 0.75, 0.95), 
#         labels=scales::label_percent()
#     ) +
#     scale_y_continuous(expand=expansion()) +
#     labs(
#         x="target prevalence",
#         y="growth advantage",
#         fill="sequences\nper day"
#     ) +
#     theme(axis.line=element_blank())
# 
# p2 <- nopt_prev_dom_grid |> 
#     # mutate(nopt_dom_time=ifelse(qmax < 0.5, nopt_dom_time, NA)) |> 
#     filter(qmax < 0.5) |> 
#     ggplot(aes(qmax, r)) +
#     geom_raster(aes(fill=nopt_dom), interpolate=FALSE) +
#     geom_contour(aes(z=nopt_dom_sm), col="gray80", bins=6) +
#     scale_fill_viridis_c(
#         option="magma", transform="log",
#         breaks=scales::breaks_log(), labels=scales::label_comma(),
#         na.value="gray50"
#     ) +
#     scale_x_continuous(
#         expand=expansion(),
#         breaks=c(0.05, 0.25, 0.5, 0.75, 0.95), 
#         labels=scales::label_percent()
#     ) +
#     scale_y_continuous(expand=expansion()) +
#     labs(
#         x="final observed prevalence",
#         y="growth advantage",
#         fill="sequences\nper day"
#     ) +
#     theme(axis.line=element_blank())
# 
# p3 <- nopt_prev_dom_grid |> 
#     ggplot(aes(qmax, r)) +
#     geom_raster(aes(fill=nopt_prev_tot), interpolate=FALSE) +
#     geom_contour(aes(z=nopt_prev_tot_sm), col="gray80", bins=6) +
#     scale_fill_viridis_c(
#         option="mako", transform="log",
#         breaks=scales::breaks_log(), labels=scales::label_comma()
#     ) +
#     scale_x_continuous(
#         expand=expansion(),
#         breaks=c(0.05, 0.25, 0.5, 0.75, 0.95), 
#         labels=scales::label_percent()
#     ) +
#     scale_y_continuous(expand=expansion()) +
#     labs(
#         x="target prevalence",
#         y="growth advantage",
#         fill="total\nsequences"
#     ) +
#     theme(axis.line=element_blank())
# 
# p4 <- nopt_prev_dom_grid |> 
#     # mutate(nopt_dom_time=ifelse(qmax < 0.5, nopt_dom_time, NA)) |> 
#     filter(qmax < 0.5) |> 
#     ggplot(aes(qmax, r)) +
#     geom_raster(aes(fill=nopt_dom_tot), interpolate=FALSE) +
#     geom_contour(aes(z=nopt_dom_tot_sm), col="gray80", bins=6) +
#     scale_fill_viridis_c(
#         option="magma", transform="log",
#         breaks=scales::breaks_log(), labels=scales::label_comma(),
#         na.value="gray50"
#     ) +
#     scale_x_continuous(
#         expand=expansion(),
#         breaks=c(0.05, 0.25, 0.5, 0.75, 0.95), 
#         labels=scales::label_percent()
#     ) +
#     scale_y_continuous(expand=expansion()) +
#     labs(
#         x="final observed prevalence",
#         y="growth advantage",
#         fill="total\nsequences"
#     ) +
#     theme(axis.line=element_blank())
# 
# plot_grid(p1, p2, p3, p4, labels="AUTO", nrow=2)
# ggsave("figs/supp-prev-dom-grid.pdf", width=8.6, height=6.2)
# 
# Figure SY: difference between total sequences of all three metrics--------------
# Test the difference for a range of r and prev settings, same as previous fig----
q0 <- 10^(-2:-4)
r <- seq(0.05, 0.20, length.out=25)
qmax <- seq(0.05, 0.95, length.out=25)

nopt_prev_dom_cube <- expand_grid(q0, r, qmax) |> 
    rowwise() |> 
    mutate(
        tmax=find_tmax(qmax, q0, r),
        nopt_r=nopt_growth_adv(tmax, q0, r),
        nopt_prev=nopt_prev(tmax, q0, r),
        nopt_dom=nopt_dom_time(tmax, q0, r),
    ) |> 
    ungroup() |> 
    mutate(hardest=fct_inorder(case_when(
        tmax == 0 ~ NA_character_,
        nopt_prev > nopt_dom & nopt_dom > nopt_r ~ "prevalence > dominance time > growth advantage",
        nopt_dom > nopt_prev & nopt_prev > nopt_r ~ "dominance time > prevalence > growth advantage",
        nopt_dom > nopt_r & nopt_r > nopt_prev ~ "dominance time > growth advantage > prevalence",
        .unmatched="error"
    )))

ggplot(nopt_prev_dom_cube, aes(qmax, r, fill=hardest, col=hardest)) +
    geom_tile() +
    facet_wrap(~q0, nrow=1, labeller=\(x) label_both(x, sep="=")) +
    scale_x_continuous(
        expand=expansion(), 
        breaks=c(0.05, 0.25, 0.5, 0.75, 0.95), labels=scales::label_percent()
    ) +
    scale_y_continuous(expand=expansion()) +
    scale_fill_manual(values=pal_discrete[c(7, 3, 5)], na.value=NA) +
    scale_color_manual(values=pal_discrete[c(7, 3, 5)], na.value=NA) +
    labs(x="observation threshold", y="growth advantage", fill=NULL, color=NULL) +
    theme(
        legend.position="bottom", legend.direction="vertical", legend.justification="center",
        panel.spacing=unit(5, "mm")
        # axis.text.x=element_text(size=rel(0.9))
    )

ggsave("figs/supp-diff-prev-dom-r.pdf", width=9.1, height=4.4)

# nopt_prev_dom_grid |>
#     mutate(hardest=case_when(
#         nopt_prev > nopt_dom & nopt_dom > nopt_r ~ "prevalence > dominance time > growth advantage",
#         nopt_dom > nopt_prev & nopt_prev >= nopt_r ~ "dominance time > prevalence > growth advantage",
#         nopt_dom > nopt_r & nopt_r > nopt_prev ~ "dominance time > growth advantage > prevalence",
#         # TODO can still say that prev > dom for 50% since u tested it.
#         # nopt_r > nopt_prev ~ "growth advantage",
#         # nopt_prev > nopt_r ~ "prevalence",
#         .unmatched="error"
#     )) |>
#     ggplot(aes(qmax, r, fill=fct_inorder(hardest), col=fct_inorder(hardest))) +
#     geom_tile() +
#     scale_x_continuous(expand=expansion()) +
#     scale_y_continuous(expand=expansion()) +
#     scale_fill_manual(values=pal_discrete[c(7, 3, 5)]) +
#     scale_color_manual(values=pal_discrete[c(7, 3, 5)]) +
#     labs(x="target prevalence", y="growth advantage", fill=NULL, color=NULL) +
#     theme(legend.position="bottom", legend.direction="vertical")
# 
# ggsave("figs/supp-diff-prev-dom-r.pdf", width=5, height=5.5)

nopt_diff_rq <- expand_grid(qmax, r) |> 
    rowwise() |> 
    mutate(
        tmax=find_tmax(qmax, q0, r),
        nopt_prev_per=nopt_g_single_param(tmax, q0, r, d_prev_single_param, error=qmax*0.15),
        nopt_r=nopt_single_param(tmax, q0, r, error=r*0.15),
        diff_tot=tmax*(nopt_prev_per-nopt_r)
    ) |> 
    ungroup() |> 
    mutate(
        diff_tot_scaled=ifelse(diff_tot >= 0, log(diff_tot, 1.5), diff_tot)
    )

ggplot(nopt_diff_rq, aes(qmax, r, fill=diff_tot_scaled)) +
    geom_raster(interpolate=TRUE) +
    scale_fill_gradient2(
        low=pal_discrete[1], high=pal_discrete[6],
        labels=~ifelse(. >= 0, floor(1.5^.), .)
        # transform="log", breaks=scales::breaks_log(3), labels=scales::label_comma()
    ) +
    scale_x_continuous(expand=expansion()) +
    scale_y_continuous(expand=expansion()) +
    labs(
        x="prevalence",
        y="growth advantage",
        fill="total\ndifference"
    )

ggsave("figs/nopt-diff-r-prev.pdf", width=4.1, height=3.2)

nopt_diff_rq |> 
    slice_min(r) |> 
    ggplot(aes(qmax, diff_tot, col=diff_tot_scaled)) +
    geom_line(linewidth=1.15) +
    scale_color_gradient2(
        low=pal_discrete[1], mid="gray90", high=pal_discrete[6],
        labels=~ifelse(. >= 0, floor(1.5^.), .)
        # transform="log", breaks=scales::breaks_log(3), labels=scales::label_comma()
    ) +
    labs(x="prevalence", y="total difference", col="total\ndifference") +
    theme_half_open() +
    theme(panel.grid.major=element_line(color="gray70", linetype="dashed"))

ggsave("figs/nopt-diff-r-prev-2.pdf", width=4.6, height=3.5)

# Scratch work--------------------------------------------------------------------

##trying to determine whether sample sizes for prev and dom consistently match
## around the 50% prevalence mark
r <- 0.3045
(q0 <- 1 / (exp(r*50) + 1))

# for dominance time, is similar for diff r but never exact
nopt_g_single_param(
    dom_time(q0, r, round=FALSE), q0, r, d_prev_single_param, error=0.5*0.15
)

tmp <- dom_time(q0, r, round=FALSE)-find_tmax(0.5-0.5*0.15, q0, r, round=FALSE)

nopt_g_single_param(
    dom_time(q0, r, round=FALSE), q0, r, d_dom_single_param, error=tmp
)

# other prevalence timings?
# not nearly as close for 10% - so appears an artifact of them crossing around
# 50%
nopt_g_single_param(
    find_tmax(0.1, q0, r, round=TRUE), q0, r, d_prev_single_param, error=0.1*0.15
)

tmp <- find_tmax(0.9, q0, r, round=FALSE)-find_tmax(0.9-0.9*0.15, q0, r, round=FALSE)

nopt_g_single_param(
    find_tmax(0.9, q0, r, round=TRUE), q0, r, 
    \(t, q0, r) d_tmax_single_param(0.9, t, q0, r), error=tmp
)
