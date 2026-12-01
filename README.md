
<!-- README.md is generated from README.Rmd. Please edit that file. -->

# mostr <img src="man/figures/logo.png" align="right" width="150" alt="mostr logo: a hexagon with stacked state-probability bars" />

Markov Ordinal State Transition models.

Compute and plot state occupancy probabilities (SOPs) and contrasts from
first- and second-order Markov models of ordinal health-state
trajectories.

## Installation

Once mostr is on CRAN, install the released version with:

``` r
install.packages("mostr")
```

Or install the development version from GitHub with `pak`:

``` r
install.packages("pak")
pak::pak("scjohannes/mostr")
```

## SOP Workflow

This example simulates ordinal outcomes from a viral respiratory disease
trial, fits a proportional-odds Markov transition model with `mostm()`,
estimates marginal treatment-arm SOPs, adds uncertainty, and plots the
result.

``` r
library(mostr)
library(ggplot2)

set.seed(20260526)

trial <- sim_markov(
  "actt2",
  n_patients = 300,
  times = 1:28,
  treatment_prob = 0.5,
  treatment_effect = log(0.8),
  seed = 20260526
)

markov_data <- prepare_markov_data(trial, absorb = 8)

fit <- mostm(
  y ~ splines::ns(time, 4) + tx + yprev,
  data = markov_data,
  id_var = "id",
  absorb = "8"
)

sop <- avg_sops(
  fit,
  variables = list(tx = c(0, 1)),
  times = 1:28
) |> inferences(
  method = "delta"
)

# Probability of being at home without limitations (state 1) and of death
# (state 8) on day 28, by treatment
sop[sop$time == 28 & sop$state %in% c("1", "8"), ]
#>     time state tx   estimate  std.error   conf.low  conf.high
#> 28    28     1  0 0.62287510 0.02561445 0.57151835 0.67161322
#> 224   28     8  0 0.09456785 0.01893515 0.06341599 0.13875534
#> 252   28     1  1 0.74215082 0.02257228 0.69550627 0.78387045
#> 448   28     8  1 0.05503768 0.01328790 0.03409590 0.08767442

plot_sops(sop, facet_var = NULL, linetype_var = "tx") +
  labs(
    x = "Day",
    y = "State occupancy probability"
  )
```

<img src="man/figures/README-sop-workflow-1.png" alt="Line plot of the probability of each of the eight states on days 1 to 28, with a solid line for control, a dotted line for treatment and shaded 95% confidence bands. The probability of state 1, at home without limitations, rises from 0 to about 0.64 under control and 0.76 under treatment by day 28, while the hospital states decline." width="100%" />

`mostm()` fits the model with one of five engines: `engine = "mostr"` (the
default) uses mostr's built-in compiled proportional-odds engine,
`engine = "orm"` uses `rms::orm()`, `engine = "vglm"` uses `VGAM::vglm()`, for
example for partial proportional-odds models, `engine = "bmostr"` fits a
Bayesian model via `stanli` (with `s()` smooths, non-crossing `non_po = ~ ...`
terms, and hierarchical random effects), and `engine = "blrm"` fits a Bayesian
model with `rmsb::blrm()`. Both `engine = "mostr"` and `engine = "bmostr"` also
handle intermittent missing states, partial state ranges via `Ocens()`, and
unknown baseline starting states (`start_states`, `start_formula`) without
dropping incomplete visits; see
[Visits with Unobserved States](https://scjohannes.github.io/mostr/articles/missing-states.html).
The SOP and diagnostic functions need a model fitted with `mostm()`, which
stores the patient data they use; a model fitted directly with rms, VGAM, or
rmsb lacks these data.

## Learn More

Read the [package website](https://scjohannes.github.io/mostr/) for
tutorials and the function reference. `?mostr` lists the package’s
functions by what you want to do.

After installation, `vignette("mostr", package = "mostr")` opens the
get-started guide. The other articles are on the website:

- [State Occupancy Probabilities with Proportional-Odds Models](https://scjohannes.github.io/mostr/articles/full-po-sops.html)
- [Analytical Confidence Intervals for State Occupancy Probabilities](https://scjohannes.github.io/mostr/articles/analytical-confidence-intervals.html)
- [Partial Proportional-Odds SOPs with the vglm Engine](https://scjohannes.github.io/mostr/articles/partial-po-vglm-sops.html)
- [Second-Order SOPs with the orm Engine](https://scjohannes.github.io/mostr/articles/second-order-orm-sops.html)
- [Many Outcome Levels with a Previous-State Spline](https://scjohannes.github.io/mostr/articles/many-levels-previous-state-spline.html)
- [Time as a Factor with the orm Engine](https://scjohannes.github.io/mostr/articles/factor-time-orm-sops.html)
- [Visits with Unobserved States](https://scjohannes.github.io/mostr/articles/missing-states.html)
- [Bayesian Transition Models, Diagnostics, and Posterior Predictive Checks with the bmostr Engine](https://scjohannes.github.io/mostr/articles/bayesian-bmostr.html)
- [Bayesian SOPs with the blrm Engine](https://scjohannes.github.io/mostr/articles/bayesian-rmsb-sops.html)
- [MVN Simulation Versus Bootstrap with the orm Engine](https://scjohannes.github.io/mostr/articles/mvn-vs-bootstrap-orm-sops.html)
- [Fractional Weighted Bootstrap for SOPs](https://scjohannes.github.io/mostr/articles/fractional-weighted-bootstrap-sops.html)
- [Frequently asked questions](https://scjohannes.github.io/mostr/articles/faq.html)

## Methodological Foundations

The statistical methods behind `mostr` were developed by Frank Harrell
and colleagues. `mostr` wraps these methods in a workflow for fitting
models, computing estimates, adding uncertainty, and plotting. If you
use `mostr`, please consider citing the foundational paper:

> Rohde MD, French B, Stewart TG, Harrell FE Jr (2024). “Bayesian
> Transition Models for Ordinal Longitudinal Outcomes.” *Statistics in
> Medicine*, 43(18), 3539–3561.
> [doi:10.1002/sim.10133](https://doi.org/10.1002/sim.10133)

For a detailed introduction with worked case studies, see the chapter
[Semiparametric Ordinal Longitudinal
Models](https://hbiostat.org/rmsc/markov) in Frank Harrell’s *Regression
Modeling Strategies*.

## Inspiration

The design of `mostr` is heavily inspired by the philosophy and workflow
of the [`marginaleffects`](https://marginaleffects.com/) package: fit a
model first, then compute the quantities you care about from it.
Functions such as `avg_sops()`, `avg_state_time()`, and
`avg_comparisons()` average predictions over patients, `inferences()`
adds uncertainty in a separate step, and results are plain data frames
with `estimate`, `std.error`, `conf.low`, and `conf.high` columns. If
you use `mostr`, please also consider citing `marginaleffects`:

> Arel-Bundock V, Greifer N, Heiss A (2024). “How to Interpret
> Statistical Models Using marginaleffects for R and Python.” *Journal
> of Statistical Software*, 111(9), 1–32.
> [doi:10.18637/jss.v111.i09](https://doi.org/10.18637/jss.v111.i09)

## Data Provenance

The patients’ starting states, ages and SOFA scores and the model in
`sim_markov("violet")` come from `simlongord`, a simulated trial that
Frank Harrell based on the VIOLET trial ([Harrell,
2022](https://hbiostat.org/data/repo/simlongord)).

## Funding

This project has received funding from the European Union’s Horizon
Europe research and innovation program under grant agreement No
101156304.
