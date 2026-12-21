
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
estimates marginal treatment-arm SOPs with default confidence intervals,
and plots the result.

``` r
library(mostr)
library(rms)
library(ggplot2)

set.seed(20260526)

trial <- sim_markov(
  "actt2",
  n = 300,
  times = 1:28,
  treatment_prob = 0.5,
  treatment_effect = log(0.8),
  seed = 20260526
)

markov_data <- prepare_markov_data(trial, absorb = 8)

fit <- mostm(
  y ~ rms::rcs(time, 4) + tx + yprev,
  data = markov_data,
  id_var = "id",
  absorb = "8",
  opt_method = "LM",
  scale = TRUE,
  maxit = 100
)

sop <- avg_sops(
  fit,
  variables = list(tx = c(0, 1)),
  times = 1:28,
  seed = 20260526
)

# Probability of being at home without limitations (state 1) and of death
# (state 8) on day 28, by treatment
sop[sop$time == 28 & sop$state %in% c("1", "8"), ]
#>     time state tx   estimate  std.error   conf.low  conf.high
#> 28    28     1  0 0.64231790 0.02402409 0.59130773 0.68648594
#> 224   28     8  0 0.09382714 0.01796500 0.06348834 0.13342505
#> 252   28     1  1 0.76158837 0.01977902 0.71944766 0.79712132
#> 448   28     8  1 0.05384246 0.01236531 0.03409203 0.08270084

plot_sops(sop, facet_var = NULL, linetype_var = "tx") +
  labs(
    x = "Day",
    y = "State occupancy probability"
  )
```

<img src="man/figures/README-sop-workflow-1.png" alt="Line plot of the probability of each of the eight states on days 1 to 28, with a solid line for control, a dotted line for treatment and shaded 95% confidence bands. The probability of state 1, at home without limitations, rises from 0 to about 0.64 under control and 0.76 under treatment by day 28, while the hospital states decline." width="100%" />

`mostm()` fits the model with one of three engines: `engine = "orm"`
(the default) uses `rms::orm()`, `engine = "vglm"` uses `VGAM::vglm()`,
and `engine = "borm"` fits a Bayesian model with `rmsb::borm()`. All
three engines support partial proportional-odds models (`yde` and
`ytrans` for `"orm"` and `"borm"`; `parallel` and `constraints` for
`"vglm"`). `mostm()` returns a `mostm` object supporting standard
`coef()`, `vcov(fit, type = c("robust", "model"))`, `summary()`,
`print()`, `logLik()`, and `formula()` methods. The SOP and diagnostic
functions need a model fitted with `mostm()`, which stores the
participant data they use; a model fitted directly with rms, VGAM, or
rmsb lacks these data. By default (`ci = TRUE`), all six prediction and
comparison functions (`sops()`, `avg_sops()`, `state_time()`,
`avg_state_time()`, `comparisons()`, and `avg_comparisons()`) compute
95% confidence intervals via quasi-Monte Carlo multivariate-normal
simulation (`4,096` draws by default). On averaged results (`avg_*()`),
these default intervals measure **conditional variance** (uncertainty in
the estimated coefficients while treating the participants’ starting
states and covariates as given). Pass `ci = FALSE` for fast point
estimates only (recommended for large per-participant tables when
intervals are not needed, or before piping into `inferences()`), and
pipe into `inferences(method = "delta")` — which defaults to
**unconditional variance** on averages, also accounting for which
participants were sampled and their role in estimating the coefficients
— or into `inferences(method = "bootstrap")` or
`inferences(method = "fwb")`.

## Learn More

Read the [package website](https://scjohannes.github.io/mostr/) for
tutorials and the function reference. `?mostr` lists the package’s
functions by what you want to do.

After installation, `vignette("mostr", package = "mostr")` opens the
get-started guide. The other articles are on the website:

- [State Occupancy Probabilities with Proportional-Odds
  Models](https://scjohannes.github.io/mostr/articles/full-po-sops.html)
- [Analytical Confidence Intervals for State Occupancy
  Probabilities](https://scjohannes.github.io/mostr/articles/analytical-confidence-intervals.html)
- [Partial Proportional-Odds SOPs with the orm
  Engine](https://scjohannes.github.io/mostr/articles/partial-po-orm-sops.html)
- [Partial Proportional-Odds SOPs with the vglm
  Engine](https://scjohannes.github.io/mostr/articles/partial-po-vglm-sops.html)
- [Second-Order SOPs with the orm
  Engine](https://scjohannes.github.io/mostr/articles/second-order-orm-sops.html)
- [Many Outcome Levels with a Previous-State
  Spline](https://scjohannes.github.io/mostr/articles/many-levels-previous-state-spline.html)
- [Time as a Factor with the orm
  Engine](https://scjohannes.github.io/mostr/articles/factor-time-orm-sops.html)
- [Bayesian SOPs with the borm
  Engine](https://scjohannes.github.io/mostr/articles/bayesian-rmsb-sops.html)
- [MVN Simulation Versus Bootstrap with the orm
  Engine](https://scjohannes.github.io/mostr/articles/mvn-vs-bootstrap-orm-sops.html)
- [Fractional Weighted Bootstrap for
  SOPs](https://scjohannes.github.io/mostr/articles/fractional-weighted-bootstrap-sops.html)
- [Frequently asked
  questions](https://scjohannes.github.io/mostr/articles/faq.html)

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
`avg_comparisons()` average predictions over participants and return
plain data frames with `estimate`, `std.error`, `conf.low`, and
`conf.high` columns by default, while `inferences()` switches to
analytical or bootstrap uncertainty when needed. If you use `mostr`,
please also consider citing `marginaleffects`:

> Arel-Bundock V, Greifer N, Heiss A (2024). “How to Interpret
> Statistical Models Using marginaleffects for R and Python.” *Journal
> of Statistical Software*, 111(9), 1–32.
> [doi:10.18637/jss.v111.i09](https://doi.org/10.18637/jss.v111.i09)

## Data Provenance

The participants’ starting states, ages and SOFA scores and the model in
`sim_markov("violet")` come from `simlongord`, a simulated trial that
Frank Harrell based on the VIOLET trial ([Harrell,
2022](https://hbiostat.org/data/repo/simlongord)).

## Funding

This project has received funding from the European Union’s Horizon
Europe research and innovation program under grant agreement No
101156304.
