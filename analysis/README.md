# Analysis scripts (reference only, currently broken)

`kirkton_analysis.Rmd` and `verify.Rmd` were carried over from the old
`power_flux` repository as reference material. They are **not currently
runnable** against powerFlux's API: each mixes function/parameter names from
at least three different historical versions of the code in the same
document (e.g. a very old `get_ci_dist(SI_prefix =, t_max =, n =)` call
alongside later `get_omega_sd(..., mmnt_t_max =, n_samples_per_mmnt =)`
calls), none of which match `get_ci_omega`'s current signature.

They're kept here so the worked examples (a real-data power calculation for
the Kirkton field site, and a verification exercise) aren't lost, but they
need to be rewritten against the current `get_ci_omega`/`get_ci_flux` API
before they'll knit again. `kirkton_analysis.Rmd` also depends on raw chamber
data (`data-raw/kirkton/*.csv` in `power_flux`) that was not migrated here.

This folder is excluded from the built package via `.Rbuildignore`.
