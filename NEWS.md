# survSampleSize 0.1.0

* Initial release.
* `run_app()` launches an interactive Shiny application for survival-endpoint
  sample size and power calculation.
* Implements the Lu (2021) weighted log-rank method (via `lrstat`) and the
  Freedman (1982) method (via `powerSurvEpi`), with survival-curve and
  event-prediction visualisations and a method comparison.
