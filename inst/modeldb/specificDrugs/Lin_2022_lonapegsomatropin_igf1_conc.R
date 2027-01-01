Lin_2022_lonapegsomatropin_igf1_conc <- function() {
  description <- paste(
    "Eighth-degree Taylor-series polynomial linear mixed-effects",
    "pharmacodynamic prediction model for steady-state weekly serum",
    "insulin-like growth factor 1 (IGF-1) concentration ratio",
    "IGF-1(d) / average_IGF-1 = exp(Delta(d)) as a function of time d",
    "(0 to 7 days) since the last once-weekly subcutaneous",
    "lonapegsomatropin dose in treatment-naive children with growth hormone",
    "deficiency (Lin 2022, Equation B, Table 2, Supplementary Tables 2 and",
    "3). Algebraic steady-state prediction model (no dose events, no PK",
    "compartments, no covariates): fitted by REML in SAS PROC MIXED on",
    "natural-log-transformed IGF-1 concentrations (Delta(d) = log(IGF-1(d))",
    "- log(average_IGF-1)) across 49,896 hourly IGF-1 samples from 297 full",
    "7-day weekly profiles simulated from an underlying population",
    "nonlinear mixed-effects PD model for 105 lonapegsomatropin-treated",
    "children in Phase 3 trial CT-301 (heiGHt), then back-transformed via",
    "exp(Delta(d)) to the ratio scale. Valid for 0 <= t <= 7 days after",
    "dosing at steady state; to predict weekly average IGF-1 concentration",
    "from a single sample at time t, divide the measured concentration by",
    "the model output igf1 = exp(delta_log_igf1). Typical-value model:",
    "subject random-effect variance and pooled REML residual variance were",
    "not reported (time-specific half-day log-scale residual standard",
    "deviations 0.033 to 0.165 are reported in Supplementary Table 3).",
    "Companion file: Lin_2022_lonapegsomatropin_igf1_sds (SDS scale).",
    sep = " "
  )
  reference <- paste(
    "Lin Z, Shu AD, Bach M, Miller BS, Rogol AD.",
    "Average IGF-1 Prediction for Once-Weekly Lonapegsomatropin in Children",
    "With Growth Hormone Deficiency.",
    "J Endocr Soc. 2022;6(1):bvab168.",
    "doi:10.1210/jendso/bvab168.",
    "Supplementary Data (Supplementary Table 2 REML Taylor-series",
    "coefficients and Supplementary Table 3 log-scale predictions):",
    "Figshare, doi:10.6084/m9.figshare.14838465.v4.",
    sep = " "
  )
  vignette <- "Lin_2022_lonapegsomatropin"
  paper_specific_parameters <- c(
    "poly_c0",
    "poly_c1",
    "poly_c2",
    "poly_c3",
    "poly_c4",
    "poly_c5",
    "poly_c6",
    "poly_c7",
    "poly_c8"
  )

  units <- list(
    time = "day",
    dosing = "n/a (no dose events)",
    concentration = "ratio (steady-state IGF-1 concentration at time t divided by weekly average IGF-1 concentration; unitless)"
  )

  population <- list(
    species = "human",
    n_subjects = 105L,
    n_studies = 2L,
    n_observations = "49,896 simulated hourly IGF-1 samples from 297 full 7-day steady-state profiles (Weeks 13, 26, 39, and 52) across all 105 lonapegsomatropin-treated children in CT-301 (119 of 416 profiles with dosing intervals <7 days excluded)",
    disease_state = "Treatment-naive pre-pubertal children with growth hormone deficiency (GHD); a small number started pubertal transition during the trials",
    dose_range = "0.14 to 0.30 mg hGH/kg/week SC once weekly (CT-004: 0.14, 0.21, or 0.30 mg hGH/kg/week for 26 weeks; CT-301: 52 weeks; dose was not a significant covariate in the underlying popPD model)",
    notes = paste(
      "Underlying population nonlinear mixed-effects PD model developed on",
      "CT-004 (Phase 2, N = 53, once-weekly ACP-001 vs daily somatropin,",
      "rich sampling at Weeks 1 and 13) and CT-301 (Phase 3 heiGHt trial,",
      "N = 161 total, N = 105 lonapegsomatropin, N = 11 intensive-sampling",
      "subset at Week 13, sparse sampling at Weeks 1, 5, 13, 26, 39, and",
      "52). Baseline age, weight, sex, and race were not tabulated in Lin",
      "2022 (see Chatelain 2017 and Thornton 2021). IGF-1 concentration was",
      "natural-log transformed for Equation (B) and back-transformed via",
      "exp(Delta(d)) to yield the ratio IGF-1(d) / average_IGF-1 (Table 2)."
    )
  )

  ini({
    # Lin 2022 Supplementary Data (doi:10.6084/m9.figshare.14838465.v4),
    # Supplementary Table 2: REML estimates of Equation (B)
    # Delta(d) = c0 + sum_{i=1}^8 c_i * (d/7)^i + error for log(IGF-1).
    poly_c0 <- -0.4760; label("Taylor-series degree-0 intercept c0 for log IGF-1 concentration difference (unitless)") # Supplementary Table 2 'c0' = -0.4760
    poly_c1 <- 8.8801; label("Taylor-series degree-1 coefficient c1 on (t/7) for log IGF-1 concentration difference (unitless)") # Supplementary Table 2 'c1' = 8.8801
    poly_c2 <- -48.1067; label("Taylor-series degree-2 coefficient c2 on (t/7)^2 for log IGF-1 concentration difference (unitless)") # Supplementary Table 2 'c2' = -48.1067
    poly_c3 <- 132.6671; label("Taylor-series degree-3 coefficient c3 on (t/7)^3 for log IGF-1 concentration difference (unitless)") # Supplementary Table 2 'c3' = 132.6671
    poly_c4 <- -153.3648; label("Taylor-series degree-4 coefficient c4 on (t/7)^4 for log IGF-1 concentration difference (unitless)") # Supplementary Table 2 'c4' = -153.3648
    poly_c5 <- -67.4784; label("Taylor-series degree-5 coefficient c5 on (t/7)^5 for log IGF-1 concentration difference (unitless)") # Supplementary Table 2 'c5' = -67.4784
    poly_c6 <- 344.7960; label("Taylor-series degree-6 coefficient c6 on (t/7)^6 for log IGF-1 concentration difference (unitless)") # Supplementary Table 2 'c6' = 344.7960
    poly_c7 <- -309.9243; label("Taylor-series degree-7 coefficient c7 on (t/7)^7 for log IGF-1 concentration difference (unitless)") # Supplementary Table 2 'c7' = -309.9243
    poly_c8 <- 92.5236; label("Taylor-series degree-8 coefficient c8 on (t/7)^8 for log IGF-1 concentration difference (unitless)") # Supplementary Table 2 'c8' = 92.5236

    # Subject random-effect variance and pooled REML residual variance of
    # Equation (B) were not reported; time-specific half-day log-scale
    # RSDs (0.033 to 0.165) appear in Supplementary Table 3.
    expSd <- fixed(0); label("Log-scale residual SD on IGF-1 concentration ratio; not reported in source (unitless)") # not reported in source; half-day log-scale RSDs in Supplementary Table 3
  })

  model({
    # Normalized time since last weekly dose at steady state (valid for 0 <= t <= 7 days)
    t_weeks <- t / 7
    # Equation (B), k = 8: Delta(d) = log(IGF-1(d)) - log(average_IGF-1)
    delta_log_igf1 <- poly_c0 +
      poly_c1 * t_weeks +
      poly_c2 * t_weeks^2 +
      poly_c3 * t_weeks^3 +
      poly_c4 * t_weeks^4 +
      poly_c5 * t_weeks^5 +
      poly_c6 * t_weeks^6 +
      poly_c7 * t_weeks^7 +
      poly_c8 * t_weeks^8
    # Back-transform to concentration ratio IGF-1(t) / average_IGF-1 (Methods Equation A; Table 2)
    igf1 <- exp(delta_log_igf1)
    igf1 ~ lnorm(expSd)
  })
}
