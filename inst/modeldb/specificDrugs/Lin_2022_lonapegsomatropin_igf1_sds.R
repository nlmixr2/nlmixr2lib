Lin_2022_lonapegsomatropin_igf1_sds <- function() {
  description <- paste(
    "Eighth-degree Taylor-series polynomial linear mixed-effects",
    "pharmacodynamic prediction model for steady-state weekly serum",
    "insulin-like growth factor 1 (IGF-1) standard deviation score (SDS)",
    "difference Delta(d) = IGF-1_SDS(d) - average_IGF-1_SDS as a function of",
    "time d (0 to 7 days) since the last once-weekly subcutaneous",
    "lonapegsomatropin dose in treatment-naive children with growth hormone",
    "deficiency (Lin 2022, Equation B, Table 1, Supplementary Table 1).",
    "Algebraic steady-state prediction model (no dose events, no PK",
    "compartments, no covariates): fitted by REML in SAS PROC MIXED to",
    "49,896 hourly IGF-1 samples across 297 full 7-day weekly profiles",
    "simulated from an underlying population nonlinear mixed-effects PD",
    "model for 105 lonapegsomatropin-treated children in Phase 3 trial",
    "CT-301 (heiGHt). Valid for 0 <= t <= 7 days after dosing at steady",
    "state; to predict weekly average IGF-1 SDS from a single sample at",
    "time t, subtract the model output igf1 = Delta(t) from the measured",
    "IGF-1 SDS. Typical-value model: subject random-effect variance and",
    "pooled REML residual variance were not reported (time-specific half-day",
    "residual standard deviations 0.08 to 0.35 are reported in Table 1).",
    "Companion file: Lin_2022_lonapegsomatropin_igf1_conc (concentration",
    "ratio scale).",
    sep = " "
  )
  reference <- paste(
    "Lin Z, Shu AD, Bach M, Miller BS, Rogol AD.",
    "Average IGF-1 Prediction for Once-Weekly Lonapegsomatropin in Children",
    "With Growth Hormone Deficiency.",
    "J Endocr Soc. 2022;6(1):bvab168.",
    "doi:10.1210/jendso/bvab168.",
    "Supplementary Data (Supplementary Table 1 REML Taylor-series",
    "coefficients): Figshare, doi:10.6084/m9.figshare.14838465.v4.",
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
    concentration = "SDS (difference between steady-state IGF-1 SDS at time t and weekly average IGF-1 SDS)"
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
      "2022 (see Chatelain 2017 and Thornton 2021). IGF-1 SDS was converted",
      "from serum concentration using age- and sex-specific reference",
      "intervals (Bidlingmaier 2014). Average IGF-1 SDS in CT-301",
      "lonapegsomatropin arm rose from 0.312 at Week 13 to 0.717 at Week 52."
    )
  )

  ini({
    # Lin 2022 Supplementary Data (doi:10.6084/m9.figshare.14838465.v4),
    # Supplementary Table 1: REML estimates of Equation (B)
    # Delta(d) = c0 + sum_{i=1}^8 c_i * (d/7)^i + error for IGF-1 SDS.
    poly_c0 <- -1.2241; label("Taylor-series degree-0 intercept c0 for IGF-1 SDS difference (unitless)") # Supplementary Table 1 'c0' = -1.2241
    poly_c1 <- 20.9803; label("Taylor-series degree-1 coefficient c1 on (t/7) for IGF-1 SDS difference (unitless)") # Supplementary Table 1 'c1' = 20.9803
    poly_c2 <- -85.5204; label("Taylor-series degree-2 coefficient c2 on (t/7)^2 for IGF-1 SDS difference (unitless)") # Supplementary Table 1 'c2' = -85.5204
    poly_c3 <- 91.7979; label("Taylor-series degree-3 coefficient c3 on (t/7)^3 for IGF-1 SDS difference (unitless)") # Supplementary Table 1 'c3' = 91.7979
    poly_c4 <- 446.0307; label("Taylor-series degree-4 coefficient c4 on (t/7)^4 for IGF-1 SDS difference (unitless)") # Supplementary Table 1 'c4' = 446.0307
    poly_c5 <- -1798.9889; label("Taylor-series degree-5 coefficient c5 on (t/7)^5 for IGF-1 SDS difference (unitless)") # Supplementary Table 1 'c5' = -1798.9889
    poly_c6 <- 2690.3947; label("Taylor-series degree-6 coefficient c6 on (t/7)^6 for IGF-1 SDS difference (unitless)") # Supplementary Table 1 'c6' = 2690.3947
    poly_c7 <- -1860.2012; label("Taylor-series degree-7 coefficient c7 on (t/7)^7 for IGF-1 SDS difference (unitless)") # Supplementary Table 1 'c7' = -1860.2012
    poly_c8 <- 495.5019; label("Taylor-series degree-8 coefficient c8 on (t/7)^8 for IGF-1 SDS difference (unitless)") # Supplementary Table 1 'c8' = 495.5019

    # Subject random-effect variance and pooled REML residual variance of
    # Equation (B) were not reported; time-specific half-day RSDs (0.08 to
    # 0.35 SDS) appear in Table 1.
    addSd <- fixed(0); label("Additive residual SD on IGF-1 SDS difference; not reported in source (unitless)") # not reported in source; half-day RSDs in Table 1
  })

  model({
    # Normalized time since last weekly dose at steady state (valid for 0 <= t <= 7 days)
    t_weeks <- t / 7
    # Equation (B), k = 8: Delta(d) = IGF-1_SDS(d) - average_IGF-1_SDS
    igf1 <- poly_c0 +
      poly_c1 * t_weeks +
      poly_c2 * t_weeks^2 +
      poly_c3 * t_weeks^3 +
      poly_c4 * t_weeks^4 +
      poly_c5 * t_weeks^5 +
      poly_c6 * t_weeks^6 +
      poly_c7 * t_weeks^7 +
      poly_c8 * t_weeks^8
    igf1 ~ add(addSd)
  })
}
