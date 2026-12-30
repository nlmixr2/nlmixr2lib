Yin_2017_QX314_bupivacaine_sensory_rat <- function() {
  description <- paste0(
    "Preclinical (rat, Sprague-Dawley). Weighted modification exposure-response ",
    "model for the duration of effective SENSORY sciatic nerve blockade produced ",
    "by a peri-sciatic co-injection of the quaternary lidocaine derivative QX-314 ",
    "and bupivacaine (Yin 2017). The model is static: there is no PK layer, no ODE ",
    "and no time dimension. The two applied injectate concentrations enter as the ",
    "covariates CONC_QX314_MM and CONC_BUPIVACAINE_MM (mmol/L); each is divided by ",
    "the mean applied concentration over the fitted combinations to form a ",
    "standardized concentration (X1 for QX-314, X2 for bupivacaine), and the block ",
    "duration (h) follows the saturable weighted modification form Eobs = ",
    "(Emax/gamma) * P / (X50 + P) + eta + eps, where P = B1*X1 + B2*X2 + B12*X1*X2 ",
    "is a weight-index polynomial. A higher weight index marks the main active ",
    "component: B1 (QX-314) dominates while B2 (bupivacaine) is small/negative, and ",
    "B12 > 0 indicates synergism (bupivacaine promotes cellular entry of QX-314). ",
    "The full model (Formula 1) also allowed quadratic self-terms B3*X1^2 + ",
    "B4*X2^2, but these were screened by objective-function value and NOT retained ",
    "in the final models (Table 2 reports only B1, B2, B12, Emax/gamma and X50), so ",
    "they are omitted here. Emax and the flatness gamma were not separately ",
    "identifiable and are reported and encoded as the single lumped parameter ",
    "Emax/gamma. Fitted by the nonlinear mixed-effect method in DAS 4.0. The ",
    "companion motor-block fit is Yin_2017_QX314_bupivacaine_motor_rat."
  )
  reference <- paste0(
    "Yin Q, Zhang J, Yang X, Deng Y, Zhang Y, Jiang J, Zhang W, Wang J, Zhang J, ",
    "Luo A. The quaternary lidocaine derivative QX-314 in combination with ",
    "bupivacaine for long-lasting nerve block: Efficacy, toxicity, and the optimal ",
    "formulation in rats. PLoS One. 2017 Mar 23;12(3):e0174421. ",
    "doi:10.1371/journal.pone.0174421. PMCID PMC5363931."
  )
  vignette <- "Yin_2017_QX314_bupivacaine"

  units <- list(
    time = "n/a (static exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; applied injectate concentrations enter as covariates)",
    concentration = "CONC_QX314_MM and CONC_BUPIVACAINE_MM in mmol/L; effect is the sensory block duration in h"
  )

  covariateData <- list(
    CONC_QX314_MM = list(
      description = paste0(
        "Applied peri-sciatic injectate concentration of QX-314 (mmol/L), the main ",
        "active ingredient of the combination."
      ),
      units = "mM",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Yin 2017 Methods, Drug preparation: QX-314 concentrations used in ",
        "combination were 5, 10, 15, 20, 25, 35 and 45 mmol/L (0.2-1.5% w/v). ",
        "Enters as the standardized concentration X1 = CONC_QX314_MM / 20.728, ",
        "where 20.728 mmol/L is the mean applied QX-314 concentration over the 103 ",
        "fitted combination records of the S1 original data. Set to 0 for a ",
        "bupivacaine-only or saline presentation."
      ),
      source_name = "QX-314 concentration (Yin 2017 Methods, Drug preparation; Table 1 column 'QX-314, mmol/L')"
    ),
    CONC_BUPIVACAINE_MM = list(
      description = paste0(
        "Applied peri-sciatic injectate concentration of bupivacaine (mmol/L), the ",
        "synergist of the combination."
      ),
      units = "mM",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Yin 2017 Methods, Drug preparation: bupivacaine concentrations used were ",
        "1, 3, 5, 10 and 15 mmol/L (0.03-0.5% w/v). Enters as the standardized ",
        "concentration X2 = CONC_BUPIVACAINE_MM / 8.874, where 8.874 mmol/L is the ",
        "mean applied bupivacaine concentration over the 103 fitted combination ",
        "records of the S1 original data. Set to 0 for a QX-314-only or saline ",
        "presentation."
      ),
      source_name = "Bupi concentration (Yin 2017 Methods, Drug preparation; Table 1 column 'Bupi, mmol/L')"
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 103L,
    n_studies = 1L,
    n_observations = "103 rats across 13 QX-314 + bupivacaine combinations fitted (6-10 per combination; Table 1)",
    age_range = "3-6 months",
    weight_range = "250-367 g (mean 274 +/- 46 g)",
    sex_female_pct = 0,
    disease_state = paste0(
      "Healthy male Sprague-Dawley rats; peri-sciatic nerve block under isoflurane ",
      "anaesthesia (0.2 mL test solution injected at the ischium). Sensory block ",
      "assessed by paw withdrawal latency on a 56 C hot plate (baseline 1.9 +/- ",
      "0.2 s, cut-off 12 s); effective sensory block = latency > 7 s, the midpoint ",
      "between cut-off and baseline."
    ),
    dose_range = paste0(
      "13 QX-314 + bupivacaine combinations (Q5B5, Q10B10, Q15B3, Q15B10, Q15B15, ",
      "Q20B5, Q20B10, Q20B15, Q25B5, Q25B10, Q25B15, Q35B1, Q45B10); QX-314 5-45 ",
      "mmol/L, bupivacaine 1-15 mmol/L. 0.5% (15 mmol/L) bupivacaine alone and ",
      "saline served as controls but were NOT in the model fit."
    ),
    regions = "China (West China Hospital, Sichuan University, Chengdu)",
    notes = paste0(
      "Durations are the mean of 6-10 rats per combination (Table 1). The weighted ",
      "modification model (Zheng et al.) is fitted to the combination data only; ",
      "the bupivacaine-alone and saline controls are excluded because at zero ",
      "QX-314 the standardized form cannot represent them. The optimal formulation ",
      "balancing duration against local tissue safety was 0.9% (25 mmol/L) QX-314 ",
      "with 0.5% (15 mmol/L) bupivacaine (Q25B15), predicted 10.1 h of sensory ",
      "block."
    )
  )

  paper_specific_parameters <- c(
    "dur_re"
  )

  ini({
    # ==================================================================
    # Yin 2017 Table 2, 'Sensory block' columns. The weight indices are
    # dimensionless and can be negative, so they are on the natural
    # (not log) scale. The lumped amplitude Emax/gamma (Emax and the
    # flatness gamma were not separately identifiable) maps to the bare
    # canonical `emax`, and the half-saturation constant X50 to `ec50`.
    # ==================================================================
    weight_index_qx314 <- 0.874
    label("Weight index of QX-314 (main active ingredient), sensory block (unitless)") # Yin 2017 Table 2 B1 = 0.874 (SD 0.410)

    weight_index_bupivacaine <- -0.260
    label("Weight index of bupivacaine (synergist), sensory block (unitless)") # Yin 2017 Table 2 B2 = -0.260 (SD 0.124)

    weight_index_qx314_bupivacaine <- 0.187
    label("Weight index of the QX-314 x bupivacaine interaction (>0 = synergism), sensory block (unitless)") # Yin 2017 Table 2 B12 = 0.187 (SD 0.171)

    emax <- 40.910
    label("Lumped Emax/gamma: the saturable amplitude of the effect surface, sensory block (h)") # Yin 2017 Table 2 Emax/gamma = 40.910 (SD 2.748)

    ec50 <- 3.004
    label("Half-saturation constant X50 on the composite weight-index scale, sensory block (unitless)") # Yin 2017 Table 2 X50 = 3.004 (SD 1.417)

    # Between-group random intercept, additive on the effect. The typical
    # value is fixed at 0 (the random effect is mean-zero); its variance is
    # the eta below.
    dur_re <- fixed(0)
    label("Between-group random-intercept population mean, held at 0 (h)") # mean-zero additive random effect; Yin 2017 model form Eobs = structural + eta + eps

    # Table 2 reports eta = 1.777 (SD 0.545), 'Covariate between groups';
    # interpreted as the between-group random-effect SD (h), so the variance
    # is 1.777^2.
    etadur_re ~ 3.157729

    addSd <- 1.984
    label("Additive residual SD on sensory block duration (h)") # Yin 2017 Table 2 epsilon = 1.984 (SD 0.187), 'Residual error', interpreted as the residual SD (h)
  })

  model({
    # Design-defined standardization constants: the mean applied molar
    # concentration of each drug over the 103 fitted combination records of
    # the S1 original data (Yin 2017 Methods: 'standardized concentration =
    # concentration applied / mean of all concentrations used').
    qx_mean <- 20.728
    bupi_mean <- 8.874

    x1 <- CONC_QX314_MM / qx_mean
    x2 <- CONC_BUPIVACAINE_MM / bupi_mean

    # Weight-index composite effective concentration W. The quadratic
    # self-terms B3*X1^2 + B4*X2^2 of Formula 1 were screened by OFV but not
    # retained in the final model (Table 2 lists only B1, B2, B12), so they
    # are omitted.
    w <- weight_index_qx314 * x1 +
      weight_index_bupivacaine * x2 +
      weight_index_qx314_bupivacaine * x1 * x2

    # Weighted modification (saturable) model of effective sensory block
    # duration (h), with an additive between-group random intercept. `effect`
    # carries the block duration (hours).
    effect <- emax * w / (ec50 + w) + dur_re + etadur_re
    effect ~ add(addSd)
  })
}
