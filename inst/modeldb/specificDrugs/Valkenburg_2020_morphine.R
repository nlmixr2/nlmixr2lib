Valkenburg_2020_morphine <- function() {
  description <- paste(
    "Sequential population PK/PD logistic model of the probability of",
    "oversedation (COMFORT-B score below 11) in children aged 3-36 months",
    "after cardiac surgery receiving intravenous morphine (Valkenburg 2020).",
    "The logit of oversedation is a baseline with between-subject",
    "variability, a lower risk during mechanical ventilation, a step-like",
    "sigmoid Emax term in plasma morphine concentration (Hill coefficient",
    "fixed at 100, EC50 46.3 ng/mL) and an exponentially declining effect",
    "of time since the morphine loading dose (half-life about 85 min). The",
    "morphine, M3G and M6G PK model of modellib('Valkenburg_2016_morphine'),",
    "developed in the same cohort, is carried forward unchanged to supply",
    "the morphine concentration."
  )
  reference <- paste(
    "Valkenburg AJ, Goulooze SC, Ng CY, Breatnach CV, Tibboel D, van Dijk M,",
    "Knibbe CAJ, Krekels EHJ. Exploring the Relationship Between Morphine",
    "Concentration and Oversedation in Children After Cardiac Surgery.",
    "J Clin Pharmacol. 2020;60(9):1231-1236. doi:10.1002/jcph.1620.",
    "PK layer: Valkenburg AJ, Calvier EAM, van Dijk M, et al. Pediatr Crit",
    "Care Med. 2016;17(10):930-938. doi:10.1097/PCC.0000000000000904; see",
    "modellib('Valkenburg_2016_morphine').",
    sep = " "
  )
  vignette <- "Valkenburg_2020_morphine"
  units <- list(
    time = "min",
    dosing = "ug",
    concentration = "ng/mL (morphine); prob_oversedation is a probability (0-1)"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Used only by the morphine PK layer (Valkenburg 2016), centred on 6.13 kg. Not a covariate on oversedation: tested and not retained (Results).",
      source_name = "BW"
    ),
    MECH_VENT = list(
      description = "Invasive mechanical ventilation at the time of the COMFORT-B observation (1 = ventilated, 0 = extubated)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not ventilated)",
      notes = paste(
        "TIME-VARYING: re-evaluated at every observation. The control stream",
        "derives it from the extubation flag, VENT = 1 - EXT. Lowers the",
        "logit of oversedation by 1.46; 81% of the COMFORT-B observations",
        "were made during mechanical ventilation (Results)."
      ),
      source_name = "EXT (extubated; MECH_VENT = 1 - EXT)"
    ),
    T_FIRSTDOSE = list(
      description = "Time since the morphine loading dose",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The loading dose (100 ug/kg after coming off cardiopulmonary",
        "bypass) is the first morphine dose: preoperative morphine was an",
        "exclusion criterion. The control stream carries it in minutes",
        "(DIFF_TIME, 'time since morphine loading dose in minutes');",
        "model() multiplies the canonical hours by 60. Equals time / 60 when",
        "the loading dose is at time 0."
      ),
      source_name = "DIFF_TIME (minutes)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "months",
      type = "continuous",
      notes = "Tested on the between-subject variability of the oversedation risk and not retained (P > .01; Results)."
    ),
    SEXF = list(
      description = "Sex",
      units = "(binary)",
      type = "binary",
      notes = "Tested and not retained (P > .01; Results)."
    ),
    TRISOMY21 = list(
      description = "Down syndrome (trisomy 21) indicator",
      units = "(binary)",
      type = "binary",
      notes = "20 of 35 children (57%) had trisomy 21; tested and not retained (P > .01; Results)."
    ),
    CMIDAZOLAM = list(
      description = "Midazolam plasma concentration from an unpublished midazolam PK model in the same cohort",
      units = "ng/mL",
      type = "continuous",
      notes = "Tested as a predictor and not retained (Results; Discussion). The control stream still carries the midazolam PK compartments, but they do not enter the oversedation logit."
    )
  )

  compartmentData <- list(
    central = list(analyte = "morphine", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "morphine", units = "ug", specimen = "not applicable", verified = TRUE),
    central_m3g = list(
      analyte = "morphine-3-glucuronide",
      units = "ug (morphine-mass equivalents)",
      specimen = "plasma",
      verified = TRUE
    ),
    central_m6g = list(
      analyte = "morphine-6-glucuronide",
      units = "ug (morphine-mass equivalents)",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 35L,
    n_studies = 1L,
    n_observations = "565 COMFORT-B observations, median 14 per child (range 6-39); 74 (13%) below 11 (Results, Clinical Data)",
    age_range = "3-31 months (median 6 months)",
    weight_range = "3.6-12.9 kg (median 6.1 kg)",
    disease_state = paste(
      "Congenital heart disease repaired with cardiopulmonary bypass: 1",
      "atrial septal defect, 9 ventricular septal defect, 16",
      "atrioventricular septal defect and 9 tetralogy of Fallot; 20 (57%)",
      "with trisomy 21."
    ),
    dose_range = paste(
      "IV morphine 100 ug/kg loading dose after cardiopulmonary bypass, then",
      "40 ug/kg/h titrated to COMFORT-B and NRS scores with 20-40 ug/kg",
      "rescue boluses; median cumulative dose 1090 ug/kg (range 424-4740).",
      "Midazolam was added in 26 children (74%)."
    ),
    regions = "Ireland (Our Lady's Children's Hospital, Dublin)",
    notes = paste(
      "Same cohort as Valkenburg 2016. COMFORT-B observations were collected",
      "over a median 37 h (range 12.4-114 h) after the loading dose, 81% of",
      "them during mechanical ventilation; morphine concentrations at the",
      "observations ranged from 3.9 to 254 ng/mL (median 28.7)."
    )
  )

  paper_specific_parameters <- c("logitoversed")

  ini({
    # ---------------------------------------------------------------------
    # Morphine PK layer, identical to modellib('Valkenburg_2016_morphine')
    # without its residual errors (Valkenburg 2016 Table 4). The
    # oversedation model was fit sequentially on each child's individual
    # PK parameters read from the data set (Supplement 2 control stream,
    # $PK 'Gets individual PK parameter estimates based on previous
    # population PK analyses by Valkenburg et al'), so these values were
    # not re-estimated. They are reproduced so the model is self-contained.
    # ---------------------------------------------------------------------
    lvc <- log(4.97); label("Morphine central volume of distribution V1 (L)") # Valkenburg 2016 Table 4 'V1, L' = 4.97
    lvp <- log(89.4); label("Morphine peripheral volume of distribution V2 (L)") # Valkenburg 2016 Table 4 = 89.4 L
    lq <- log(0.067); label("Morphine intercompartmental clearance Q (L/min)") # Valkenburg 2016 Table 4 = 0.067 L/min
    lcl_form_m3g <- log(0.049); label("Morphine to M3G formation clearance CL1 for a 6.13 kg child (L/min)") # Valkenburg 2016 Table 4 'CL1 6.13kg' = 0.049 L/min
    lcl_form_m6g <- log(0.0051); label("Morphine to M6G formation clearance CL2 for a 6.13 kg child (L/min)") # Valkenburg 2016 Table 4 'CL2 6.13kg' = 0.0051 L/min
    cov_wt_cl_form <- 0.85; label("Body-weight exponent shared by the M3G and M6G formation clearances, EXF (unitless)") # Valkenburg 2016 Table 4 'EXF' = 0.85
    lcl_m3g <- log(0.0086); label("M3G elimination clearance CL3 for a 6.13 kg child (L/min)") # Valkenburg 2016 Table 4 'CL3 6.13kg' = 0.0086 L/min
    lcl_m6g <- log(0.0053); label("M6G elimination clearance CL4 for a 6.13 kg child (L/min)") # Valkenburg 2016 Table 4 'CL4 6.13kg' = 0.0053 L/min
    cov_wt_cl_metab <- 1.25; label("Body-weight exponent shared by the M3G and M6G elimination clearances, EXE (unitless)") # Valkenburg 2016 Table 4 'EXE' = 1.25
    lvc_m3g <- fixed(log(11.8 / 70)); label("M3G volume of distribution per kg body weight (L/kg)") # Valkenburg 2016 Methods 11.8 L/70 kg; Table 4 0.17 L/kg
    lvc_m6g <- fixed(log(16.6 / 70)); label("M6G volume of distribution per kg body weight (L/kg)") # Valkenburg 2016 Methods 16.6 L/70 kg; Table 4 0.24 L/kg

    etalvc ~ 0.576 # Valkenburg 2016 Table 4 IIV 'V1' = 0.576 (variance)
    etalcl_form_m3g ~ 0.228 # Valkenburg 2016 Table 4 IIV 'CL1' = 0.228 (variance)
    etalcl_m3g ~ 0.282 # Valkenburg 2016 Table 4 IIV 'CL3' = 0.282 (variance)

    # ---------------------------------------------------------------------
    # Oversedation (COMFORT-B < 11), Valkenburg 2020 Table 1 and the
    # Supplement 2 $ERROR block:
    #   LGPOS = BASE + TEFFECT0 * EXP(-TSLOPE * T2)
    #           + EMAX * Cmor^HILL / (EC50^HILL + Cmor^HILL) + VEFFECT * VENT
    #   POS = EXP(LGPOS) / (1 + EXP(LGPOS))
    # with BASE = THETA(1) + ETA(1). Table 1 prints the slope as -0.0082
    # inside exp(Slope * time); the control stream writes the same term as
    # exp(-TSLOPE * T2) with a positive TSLOPE, which is the form used here.
    # ---------------------------------------------------------------------
    logitoversed <- -2.11; label("Baseline logit of the probability of oversedation, not ventilated (unitless)") # Table 1 'Baseline logit probability (Base)' = -2.11 (RSE 12%); baseline probability 10.8%
    cov_mech_vent_logitoversed <- -1.46; label("Shift in the oversedation logit during mechanical ventilation (unitless)") # Table 1 'Mechanical ventilation effect (Effectvent)' = -1.46 (RSE 27%)
    lemax <- log(1.59); label("Maximum morphine effect on the oversedation logit, Emax (unitless)") # Table 1 'Morphine Emax' = 1.59 (RSE 27%)
    lec50 <- log(46.3); label("Morphine concentration at half the maximum effect, EC50 (ng/mL)") # Table 1 'Morphine EC50 [ng/mL]' = 46.3 (RSE 3%)
    lhill <- fixed(log(100)); label("Hill coefficient of the morphine effect, set to give a step function (unitless)") # Table 1 'Morphine Hill coefficient (n)' = 100; Supplement 2 $THETA (100) FIX
    cov_t_firstdose_logitoversed <- 8.9; label("Effect of time after the loading dose on the oversedation logit at t = 0, Effectt0 (unitless)") # Table 1 'Time effect at t = 0 min (Effectt0)' = 8.9 (RSE 27%)
    lkdecay <- log(0.0082); label("Rate constant of the exponential decline of the time effect, Slopetime (1/min)") # Table 1 'Slopetime [min-1]' = -0.0082 (RSE 23%), sign carried by exp(-kdecay * t); half-life log(2)/0.0082 = 85 min (Results)

    etalogitoversed ~ 1.15 # Table 1 IIV 'Baseline logit probability (omega2)' = 1.15 (RSE 62%), additive on the logit; Results 'coefficient of variation of 147%'
  })

  model({
    wt_ratio <- WT / 6.13

    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    q <- exp(lq)
    cl_form_m3g <- exp(lcl_form_m3g + etalcl_form_m3g) * wt_ratio^cov_wt_cl_form
    cl_form_m6g <- exp(lcl_form_m6g) * wt_ratio^cov_wt_cl_form
    cl_m3g <- exp(lcl_m3g + etalcl_m3g) * wt_ratio^cov_wt_cl_metab
    cl_m6g <- exp(lcl_m6g) * wt_ratio^cov_wt_cl_metab
    vc_m3g <- exp(lvc_m3g) * WT
    vc_m6g <- exp(lvc_m6g) * WT

    d/dt(central) <- -(cl_form_m3g + cl_form_m6g) * central / vc -
      q * central / vc + q * peripheral1 / vp
    d/dt(peripheral1) <- q * central / vc - q * peripheral1 / vp
    d/dt(central_m3g) <- cl_form_m3g * central / vc - cl_m3g * central_m3g / vc_m3g
    d/dt(central_m6g) <- cl_form_m6g * central / vc - cl_m6g * central_m6g / vc_m6g

    # Plasma morphine concentration, ug/L = ng/mL (control stream
    # Cmor2 = A(1)/V1).
    Cc <- central / vc

    emax <- exp(lemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)
    kdecay <- exp(lkdecay)

    # Cc^n / (EC50^n + Cc^n) written as 1 / (1 + (EC50 / Cc)^n) so that the
    # Hill coefficient of 100 cannot overflow at high concentrations.
    emax_morphine <- 0
    if (Cc > 0) {
      emax_morphine <- emax / (1 + (ec50 / Cc)^hill)
    }

    t_min <- T_FIRSTDOSE * 60
    logit_oversedation <- logitoversed + etalogitoversed +
      cov_mech_vent_logitoversed * MECH_VENT +
      emax_morphine +
      cov_t_firstdose_logitoversed * exp(-kdecay * t_min)

    prob_oversedation <- expit(logit_oversedation)
    p0_oversedation <- 1 - prob_oversedation

    # Binary endpoint: simulated category 1 is no oversedation (DV 0,
    # COMFORT-B >= 11) and category 2 is oversedation (DV 1, COMFORT-B < 11).
    oversedation ~ c(p0_oversedation)
  })
}
