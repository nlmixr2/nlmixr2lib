Stevens_2009_acetaminophen_rat_iv <- function() {
  description <- paste(
    "Preclinical (rat). Intravenous arm of a two-compartment population PK",
    "model for acetaminophen (paracetamol) in freely-moving male Wistar rats,",
    "with a brain effect compartment (the paper's term) sampled by",
    "intracerebral microdialysis and linked to plasma by a single",
    "intercompartmental clearance Q3 and volume V3 (Stevens 2009, Pharm Res).",
    "A 200 ug dose was given as a 30-s intravenous infusion; plasma and brain",
    "extracellular-fluid concentrations were followed to 180 min. The",
    "intranasal arm of the same paper, which adds a nasal absorption depot, is",
    "the sibling model Stevens_2009_acetaminophen_rat_intranasal. NOTE: the",
    "brain is a non-depleting effect compartment (it does not alter plasma),",
    "and a single symmetric Q3 forces the brain-to-plasma partition toward 1.",
    "As printed, this overpredicts the absolute brain microdialysate",
    "concentration of Fig. 3 by roughly 30-fold; the paper reports no asymmetric",
    "efflux/partition or recovery factor to lower it, and none was invented",
    "(operator-ratified verbatim extraction). The brain equilibration TIMING",
    "(the paper's actual conclusion) is reproduced; see the vignette",
    "Assumptions and deviations."
  )
  reference <- paste(
    "Stevens J, Suidgeest E, van der Graaf PH, Danhof M, de Lange ECM.",
    "A new minimal-stress freely-moving rat model for preclinical studies on",
    "intranasal administration of CNS drugs. Pharm Res. 2009;26(8):1911-1917.",
    "doi:10.1007/s11095-009-9907-1.",
    sep = " "
  )
  vignette <- "Stevens_2009_acetaminophen_rat"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")
  dosing <- c("central")

  compartmentData <- list(
    central = list(analyte = "acetaminophen", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "acetaminophen", units = "ug", specimen = "plasma", verified = TRUE),
    brain = list(analyte = "acetaminophen", units = "ug", specimen = "brain ISF", verified = TRUE)
  )

  population <- list(
    species = "rat (male Wistar WU)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "adult",
    weight_range = "245 +/- 18 g (mean +/- SD across all instrumented rats)",
    sex_female_pct = 0,
    disease_state = paste(
      "Healthy adult male Wistar WU rats (Charles River, The Netherlands),",
      "245 +/- 18 g, housed individually after surgery and studied freely",
      "moving. Chronically instrumented with a CMA/12 intracerebral",
      "microdialysis probe in the olfactory bulb (brain extracellular-fluid",
      "sampling), a femoral-artery cannula for serial blood sampling and a",
      "femoral-vein cannula for drug administration. Study protocol approved by",
      "the Animal Ethics Committee of Leiden University (UDEC nr. 6023/6132)."
    ),
    dose_range = paste(
      "Single 200 ug acetaminophen dose in 250 uL saline given as a 30-s",
      "intravenous infusion by automated pump (control arm of the acetaminophen",
      "study). The exact number of animals contributing to the intravenous PK",
      "fit is not stated separately in the paper."
    ),
    sampling = paste(
      "Arterial blood (200 uL) at t = 0 (blank), 5, 10, 20, 35, 60, 90, 120,",
      "150 and 180 min. Brain microdialysate collected at 10-min intervals from",
      "t = -1 h to +1 h and at 20-min intervals to +3 h (2 uL/min perfusion).",
      "Acetaminophen quantified by HPLC with electrochemical detection; brain",
      "microdialysate AUCs reported in the paper are corrected for 40% in-vitro",
      "probe recovery."
    ),
    regions = "Leiden University, The Netherlands",
    notes = paste(
      "Estimation: NONMEM 6.2 (PsN). A 2-compartment blood model (central +",
      "peripheral) plus a brain compartment was selected by likelihood-ratio",
      "test, goodness-of-fit and parameter precision. The brain compartment was",
      "estimated conditionally on the individual blood-model parameters.",
      "Residual (intraindividual) variability was a constant-coefficient-of-",
      "variation (proportional) model. The paper states that clearance-volume",
      "correlations were included for compartments 1 and 3 but reports no",
      "covariance values, so interindividual variability is encoded here as",
      "independent (diagonal); see the vignette Assumptions and deviations."
    )
  )

  ini({
    # ========================================================================
    # Stevens 2009 Table II, 'IV' rows. Population estimates (theta) with
    # their interindividual variance (eta^2) and intraindividual (residual)
    # variance (eps^2); the paper tabulates +/- the 95% CI half-width
    # (1.96 x SE), reproduced in the trailing comments. Amounts are in ug and
    # volumes in L, so concentrations are ug/L = ng/mL; clearances are L/h.
    # ========================================================================

    lcl <- log(0.86)
    label("Plasma clearance CL1 (L/h)") # Table II IV: CL1 = 0.86 +/- 0.12 L/h
    lvc <- log(0.19)
    label("Central volume of distribution V1 (L)") # Table II IV: V1 = 0.19 +/- 0.05 L
    lq <- log(0.27)
    label("Central-peripheral intercompartmental clearance CL2 (L/h)") # Table II IV: CL2 = 0.27 +/- 0.21 L/h
    lvp <- log(0.07)
    label("Peripheral volume of distribution V2 (L)") # Table II IV: V2 = 0.07 +/- 0.02 L (marked * as differing between the IV and IN studies)
    lq_brain <- log(8.32)
    label("Central-brain intercompartmental clearance Q3 (L/h)") # Table II IV: Q3 = 8.32 +/- 5.3 L/h
    lv_brain <- log(1.05)
    label("Brain compartment volume V3 (L)") # Table II IV: V3 = 1050 +/- 300 mL = 1.05 L

    # Interindividual variability (eta^2 rows, variance scale). Only CL1, V1,
    # Q3 and V3 carried IIV in the IV model; CL2 and V2 are shown as '-'.
    etalcl ~ 0.03 # Table II IV: eta^2 CL1 = 0.03 +/- 0.03 (variance)
    etalvc ~ 0.07 # Table II IV: eta^2 V1 = 0.07 +/- 0.06 (variance)
    etalq_brain ~ 0.62 # Table II IV: eta^2 Q3 = 0.62 +/- 0.53 (variance)
    etalv_brain ~ 0.16 # Table II IV: eta^2 V3 = 0.16 +/- 0.12 (variance)

    # Residual error (eps^2 rows). The paper used a constant coefficient of
    # variation (proportional) model; eps^2 is the variance, so the
    # proportional SD is sqrt(eps^2). Blood and brain carry separate values.
    propSd <- sqrt(0.01)
    label("Proportional residual SD on plasma Cc (fraction)") # Table II IV: eps^2 blood = 0.01 +/- 0.005 (CCV variance)
    propSd_Cbrain <- sqrt(0.05)
    label("Proportional residual SD on brain Cbrain (fraction)") # Table II IV: eps^2 brain = 0.05 +/- 0.02 (CCV variance)
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    q_brain <- exp(lq_brain + etalq_brain)
    v_brain <- exp(lv_brain + etalv_brain)

    # Micro-constants from the clearance/volume parameterisation. The brain is
    # the paper's 'effect compartment': a NON-depleting link driven by the
    # plasma concentration (influx q_brain*Cc, efflux q_brain*Cbrain, i.e.
    # d/dt(brain) = k_central_brain*central - k_brain_central*brain with
    # k_central_brain = Q3/vc and k_brain_central = Q3/v_brain). There is NO
    # mirror term in central: the 2-compartment blood model is the standalone
    # fit and the brain was estimated conditionally on it, so brain exchange
    # does not alter plasma. A single symmetric Q3 forces the brain-to-plasma
    # partition toward 1, which overpredicts the absolute microdialysate level
    # by roughly 30-fold vs Fig. 3; encoded as printed, not tuned (see the
    # vignette Assumptions and deviations).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k_central_brain <- q_brain / vc
    k_brain_central <- q_brain / v_brain

    d/dt(central) <-
      -kel * central -
      k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(brain) <- k_central_brain * central - k_brain_central * brain

    Cc <- central / vc
    Cbrain <- brain / v_brain

    Cc ~ prop(propSd)
    Cbrain ~ prop(propSd_Cbrain)
  })
}
