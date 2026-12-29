Stevens_2009_acetaminophen_rat_intranasal <- function() {
  description <- paste(
    "Preclinical (rat). Intranasal arm of a two-compartment population PK model",
    "for acetaminophen (paracetamol) in freely-moving male Wistar rats, with a",
    "first-order nasal absorption depot feeding the central compartment and a",
    "brain effect compartment (the paper's term) sampled by intracerebral",
    "microdialysis and linked to plasma by a single intercompartmental",
    "clearance Q3 and volume V3 (Stevens 2009, Pharm Res). A 200 ug dose in",
    "20-40 uL saline was given as a 1-min intranasal infusion; plasma and brain",
    "extracellular-fluid concentrations were followed to 180 min. The",
    "intravenous arm of the same paper is the sibling model",
    "Stevens_2009_acetaminophen_rat_iv. Absolute bioavailability was about 95%",
    "(equal plasma AUCs after intranasal and intravenous dosing), so complete",
    "nasal absorption is assumed (no fitted F). NOTE: as for the IV arm, the",
    "brain is a non-depleting effect compartment and a single symmetric Q3",
    "forces the brain-to-plasma partition toward 1, overpredicting the absolute",
    "brain microdialysate of Fig. 3 by roughly 30-fold; encoded as printed, not",
    "tuned (operator-ratified verbatim extraction). See the vignette",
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
  dosing <- c("depot")

  compartmentData <- list(
    depot = list(analyte = "acetaminophen", units = "ug", specimen = "administration site", verified = TRUE),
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
      "moving. Chronically instrumented with a bespoke intranasal cannula",
      "(27-gauge tip through the nasal bone into the right nasal cavity), a",
      "CMA/12 intracerebral microdialysis probe in the olfactory bulb (brain",
      "extracellular-fluid sampling), a femoral-artery cannula for serial blood",
      "sampling and a femoral-vein cannula. Evans Blue confirmed intranasal",
      "dosing was confined to the targeted nasal cavity in 96% of animals.",
      "Study protocol approved by the Animal Ethics Committee of Leiden",
      "University (UDEC nr. 6023/6132)."
    ),
    dose_range = paste(
      "Single 200 ug acetaminophen dose in 20, 30 or 40 uL saline given as a",
      "1-min intranasal infusion by automated pump (start and duration",
      "corrected for the cannula internal volume so infusion started at",
      "t = 0 min). The exact number of animals contributing to the intranasal",
      "PK fit is not stated separately in the paper."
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
      "peripheral) plus a nasal absorption depot and a brain compartment was",
      "selected by likelihood-ratio test, goodness-of-fit and parameter",
      "precision. The brain compartment was estimated conditionally on the",
      "individual blood-model parameters; residual variability was a constant-",
      "coefficient-of-variation (proportional) model. Interindividual",
      "variability on V2 improved only the intranasal model and is retained",
      "here. The paper states that clearance-volume correlations were included",
      "for compartments 1 and 3 but reports no covariance values, so",
      "interindividual variability is encoded here as independent (diagonal);",
      "see the vignette Assumptions and deviations."
    )
  )

  ini({
    # ========================================================================
    # Stevens 2009 Table II, 'IN' rows. Population estimates (theta) with
    # their interindividual variance (eta^2) and intraindividual (residual)
    # variance (eps^2); the paper tabulates +/- the 95% CI half-width
    # (1.96 x SE), reproduced in the trailing comments. Amounts are in ug and
    # volumes in L, so concentrations are ug/L = ng/mL; clearances are L/h.
    # ========================================================================

    lka <- log(86.3)
    label("Nasal first-order absorption rate constant KA (1/h)") # Table II IN: KA = 86.3 +/- 19.4; the table header reads 'mg/h', a units misprint for a first-order rate constant (1/h)
    lcl <- log(0.89)
    label("Plasma clearance CL1 (L/h)") # Table II IN: CL1 = 0.89 +/- 0.11 L/h
    lvc <- log(0.17)
    label("Central volume of distribution V1 (L)") # Table II IN: V1 = 0.17 +/- 0.04 L
    lq <- log(0.40)
    label("Central-peripheral intercompartmental clearance CL2 (L/h)") # Table II IN: CL2 = 0.40 +/- 0.06 L/h
    lvp <- log(0.13)
    label("Peripheral volume of distribution V2 (L)") # Table II IN: V2 = 0.13 +/- 0.03 L
    lq_brain <- log(2.63)
    label("Central-brain intercompartmental clearance Q3 (L/h)") # Table II IN: Q3 = 2.63 +/- 1.96 L/h
    lv_brain <- log(0.886)
    label("Brain compartment volume V3 (L)") # Table II IN: V3 = 886 +/- 286 mL = 0.886 L

    # Interindividual variability (eta^2 rows, variance scale). CL1, V1, V2,
    # Q3 and V3 carried IIV in the IN model; CL2 and KA are shown as '-'.
    etalcl ~ 0.09 # Table II IN: eta^2 CL1 = 0.09 +/- 0.07 (variance)
    etalvc ~ 0.31 # Table II IN: eta^2 V1 = 0.31 +/- 0.21 (variance)
    etalvp ~ 0.16 # Table II IN: eta^2 V2 = 0.16 +/- 0.15 (variance)
    etalq_brain ~ 0.88 # Table II IN: eta^2 Q3 = 0.88 +/- 1.20 (variance)
    etalv_brain ~ 0.19 # Table II IN: eta^2 V3 = 0.19 +/- 0.22 (variance)

    # Residual error (eps^2 rows). Constant-coefficient-of-variation
    # (proportional) model; eps^2 is the variance, so the proportional SD is
    # sqrt(eps^2). Blood and brain carry separate values.
    propSd <- sqrt(0.02)
    label("Proportional residual SD on plasma Cc (fraction)") # Table II IN: eps^2 blood = 0.02 +/- 0.01 (CCV variance)
    propSd_Cbrain <- sqrt(0.06)
    label("Proportional residual SD on brain Cbrain (fraction)") # Table II IN: eps^2 brain = 0.06 +/- 0.04 (CCV variance)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    q_brain <- exp(lq_brain + etalq_brain)
    v_brain <- exp(lv_brain + etalv_brain)

    # Micro-constants from the clearance/volume parameterisation. The brain is
    # the paper's 'effect compartment': a NON-depleting link driven by the
    # plasma concentration (d/dt(brain) = k_central_brain*central -
    # k_brain_central*brain, k_central_brain = Q3/vc, k_brain_central =
    # Q3/v_brain). There is NO mirror term in central: the 2-compartment blood
    # model is the standalone fit and brain exchange does not alter plasma. A
    # single symmetric Q3 forces the brain-to-plasma partition toward 1, which
    # overpredicts the absolute microdialysate level by roughly 30-fold vs
    # Fig. 3; encoded as printed, not tuned. Absolute bioavailability was about
    # 95%; complete nasal absorption is assumed so the depot delivers the full
    # dose (no fitted F).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k_central_brain <- q_brain / vc
    k_brain_central <- q_brain / v_brain

    d/dt(depot) <- -ka * depot
    d/dt(central) <-
      ka * depot -
      kel * central -
      k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(brain) <- k_central_brain * central - k_brain_central * brain

    Cc <- central / vc
    Cbrain <- brain / v_brain

    Cc ~ prop(propSd)
    Cbrain ~ prop(propSd_Cbrain)
  })
}
