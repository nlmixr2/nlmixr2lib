Plock_2014_ferumoxytol <- function() {
  description <- "Two-compartment population PK model with Michaelis-Menten elimination for IV ferumoxytol in healthy adults and adults with chronic kidney disease on haemodialysis (Plock 2014). The central volume V1 is an ODE state: it falls linearly during a haemodialysis session (VSLOPE), recovers linearly over the 3 h after the session, and its initial value rises with the intradialytic weight loss (WLO). With no dialysis session and zero weight loss the model reduces to the non-dialysing form."
  reference <- paste(
    "Plock N, Facius A, Lahu G, Wood N, Frigo T, Deveney A, Aceves P.",
    "Population Pharmacokinetic Meta-Analysis to Bridge Ferumoxytol Plasma",
    "Pharmacokinetics Across Populations. Clin Pharmacokinet. 2015;54(4):385-395.",
    "doi:10.1007/s40262-014-0203-9.",
    sep = " "
  )
  vignette <- "Plock_2014_ferumoxytol"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. Derived mechanically; verified = FALSE means it has
  # NOT been checked against the source paper.
  compartmentData <- list(
    central = list(analyte = "ferumoxytol", units = "mg", specimen = "plasma", verified = FALSE),
    peripheral1 = list(analyte = "ferumoxytol", units = "mg", specimen = "plasma", verified = FALSE),
    fluid_balance = list(
      analyte = "change in the ferumoxytol central volume V1 from its initial value",
      units = "L",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Plock 2014 Eq 1 linear centered relation on V1:",
        "V1 = V1_pop * (1 + (WT - 80) * 0.614 / 100).",
        "Reference value 80 kg is the cohort-pooled median (Table 3:",
        "median 79 kg in HV studies A and B, 83.9 kg in CKD study C;",
        "pooled n-weighted central tendency ~80 kg)."
      ),
      source_name = "WGT"
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "male (SEXF = 0)",
      notes = paste(
        "Plock 2014 Eq 2 fractional-change relation on V1 with female as the",
        "non-reference category: V1 = V1_pop * (1 + SEXF * -18.3 / 100).",
        "Source paper encoded SEX as 1 = male / 2 = female; here mapped to the",
        "canonical SEXF (1 = female, 0 = male)."
      ),
      source_name = "SEX"
    ),
    RRT_HEMODIAL_ACTIVE = list(
      description = "Haemodialysis-session-active indicator (time-varying per-session gate)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no haemodialysis session running; also 0 for every subject not on dialysis)",
      notes = paste(
        "Plock 2014 Eq. 5: 'slope = VSLOPE in subjects during haemodialysis'.",
        "While the gate is 1, V1 changes at vslope_hemodial = -0.198 L/h.",
        "In study C the session lasted 3 h (Section 3.1: 'the first 3 h",
        "correspond to the duration of haemodialysis'), giving the printed",
        "total volume loss of 0.59 L. The gate switches at data records",
        "(last observation carried forward), so supply a record at the",
        "start and at the end of every session."
      ),
      source_name = "haemodialysis (yes/no)"
    ),
    RRT_HEMODIAL_RECOVERY = list(
      description = "Post-haemodialysis volume-recovery window indicator (time-varying gate)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (outside the recovery window; also 0 for every subject not on dialysis)",
      notes = paste(
        "Plock 2014 Eq. 5: 'slope = -VSLOPEUP in subjects 3 h after",
        "haemodialysis'; Section 3.2: 'Volume was fixed to return to",
        "pre-dialysis values within 3 h after dialysis end'. Set to 1 for",
        "the 3 h that follow the end of each session and 0 otherwise",
        "(never 1 at the same time as RRT_HEMODIAL_ACTIVE). Supply a record",
        "at the end of the session and another 3 h later."
      ),
      source_name = "(time window; no data-set column named in the paper)"
    ),
    RRT_HEMODIAL_WEIGHT_LOSS = list(
      description = "Body weight lost during the haemodialysis session (pre- minus post-dialysis weight)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Plock 2014 Section 2.4.2: 'Body weight loss due to haemodialysis",
        "(WLO, obtained from pre- and post-dialysis weight assessment, zero",
        "for all non-haemodialysis subjects)'. Linear centred relation on",
        "the initial V1 (Methods Eq. 1), V1 x (1 + 7.22 / 100 x WLO),",
        "centred at 0 kg: the median over all 111 subjects is 0 because the",
        "91 healthy volunteers carry 0, and Section 3.5 attributes the ~11%",
        "lower initial concentration of dialysed versus non-dialysed CKD",
        "patients to this term. Study C: mean 2.8 kg, median 2.65 kg, range",
        "1.1-4.8 kg (Table 3). Hold it constant within a subject: it sets",
        "the initial value of V1."
      ),
      source_name = "WLO"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 111,
    n_studies = 3,
    age_range = "18-77 years (pooled across the three studies; study C [CKD] median 64 years)",
    age_median = "studies A and B (HV) medians 31 and 30 years; study C (CKD) median 64 years",
    weight_range = "46.5-115 kg (pooled across studies A, B, C; Table 3)",
    weight_median = "studies A and B (HV) medians both 79 kg; study C (CKD) median 83.9 kg",
    sex_female_pct = 45,
    race_ethnicity = c(White = 16, Black = 73, Hispanic = 9, Asian_Other = 2),
    disease_state = "Healthy volunteers (studies A and B) and adults with chronic kidney disease stage 5D on haemodialysis (study C). Used to bridge ferumoxytol PK from healthy and CKD-on-HD populations to the broader iron-deficiency-anaemia population.",
    dose_range = "Study A: ascending 1, 2, 4 mg/kg single IV (rates 30 mg/20 s, 30 mg/10 s, 30 mg/s; one cohort 60 mg/min). Study B: 2 x 510 mg IV (17 mL over 17 s) administered 24 h apart. Study C: 125 or 250 mg single IV over 5 min within 30 min after dialysis start.",
    regions = "United States.",
    notes = paste(
      "Pooled meta-analysis of three Phase I studies (Table 1). 91 HV PK",
      "subjects from studies A (n=33) and B (n=58) and 20 CKD-stage-5D-on-HD",
      "subjects from study C. 1,686 observations after pre-dose exclusion,",
      "29 below LLOQ. LLOQ 5.83, 6.0, and 11.16 ug/mL for studies A, B,",
      "and C respectively. Complete covariate information for all 111",
      "subjects. Haemodialysis-specific effects: a 3-h linear V1 decline",
      "during dialysis (VSLOPE = -0.198 L/h), a 3-h linear recovery after",
      "the session, and the intradialytic weight loss (WLO) on initial V1",
      "(7.22 % per kg); study C weight loss mean 2.8 kg (range 1.1-4.8)."
    )
  )

  paper_specific_parameters <- c("vslope_hemodial")

  ini({
    # Structural PK parameters (Plock 2014 Table 4 final model)
    lvmax <- log(16.5);    label("Michaelis-Menten Vmax (mg/h)")                                    # Table 4: Vmax = 16.5 mg/h (RSE 4.8%)
    lkm   <- log(96.7);    label("Michaelis-Menten Km (mg/L)")                                       # Table 4: Km = 96.7 mg/L (RSE 7.2%)
    lvc   <- log(2.78);    label("Initial central volume V1 at WT = 80 kg, male, no dialysis weight loss (L)") # Table 4: V1 = 2.78 L (RSE 3.3%)
    lq    <- log(0.0289);  label("Intercompartmental clearance Q (L/h)")                             # Table 4: Q  = 0.0289 L/h (RSE 8.6%)
    lvp   <- log(0.348);   label("Peripheral volume V2 (L)")                                         # Table 4: V2 = 0.348 L (RSE 11.5%)

    # Covariate effects on V1 (linear / fractional-change forms; Plock 2014 Methods Eqs 1-2)
    cov_wt_vc   <- 0.614;    label("WT effect on V1; linear centered at 80 kg (%/kg)")             # Table 4: WGT on V1 = 0.614 %/kg (RSE 24.9%)
    cov_sexf_vc <- -18.3;    label("SEXF effect on V1; reduction for females (%)")                      # Table 4: V1 change for females = -18.3% (RSE 16.7%)
    cov_rrt_hemodial_weight_loss_vc <- 7.22; label("Intradialytic weight-loss effect on initial V1; linear from 0 kg (%/kg)") # Table 4: WLO on V1 = 7.22 %/kg weight loss (RSE 23.4%)

    # Haemodialysis effect on V1 (Plock 2014 Eq. 5)
    vslope_hemodial <- -0.198; label("Rate of change of V1 during a haemodialysis session (L/h)")    # Table 4: VSLOPE = -0.198 L/h (RSE 7.8%)

    # IIV (Plock 2014 Table 4 final model; CV% on the variance scale per table footnote)
    # Internal log-normal variance: omega^2 = log(1 + CV^2)
    etalvmax ~ log(1 + 0.175^2)  # Table 4: BSV Vmax = 17.5 %CV
    etalvc   ~ 0.02783    # Table 4: BSV V1   = 16.8 %CV  -> log(1 + 0.168^2)
    etalvp   ~ log(1 + 0.527^2)  # Table 4: BSV V2   = 52.7 %CV

    # Residual error (combined; Plock 2014 Table 4)
    propSd <- 0.0785;      label("Proportional residual error (fraction)")                           # Table 4: 7.85 %CV
    addSd  <- 1.40;        label("Additive residual error (ug/mL)")                                  # Table 4: 1.40 ug/mL
  })

  model({
    # Reference body weight for the WT centering (matches cov_wt_vc above; see covariateData$WT$notes)
    wt_ref <- 80

    # Individual PK parameters. vc0 is the paper's V1, the initial value of
    # the central volume (Plock 2014 Eq. 5: 'A3 was initialized to correspond
    # to V1'), with the WLO term centred at 0 kg.
    vmax <- exp(lvmax + etalvmax)
    km   <- exp(lkm)
    vc0  <- exp(lvc + etalvc) *
              (1 + cov_wt_vc   / 100 * (WT - wt_ref)) *
              (1 + cov_sexf_vc / 100 * SEXF) *
              (1 + cov_rrt_hemodial_weight_loss_vc / 100 * RRT_HEMODIAL_WEIGHT_LOSS)
    q    <- exp(lq)
    vp   <- exp(lvp + etalvp)

    # Time-varying central volume (Plock 2014 Eq. 5): A3 = vc0 + fluid_balance,
    # dA3/dt = slope. slope = VSLOPE during a session, -VSLOPEUP during the
    # 3 h after it, 0 otherwise. VSLOPEUP is not estimated: it is fixed so
    # that V1 returns to its pre-dialysis value within the 3-h recovery
    # window, i.e. it gives back the volume lost over the paper's 3-h session.
    hemodial_session_h  <- 3
    hemodial_recovery_h <- 3
    vslopeup_hemodial <- vslope_hemodial * hemodial_session_h / hemodial_recovery_h
    fluid_balance(0) <- 0
    d/dt(fluid_balance) <- RRT_HEMODIAL_ACTIVE * vslope_hemodial -
                             RRT_HEMODIAL_RECOVERY * vslopeup_hemodial
    vc <- vc0 + fluid_balance

    # Two-compartment IV with saturable Michaelis-Menten elimination
    # (Plock 2014 Eqs. 3-4, with A3 = vc in place of a constant V1).
    Cc <- central / vc
    d/dt(central)     <- -q / vc * central + q / vp * peripheral1 -
                           vmax * Cc / (km + Cc)
    d/dt(peripheral1) <-  q / vc * central - q / vp * peripheral1

    Cc ~ add(addSd) + prop(propSd)
  })
}
