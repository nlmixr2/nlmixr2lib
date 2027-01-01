Tosca_2024_givinostat <- function() {
  description <- paste(
    "Joint population PK/PD model of givinostat in adults with polycythemia",
    "vera (Tosca 2024): two-compartment oral PK with first-order absorption,",
    "absorption lag and a body-weight power effect on apparent clearance,",
    "driving three parallel Friberg chains for platelets, white blood cells",
    "and hematocrit (proliferating pool, three transit compartments and a",
    "circulating pool each; linear givinostat inhibition of proliferation),",
    "with a 30-minute first-order phlebotomy loss on the hematocrit pool and",
    "a logistic model of the probability that a phlebotomy is performed at a",
    "given hematocrit."
  )
  reference <- paste(
    "Tosca EM, De Carlo A, Bartolucci R, Fiorentini F, Di Tollo S,",
    "Caserini M, Rocchetti M, Bettica P, Magni P. In silico trial for the assessment of givinostat",
    "dose adjustment rules based on the management of key hematological",
    "parameters in polycythemia vera patients. CPT Pharmacometrics Syst",
    "Pharmacol. 2024;13(3):359-373. doi:10.1002/psp4.13087",
    "(PMID 38327117; PMCID PMC10941510)."
  )
  vignette <- "Tosca_2024_givinostat"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = paste(
      "mg/L givinostat (Cc); PLT and WBC in 10^9/L; hematocrit (hct) as a",
      "unitless volume FRACTION, 0-1 (the source reports per cent);",
      "prob_phlebotomy is a probability, 0-1"
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect (WT / 70)^0.402 on apparent clearance (Table S2.1 'Cov",
        "Weight' = 0.402). The source names the effect but prints neither",
        "its functional form nor its reference weight; the power form and",
        "the 70 kg reference are the maintainers' reading (see the vignette",
        "Assumptions and deviations). Phase Ib/II body weight was",
        "summarised as normal with mean 76.6 kg and SD 16 kg (Methods,",
        "Virtual PV patient generator)."
      ),
      source_name = "WT"
    ),
    PHLEBOTOMY_ACTIVE = list(
      description = "Phlebotomy-active indicator (time-varying per-procedure gate)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no phlebotomy in progress)",
      notes = paste(
        "WITHIN-SUBJECT TIME-VARYING gate, 1 only during the 30 minutes of a",
        "phlebotomy and 0 otherwise. Switches on the extra first-order loss",
        "from the circulating hematocrit pool, reproducing the Material S3",
        "$DES term '- VOLUMELOSS*FLEBO_FLAG*A(15)'. The procedure length is",
        "carried by the event table, not by this column: set it to 1 for",
        "exactly 0.5 h so that the total reduction is the source's 10%.",
        "When a procedure falls where every state is at rest (no drug on",
        "board), pass hmax (for example hmax = 1) to rxSolve(): LSODA",
        "otherwise steps over the 30-minute window."
      ),
      source_name = "FLEBO_FLAG"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened on the PD parameters by correlation with the random effects (Material S2, Covariate analysis); not retained."
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened on Slope_HCT and Circ0_HCT (Material S2, Covariate",
        "analysis). The sex effect on Slope_HCT lowered the objective",
        "function but its 95% CI [-2.6, 1.93] included zero, so all",
        "covariates were dropped from the final PD model."
      )
    )
  )

  compartmentData <- list(
    depot = list(analyte = "givinostat", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "givinostat", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "givinostat", units = "mg", specimen = "tissue", verified = TRUE),
    prol_plt = list(analyte = "platelet precursors", units = "10^9/L", specimen = "tissue", verified = TRUE),
    transit1_plt = list(
      analyte = "maturing platelet precursors",
      units = "10^9/L",
      specimen = "tissue",
      verified = TRUE
    ),
    transit2_plt = list(
      analyte = "maturing platelet precursors",
      units = "10^9/L",
      specimen = "tissue",
      verified = TRUE
    ),
    transit3_plt = list(
      analyte = "maturing platelet precursors",
      units = "10^9/L",
      specimen = "tissue",
      verified = TRUE
    ),
    circ_plt = list(analyte = "platelets", units = "10^9/L", specimen = "whole blood", verified = TRUE),
    prol_wbc = list(analyte = "white blood cell precursors", units = "10^9/L", specimen = "tissue", verified = TRUE),
    transit1_wbc = list(
      analyte = "maturing white blood cell precursors",
      units = "10^9/L",
      specimen = "tissue",
      verified = TRUE
    ),
    transit2_wbc = list(
      analyte = "maturing white blood cell precursors",
      units = "10^9/L",
      specimen = "tissue",
      verified = TRUE
    ),
    transit3_wbc = list(
      analyte = "maturing white blood cell precursors",
      units = "10^9/L",
      specimen = "tissue",
      verified = TRUE
    ),
    circ_wbc = list(analyte = "white blood cells", units = "10^9/L", specimen = "whole blood", verified = TRUE),
    prol_hct = list(
      analyte = "erythroid precursors (hematocrit equivalent)",
      units = "fraction",
      specimen = "tissue",
      verified = TRUE
    ),
    transit1_hct = list(
      analyte = "maturing erythroid precursors (hematocrit equivalent)",
      units = "fraction",
      specimen = "tissue",
      verified = TRUE
    ),
    transit2_hct = list(
      analyte = "maturing erythroid precursors (hematocrit equivalent)",
      units = "fraction",
      specimen = "tissue",
      verified = TRUE
    ),
    transit3_hct = list(
      analyte = "maturing erythroid precursors (hematocrit equivalent)",
      units = "fraction",
      specimen = "tissue",
      verified = TRUE
    ),
    hct = list(analyte = "hematocrit", units = "fraction", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 46L,
    n_studies = 1L,
    weight_range = "Normal distribution with mean 76.6 kg and SD 16 kg (Methods, Virtual PV patient generator)",
    disease_state = "Adults with JAK2V617F-positive polycythemia vera in the phase Ib/II givinostat study NCT01761968",
    dose_range = paste(
      "Oral givinostat 100, 150 or 200 mg/day for 24 weeks (13, 3 and 30",
      "patients at the three starting doses, Material S1); dose reduction",
      "for safety and escalation up to 200 mg/day for efficacy were allowed.",
      "The planned phase III regimen splits the daily dose twice daily",
      "(100 mg/day = 50 mg b.i.d.)."
    ),
    notes = paste(
      "Givinostat plasma concentration, platelets, white blood cells and",
      "hematocrit of 46 patients (Methods, Clinical data). Phlebotomy was",
      "allowed when hematocrit >= 45%; 148 hematocrit observations >= 45%",
      "were retained for the phlebotomy model, 30 of them followed by a",
      "phlebotomy (Material S1). The PK model was developed separately on",
      "internal data; its population and individual estimates are printed",
      "in Tables S2.1 and S2.2 and were held fixed during the PD fit.",
      "NONMEM 7.3, FOCEI. Age and sex distributions are not reported."
    )
  )

  ini({
    # ---- Givinostat PK, Material S2 Table S2.1 (population PK model) ----
    lka <- log(0.233); label("Absorption rate constant KA (1/h)") # Table S2.1 'KA' = 0.233 (unit printed '1/L', read as 1/h)
    lcl <- log(181); label("Apparent clearance CL/F at 70 kg (L/h)") # Table S2.1 'CL/F' = 181 L/h
    lvc <- log(171); label("Apparent central volume V2/F (L)") # Table S2.1 'V2/F' = 171 L
    lq <- log(33.3); label("Apparent inter-compartmental clearance Q/F (L/h)") # Table S2.1 'Q/F' = 33.3 L/h
    lvp <- log(491); label("Apparent peripheral volume V3/F (L)") # Table S2.1 'V3/F' = 491 L
    ltlag <- log(0.221); label("Absorption lag time ALAG (h)") # Table S2.1 'ALAG' = 0.221 h
    cov_wt_cl <- 0.402; label("Power exponent of (WT / 70) on CL/F (unitless)") # Table S2.1 'Cov Weight' = 0.402

    # ---- PD typical values, Table 1 ----
    lmtt_plt <- log(297); label("Platelet mean transit time MTT_PLT (h)") # Table 1 'MTT' PLT = 297 h (RSE 8.96%)
    lcirc0_plt <- log(670); label("Steady-state circulating platelets Circ0_PLT (10^9/L)") # Table 1 'Circ0' PLT = 670 (RSE 5.66%)
    lpow_feedback_plt <- log(0.142); label("Platelet feedback exponent gamma_PLT (unitless)") # Table 1 'gamma' PLT = 0.142 (RSE 15.3%)
    lslope_plt <- log(3.74); label("Linear givinostat effect on platelet proliferation Slope_PLT (L/mg)") # Table 1 'Slope' PLT = 3.74 (printed 'L/ng'; L/mg per Material S3 CP = A(17)/Vc)

    lmtt_wbc <- log(319); label("White blood cell mean transit time MTT_WBC (h)") # Table 1 'MTT' WBC = 319 h (RSE 12.48%)
    lcirc0_wbc <- log(15); label("Steady-state circulating white blood cells Circ0_WBC (10^9/L)") # Table 1 'Circ0' WBC = 15 (RSE 5.45%)
    lpow_feedback_wbc <- log(0.097); label("White blood cell feedback exponent gamma_WBC (unitless)") # Table 1 'gamma' WBC = 0.097 (RSE 19.1%)
    lslope_wbc <- log(1.94); label("Linear givinostat effect on white blood cell proliferation Slope_WBC (L/mg)") # Table 1 'Slope' WBC = 1.94 (printed 'L/ng'; see Slope_PLT)

    lmtt_hct <- log(610); label("Hematocrit mean transit time MTT_HCT (h)") # Table 1 'MTT' HCT = 610 h (RSE 16.7%)
    lcirc0_hct <- log(0.461); label("Steady-state hematocrit Circ0_HCT (fraction)") # Table 1 'Circ0' HCT = 46.1% (RSE 1.76%), carried as the fraction 0.461
    lpow_feedback_hct <- log(0.21); label("Hematocrit feedback exponent gamma_HCT (unitless)") # Table 1 'gamma' HCT = 0.21 (RSE 28.5%)
    lslope_hct <- log(0.313); label("Linear givinostat effect on erythroid proliferation Slope_HCT (L/mg)") # Table 1 'Slope' HCT = 0.313 (printed 'L/ng'; see Slope_PLT)

    # ---- Phlebotomy, Methods and Material S2 ----
    lkout_phlebotomy <- fixed(log(-log(0.9) / 0.5)); label("First-order hematocrit loss rate while a phlebotomy is in progress (1/h)") # Methods: 'lasting 30 min and with a total reduction of 10%'; exp(-k * 0.5) = 0.9
    logit_ref <- -29.957; label("Intercept b0 of the logistic phlebotomy-probability model (unitless)") # Results, Probabilistic model: b0 = -29.957 (SE 5.951)
    cov_hct_logit <- 0.601; label("Slope b1 of the logistic phlebotomy-probability model per percentage point of hematocrit (1/%)") # Results, Probabilistic model: b1 = 0.601 (SE 0.124)

    # ---- PK IIV, Table S2.1 (variances; no covariances printed) ----
    etalka ~ 0.058 # Table S2.1 'KA' omega = 0.058
    etalcl ~ 0.083 # Table S2.1 'CL/F' omega = 0.083
    etalvc ~ 0.490 # Table S2.1 'V2/F' omega = 0.490
    etalvp ~ 0.070 # Table S2.1 'V3/F' omega = 0.070

    # ---- PD IIV, Table 1 (variances and covariances) ----
    etalmtt_plt + etalmtt_wbc ~ c(0.085, 0.038, 0.017) # Table 1 Omega MTT PLT 0.085, WBC 0.017; Omega(2,1) = 0.038 (corr 1.000)
    etalmtt_hct ~ 0.095 # Table 1 Omega MTT HCT = 0.095
    etalcirc0_plt ~ 0.082 # Table 1 Omega Circ0 PLT = 0.082
    etalcirc0_wbc ~ 0.118 # Table 1 Omega Circ0 WBC = 0.118
    etalcirc0_hct ~ 0.002 # Table 1 Omega Circ0 HCT = 0.002
    etalpow_feedback_plt + etalpow_feedback_wbc ~ c(0.167, 0.1, 0.079) # Table 1 Omega gamma PLT 0.167, WBC 0.079; Omega(8,7) = 0.1 (corr 0.871)
    etalslope_plt + etalslope_wbc + etalslope_hct ~ c(0.199, 0.106, 0.142, 0.238, 0.225, 1.27) # Table 1 Omega slope PLT 0.199, WBC 0.142, HCT 1.27; Omega(11,10) 0.106, (12,10) 0.238, (12,11) 0.225

    # ---- Residual error (proportional; SD = sqrt of the printed variance) ----
    propSd <- sqrt(0.092); label("Proportional residual error on givinostat concentration (fraction)") # Table S2.1 'Sigma' = 0.092 (variance)
    propSd_PLT <- sqrt(0.088); label("Proportional residual error on platelets (fraction)") # Table 1 Sigma PLT = 0.088 (CV 29.7%)
    propSd_WBC <- sqrt(0.062); label("Proportional residual error on white blood cells (fraction)") # Table 1 Sigma WBC = 0.062 (CV 24.80%)
    propSd_hct <- sqrt(0.004); label("Proportional residual error on hematocrit (fraction)") # Table 1 Sigma HCT = 0.004 (CV 6.02%)
  })

  model({
    # Givinostat PK (Material S3 $PK / $DES)
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    tlag <- exp(ltlag)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Friberg parameters; ktr = kprol = kcirc = (N + 1) / MTT with N = 3
    mtt_plt <- exp(lmtt_plt + etalmtt_plt)
    circ0_plt <- exp(lcirc0_plt + etalcirc0_plt)
    pow_feedback_plt <- exp(lpow_feedback_plt + etalpow_feedback_plt)
    slope_plt <- exp(lslope_plt + etalslope_plt)
    ktr_plt <- 4 / mtt_plt

    mtt_wbc <- exp(lmtt_wbc + etalmtt_wbc)
    circ0_wbc <- exp(lcirc0_wbc + etalcirc0_wbc)
    pow_feedback_wbc <- exp(lpow_feedback_wbc + etalpow_feedback_wbc)
    slope_wbc <- exp(lslope_wbc + etalslope_wbc)
    ktr_wbc <- 4 / mtt_wbc

    # The source fixed the IIV of gamma_HCT to zero (Table 1), so it has no eta.
    mtt_hct <- exp(lmtt_hct + etalmtt_hct)
    circ0_hct <- exp(lcirc0_hct + etalcirc0_hct)
    pow_feedback_hct <- exp(lpow_feedback_hct)
    slope_hct <- exp(lslope_hct + etalslope_hct)
    ktr_hct <- 4 / mtt_hct

    kout_phlebotomy <- exp(lkout_phlebotomy)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    Cc <- central / vc

    # Linear inhibition of proliferation (Material S2, E_drug = Slope * conc_p)
    edrug_plt <- slope_plt * Cc
    edrug_wbc <- slope_wbc * Cc
    edrug_hct <- slope_hct * Cc

    # Material S3 guards the feedback against a near-empty circulating pool
    # (IF(A(n).GT.0.0001)); the hematocrit threshold is 0.0001% as a fraction.
    feedback_plt <- 1
    if (circ_plt > 0.0001) feedback_plt <- (circ0_plt / circ_plt)^pow_feedback_plt
    feedback_wbc <- 1
    if (circ_wbc > 0.0001) feedback_wbc <- (circ0_wbc / circ_wbc)^pow_feedback_wbc
    feedback_hct <- 1
    if (hct > 0.000001) feedback_hct <- (circ0_hct / hct)^pow_feedback_hct

    d/dt(prol_plt) <- ktr_plt * prol_plt * (1 - edrug_plt) * feedback_plt - ktr_plt * prol_plt
    d/dt(transit1_plt) <- ktr_plt * prol_plt - ktr_plt * transit1_plt
    d/dt(transit2_plt) <- ktr_plt * transit1_plt - ktr_plt * transit2_plt
    d/dt(transit3_plt) <- ktr_plt * transit2_plt - ktr_plt * transit3_plt
    d/dt(circ_plt) <- ktr_plt * transit3_plt - ktr_plt * circ_plt

    d/dt(prol_wbc) <- ktr_wbc * prol_wbc * (1 - edrug_wbc) * feedback_wbc - ktr_wbc * prol_wbc
    d/dt(transit1_wbc) <- ktr_wbc * prol_wbc - ktr_wbc * transit1_wbc
    d/dt(transit2_wbc) <- ktr_wbc * transit1_wbc - ktr_wbc * transit2_wbc
    d/dt(transit3_wbc) <- ktr_wbc * transit2_wbc - ktr_wbc * transit3_wbc
    d/dt(circ_wbc) <- ktr_wbc * transit3_wbc - ktr_wbc * circ_wbc

    d/dt(prol_hct) <- ktr_hct * prol_hct * (1 - edrug_hct) * feedback_hct - ktr_hct * prol_hct
    d/dt(transit1_hct) <- ktr_hct * prol_hct - ktr_hct * transit1_hct
    d/dt(transit2_hct) <- ktr_hct * transit1_hct - ktr_hct * transit2_hct
    d/dt(transit3_hct) <- ktr_hct * transit2_hct - ktr_hct * transit3_hct
    d/dt(hct) <- ktr_hct * transit3_hct - ktr_hct * hct - kout_phlebotomy * PHLEBOTOMY_ACTIVE * hct

    prol_plt(0) <- circ0_plt
    transit1_plt(0) <- circ0_plt
    transit2_plt(0) <- circ0_plt
    transit3_plt(0) <- circ0_plt
    circ_plt(0) <- circ0_plt

    prol_wbc(0) <- circ0_wbc
    transit1_wbc(0) <- circ0_wbc
    transit2_wbc(0) <- circ0_wbc
    transit3_wbc(0) <- circ0_wbc
    circ_wbc(0) <- circ0_wbc

    prol_hct(0) <- circ0_hct
    transit1_hct(0) <- circ0_hct
    transit2_hct(0) <- circ0_hct
    transit3_hct(0) <- circ0_hct
    hct(0) <- circ0_hct

    PLT <- circ_plt
    WBC <- circ_wbc

    # Probability that a phlebotomy is performed at the current hematocrit
    # (Equations 1 and 2); the logistic coefficients are per percentage point.
    hct_pct <- 100 * hct
    prob_phlebotomy <- 0
    if (hct_pct >= 45) prob_phlebotomy <- expit(logit_ref + cov_hct_logit * hct_pct)

    Cc ~ prop(propSd)
    PLT ~ prop(propSd_PLT)
    WBC ~ prop(propSd_WBC)
    hct ~ prop(propSd_hct)
  })
}
