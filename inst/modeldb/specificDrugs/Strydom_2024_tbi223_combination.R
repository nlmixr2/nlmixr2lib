Strydom_2024_tbi223_combination <- function() {
  description <- paste(
    "Translational PK-PD model of the oxazolidinone TBI-223 given with bedaquiline and",
    "pretomanid in adults with pulmonary tuberculosis: the Phase 1 one-compartment",
    "population PK model with Michaelis-Menten (CLint/Km) elimination and transit-compartment",
    "absorption for an immediate-release (IR, dosed into depot_ir) and a sustained-release (SR,",
    "dosed into depot_sr) formulation, driving an effect-compartment Emax kill of",
    "Mycobacterium tuberculosis estimated in BALB/c mice given TBI-223 with bedaquiline 25",
    "mg/kg and pretomanid 25 mg/kg, translated to humans through the human/mouse unbound",
    "fraction ratio with no net untreated bacterial growth (Eq. 6), plus six plasma-driven",
    "lung and lesion concentration compartments with rabbit-estimated penetration rates and",
    "ratios (Eq. 5). Typical-value model (no between-subject variability reported)."
  )
  reference <- paste(
    "Strydom N, Ernest JP, Imperial M, Solans BP, Wang Q, Tasneen R, Tyagi S, Soni H,",
    "Garcia A, Bigelow K, Gengenbacher M, Zimmerman M, Xie M, Sarathy JP, Yang TJ,",
    "Dartois V, Nuermberger EL, Savic RM. Dose optimization of TBI-223 for enhanced",
    "therapeutic benefit compared to linezolid in antituberculosis regimen.",
    "Nat Commun. 2024;15:7311. doi:10.1038/s41467-024-50781-4"
  )
  vignette <- "Strydom_2024_tbi223_linezolid_tuberculosis"
  units <- list(
    time = "h",
    dosing = "mg (depot_ir, depot_sr); CFU (bacteria baseline)",
    concentration = "mg/L (Cc and lesion compartments); log10 CFU (log_cfu)"
  )
  dosing <- c("depot_ir", "depot_sr", "bacteria")
  compartmentData <- list(
    depot_ir = list(analyte = "TBI-223", units = "mg", specimen = "administration site", verified = TRUE),
    depot_sr = list(analyte = "TBI-223", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "TBI-223", units = "mg", specimen = "plasma", verified = TRUE),
    effect = list(analyte = "TBI-223", units = "mg/L", specimen = "not applicable", verified = TRUE),
    bacteria = list(analyte = "Mycobacterium tuberculosis", units = "CFU", specimen = "tissue", verified = TRUE),
    lung = list(analyte = "TBI-223", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion = list(analyte = "TBI-223", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion_outer = list(analyte = "TBI-223", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion_inner = list(analyte = "TBI-223", units = "mg/L", specimen = "tissue", verified = TRUE),
    caseum_outer = list(analyte = "TBI-223", units = "mg/L", specimen = "tissue", verified = TRUE),
    caseum_inner = list(analyte = "TBI-223", units = "mg/L", specimen = "tissue", verified = TRUE)
  )
  population <- list(
    species = "human",
    disease_state = paste(
      "PK: healthy adult volunteers of the TBI-223 Phase 1 trial (NCT03758612). PD:",
      "translated from aerosol-infected BALB/c mice (17-day incubation) to adults with",
      "pulmonary tuberculosis receiving bedaquiline and pretomanid."
    ),
    dose_range = paste(
      "Phase 1 single doses of 50 to 2600 mg as capsule, IR tablet, three SR tablets and",
      "suspension, fasted or fed (Figure S1). Mouse combination study: TBI-223 15, 30 and",
      "45 mg/kg twice daily and 100 mg/kg once daily with bedaquiline 25 mg/kg once daily",
      "and pretomanid 25 mg/kg twice daily. Rabbit lesion study: 200 mg/kg TBI-223."
    ),
    regions = "Phase 1 trial NCT03758612; mouse studies Johns Hopkins University; rabbit studies Hackensack Meridian Health CDI",
    notes = paste(
      "Clinical PK estimates are from Table 1 (IR1 and SR1 formulations, the two the paper",
      "carries forward); the Phase 1 subject count and the PK variability and residual-error",
      "estimates are not reported. Combination PK-PD estimates are from Table 2",
      "(Combo-therapy rows); lesion penetration estimates are from Table 2 (Rabbit lesion",
      "rows), estimated in New Zealand White rabbits infected with M. tuberculosis."
    )
  )

  paper_specific_compartments <- c("depot_ir", "depot_sr")

  ini({
    # Clinical population PK, Table 1 (TBI-223 column) and Figure S1.
    lclint <- log(32.8); label("Intrinsic clearance CLint = Vmax/Km (L/h)") # Table 1 'Intrinsic clearance, Clint (L/h)' = 32.8 (17.6)
    lkm <- log(18.5); label("Michaelis-Menten constant Km (mg/L)") # Table 1 'Michaelis-Menten Constant, Km (mg/L)' = 18.5 (20.3)
    lvc <- log(110); label("Central volume (L)") # Table 1 'Central volume, Vc (L)' = 110 (7.24)
    lmtt_ir <- log(0.508); label("IR formulation mean transit time (h)") # Table 1 'IR Mean transit time, Mtt (h)' = 0.508 (40.5)
    lktr_ir <- log(3.51); label("IR formulation transit rate constant (1/h)") # Table 1 'IR Rate of transit, Ktr (h-1)' = 3.51 (30.0)
    lka_ir <- log(2.24); label("IR formulation absorption rate constant (1/h)") # Table 1 'IR Rate of absorption, ka (h-1)' = 2.24 (68.6)
    lmtt_sr <- log(5.32); label("SR formulation mean transit time (h)") # Table 1 'SR Mean transit time, Mtt (h)' = 5.32 (21.9)
    lktr_sr <- log(0.639); label("SR formulation transit rate constant (1/h)") # Table 1 'SR Rate of transit, Ktr (h-1)' = 0.639 (29.6)
    lka_sr <- log(0.548); label("SR formulation absorption rate constant (1/h)") # Table 1 'SR Rate of absorption, ka (h-1)' = 0.548 (72.6)

    # Combination (with bedaquiline and pretomanid) PK-PD, Table 2 'Combo-therapy'.
    lemax <- log(0.230); label("Maximal kill rate with bedaquiline + pretomanid (1/day)") # Table 2 Combo 'Emax (day-1)' TBI-223 = 0.230 (22)
    lec50 <- log(0.155); label("Effect-compartment concentration at half-maximal kill, mouse plasma scale (mg/L)") # Table 2 Combo 'EC50 (mg/L)' TBI-223 = 0.155 (112)
    lke0 <- log(13.0); label("Effect-compartment rate constant (1/day)") # Table 2 Combo 'Rate to effect compartment (day-1)' TBI-223 = 13.0 (63)
    hill <- fixed(1); label("Hill coefficient of the kill-rate function (unitless)") # Table 2 Combo 'Gamma' = 1 FIX
    fu_human <- fixed(0.634); label("Fraction unbound in human plasma (fraction)") # Table 2 'Protein binding (fuhuman/fumouse)' TBI-223 = 0.634/0.671
    fu_mouse <- fixed(0.671); label("Fraction unbound in mouse plasma (fraction)") # Table 2 'Protein binding (fuhuman/fumouse)' TBI-223 = 0.634/0.671

    # Rabbit lesion penetration, Table 2 'Rabbit lesion parameters' (TBI-223) and Eq. 5.
    lrate_lung <- fixed(log(10)); label("Plasma-to-uninvolved-lung rate constant (1/h)") # not printed in Table 2; the paper's 10 1/h default for poorly identified lesions (Methods, 'Rabbit lesion distribution')
    lkp_lung <- log(1.01); label("Uninvolved lung-to-plasma penetration ratio (unitless)") # Table 2 'Ratio normal' TBI-223 = 1.01 (16)
    lrate_lesion <- fixed(log(10)); label("Plasma-to-cellular-lesion rate constant (1/h)") # Table 2 'Rate cellular' TBI-223 = 10 FIX
    lkp_lesion <- log(1.12); label("Cellular lesion-to-plasma penetration ratio (unitless)") # Table 2 'Ratio cellular' TBI-223 = 1.12 (21)
    lrate_lesion_outer <- fixed(log(10)); label("Plasma-to-outer-cellular-lesion rate constant (1/h)") # Table 2 'Rate outer cellular' TBI-223 = 10 FIX
    lkp_lesion_outer <- log(1.14); label("Outer cellular lesion-to-plasma penetration ratio (unitless)") # Table 2 'Ratio outer cellular' TBI-223 = 1.14 (12)
    lrate_lesion_inner <- fixed(log(10)); label("Plasma-to-inner-cellular-lesion rate constant (1/h)") # Table 2 'Rate inner cellular' TBI-223 = 10 FIX
    lkp_lesion_inner <- log(1.3); label("Inner cellular lesion-to-plasma penetration ratio (unitless)") # Table 2 'Ratio inner cellular' TBI-223 = 1.3 (3.0)
    lrate_caseum_outer <- log(1.72); label("Plasma-to-outer-caseum rate constant (1/h)") # Table 2 'Rate outer caseum' TBI-223 = 1.72 (1.0)
    lkp_caseum_outer <- log(1.49); label("Outer caseum-to-plasma penetration ratio (unitless)") # Table 2 'Ratio outer caseum' TBI-223 = 1.49 (10)
    lrate_caseum_inner <- log(0.865); label("Plasma-to-inner-caseum rate constant (1/h)") # Table 2 'Rate inner caseum' TBI-223 = 0.865 (2.0)
    lkp_caseum_inner <- log(1.74); label("Inner caseum-to-plasma penetration ratio (unitless)") # Table 2 'Ratio inner caseum' TBI-223 = 1.74 (14)

    propSd <- fixed(0); label("Proportional residual SD on Cc; not reported (fraction)")
  })
  model({
    clint <- exp(lclint)
    km <- exp(lkm)
    vc <- exp(lvc)
    mtt_ir <- exp(lmtt_ir)
    ktr_ir <- exp(lktr_ir)
    ka_ir <- exp(lka_ir)
    mtt_sr <- exp(lmtt_sr)
    ktr_sr <- exp(lktr_sr)
    ka_sr <- exp(lka_sr)

    # Mtt and Ktr are both estimated, so the number of transit compartments of
    # the Savic transit model is n = Mtt * Ktr - 1 (non-integer; 0.78 IR, 2.40
    # SR). rxode2's transit(n, mtt) uses ktr = (n + 1) / mtt, which returns the
    # printed Ktr. f() <- 0 suppresses the ordinary dose bolus so transit() is
    # the only input; transit() reads the most recent dose into its own depot.
    ntr_ir <- mtt_ir * ktr_ir - 1
    ntr_sr <- mtt_sr * ktr_sr - 1
    d/dt(depot_ir) <- transit(ntr_ir, mtt_ir) - ka_ir * depot_ir
    d/dt(depot_sr) <- transit(ntr_sr, mtt_sr) - ka_sr * depot_sr
    f(depot_ir) <- 0
    f(depot_sr) <- 0

    # Michaelis-Menten elimination, Vmax = CLint * Km (Appendix B 'Vm =
    # CLint*Km'; Appendix A Eq. 1-2).
    Cc <- central / vc
    d/dt(central) <- ka_ir * depot_ir + ka_sr * depot_sr - clint * km / (km + Cc) * Cc

    # Effect compartment and Emax kill (Eq. 3-4). The EC50 was estimated on
    # total mouse plasma concentrations; equal unbound concentrations are
    # assumed to give equal effect, so it is rescaled to total human plasma
    # concentrations by fu_mouse / fu_human. Rates are per day, the solver runs in h.
    emax <- exp(lemax)
    ec50 <- exp(lec50) * fu_mouse / fu_human
    ke0 <- exp(lke0)
    d/dt(effect) <- ke0 / 24 * (Cc - effect)
    eff <- emax * max(effect, 0)^hill / (ec50^hill + max(effect, 0)^hill)

    # Bacterial burden, Eq. 6 with Knet = 0 (no net untreated growth in
    # patients); dose the baseline CFU into bacteria at time zero.
    d/dt(bacteria) <- -eff / 24 * bacteria
    log_cfu <- log10(max(bacteria, 1e-6))

    # Lung and lesion concentrations driven by total plasma concentration
    # (Eq. 5); non-depleting, no protein-binding adjustment.
    rate_lung <- exp(lrate_lung)
    rate_lesion <- exp(lrate_lesion)
    rate_lesion_outer <- exp(lrate_lesion_outer)
    rate_lesion_inner <- exp(lrate_lesion_inner)
    rate_caseum_outer <- exp(lrate_caseum_outer)
    rate_caseum_inner <- exp(lrate_caseum_inner)
    kp_lung <- exp(lkp_lung)
    kp_lesion <- exp(lkp_lesion)
    kp_lesion_outer <- exp(lkp_lesion_outer)
    kp_lesion_inner <- exp(lkp_lesion_inner)
    kp_caseum_outer <- exp(lkp_caseum_outer)
    kp_caseum_inner <- exp(lkp_caseum_inner)
    d/dt(lung) <- rate_lung * (kp_lung * Cc - lung)
    d/dt(lesion) <- rate_lesion * (kp_lesion * Cc - lesion)
    d/dt(lesion_outer) <- rate_lesion_outer * (kp_lesion_outer * Cc - lesion_outer)
    d/dt(lesion_inner) <- rate_lesion_inner * (kp_lesion_inner * Cc - lesion_inner)
    d/dt(caseum_outer) <- rate_caseum_outer * (kp_caseum_outer * Cc - caseum_outer)
    d/dt(caseum_inner) <- rate_caseum_inner * (kp_caseum_inner * Cc - caseum_inner)

    Cc ~ prop(propSd)
  })
}
