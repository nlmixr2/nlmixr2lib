Strydom_2024_linezolid_combination <- function() {
  description <- paste(
    "Translational PK-PD model of linezolid given with bedaquiline and pretomanid (BPaL)",
    "in adults with pulmonary tuberculosis: the published two-compartment population PK",
    "model with first-order absorption and Michaelis-Menten (CLint/Km) elimination",
    "(Imperial 2022, typical values as reproduced in Table 1), driving an effect-compartment",
    "Emax kill of Mycobacterium tuberculosis estimated in BALB/c mice given linezolid with",
    "bedaquiline 25 mg/kg and pretomanid 25 mg/kg, translated to humans through the",
    "human/mouse unbound fraction ratio with no net untreated bacterial growth (Eq. 6), plus",
    "six plasma-driven lung and lesion concentration compartments with rabbit-estimated",
    "penetration ratios (Eq. 5). Typical-value model (the PK variability is in the cited",
    "PK paper and is not reproduced here)."
  )
  reference <- paste(
    "Strydom N, Ernest JP, Imperial M, Solans BP, Wang Q, Tasneen R, Tyagi S, Soni H,",
    "Garcia A, Bigelow K, Gengenbacher M, Zimmerman M, Xie M, Sarathy JP, Yang TJ,",
    "Dartois V, Nuermberger EL, Savic RM. Dose optimization of TBI-223 for enhanced",
    "therapeutic benefit compared to linezolid in antituberculosis regimen.",
    "Nat Commun. 2024;15:7311. doi:10.1038/s41467-024-50781-4.",
    "PK model: Imperial MZ, Nedelman JR, Conradie F, Savic RM. Proposed linezolid dosing",
    "strategies to minimize adverse events for treatment of extensively drug-resistant",
    "tuberculosis. Clin Infect Dis. 2022;74:1736-1747. doi:10.1093/cid/ciab699"
  )
  vignette <- "Strydom_2024_tbi223_linezolid_tuberculosis"
  units <- list(
    time = "h",
    dosing = "mg (depot); CFU (bacteria baseline)",
    concentration = "mg/L (Cc and lesion compartments); log10 CFU (log_cfu)"
  )
  dosing <- c("depot", "bacteria")
  compartmentData <- list(
    depot = list(analyte = "linezolid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "linezolid", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "linezolid", units = "mg", specimen = "plasma", verified = TRUE),
    effect = list(analyte = "linezolid", units = "mg/L", specimen = "not applicable", verified = TRUE),
    bacteria = list(analyte = "Mycobacterium tuberculosis", units = "CFU", specimen = "tissue", verified = TRUE),
    lung = list(analyte = "linezolid", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion = list(analyte = "linezolid", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion_outer = list(analyte = "linezolid", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion_inner = list(analyte = "linezolid", units = "mg/L", specimen = "tissue", verified = TRUE),
    caseum_outer = list(analyte = "linezolid", units = "mg/L", specimen = "tissue", verified = TRUE),
    caseum_inner = list(analyte = "linezolid", units = "mg/L", specimen = "tissue", verified = TRUE)
  )
  population <- list(
    species = "human",
    disease_state = paste(
      "PK: adults with extensively drug-resistant tuberculosis in the Nix-TB trial",
      "(Imperial 2022). PD: translated from aerosol-infected BALB/c mice (17-day",
      "incubation) to adults with pulmonary tuberculosis receiving bedaquiline and pretomanid."
    ),
    dose_range = paste(
      "Mouse combination study: linezolid 12.5, 25 and 50 mg/kg twice daily and 100 mg/kg",
      "once daily with bedaquiline 25 mg/kg once daily and pretomanid 25 mg/kg twice daily.",
      "Rabbit lesion study: 90 mg/kg linezolid. Clinical validation: Nix-TB (1200 mg once",
      "daily with adjustments) and ZeNix (600 and 1200 mg once daily) trials."
    ),
    regions = "Mouse studies Johns Hopkins University; rabbit studies Hackensack Meridian Health CDI; clinical validation Nix-TB and ZeNix (South Africa, Eastern Europe)",
    notes = paste(
      "Clinical PK typical values are the Imperial 2022 estimates reproduced in Table 1",
      "(footnote a); its variability and covariate effects are not reproduced in this paper.",
      "Combination PK-PD estimates are from Table 2 (Combo-therapy rows); lesion penetration",
      "estimates are from Table 2 (Rabbit lesion rows), estimated in New Zealand White rabbits",
      "infected with M. tuberculosis. The model was validated against the Nix-TB and ZeNix",
      "culture-conversion data (Figure 3C-D)."
    )
  )

  ini({
    # Clinical population PK (Imperial 2022), Table 1 (LZD column, footnote a).
    lka <- log(1.1); label("Absorption rate constant (1/h)") # Table 1 LZD 'Rate of absorption, ka (h-1)' = 1.1 (22)
    lclint <- log(7.9); label("Intrinsic clearance CLint = Vmax/Km (L/h)") # Table 1 LZD 'Intrinsic clearance, Clint (L/h)' = 7.9 (38)
    lkm <- log(16); label("Michaelis-Menten constant Km (mg/L)") # Table 1 LZD 'Michaelis-Menten Constant, Km (mg/L)' = 16 (90)
    lvc <- log(49); label("Central volume (L)") # Table 1 LZD 'Central volume, Vc (L)' = 49 (11)
    lq <- log(0.8); label("Intercompartmental clearance (L/h)") # Table 1 LZD 'Intercompartment clearance, Q (L/h)' = 0.8 (90)
    lvp <- log(14); label("Peripheral volume (L)") # Table 1 LZD 'Peripheral Volume, Vp (L)' = 14 (40)

    # Combination (with bedaquiline and pretomanid) PK-PD, Table 2 'Combo-therapy'.
    lemax <- log(0.311); label("Maximal kill rate with bedaquiline + pretomanid (1/day)") # Table 2 Combo 'Emax (day-1)' LZD = 0.311 (19)
    lec50 <- log(0.200); label("Effect-compartment concentration at half-maximal kill, mouse plasma scale (mg/L)") # Table 2 Combo 'EC50 (mg/L)' LZD = 0.200 (115)
    lke0 <- log(15.8); label("Effect-compartment rate constant (1/day)") # Table 2 Combo 'Rate to effect compartment (day-1)' LZD = 15.8 (60)
    hill <- fixed(1); label("Hill coefficient of the kill-rate function (unitless)") # Table 2 Combo 'Gamma' = 1 FIX
    fu_human <- fixed(0.790); label("Fraction unbound in human plasma (fraction)") # Table 2 'Protein binding (fuhuman/fumouse)' LZD = 0.790/0.805 (footnote b, Andes 2002)
    fu_mouse <- fixed(0.805); label("Fraction unbound in mouse plasma (fraction)") # Table 2 'Protein binding (fuhuman/fumouse)' LZD = 0.790/0.805 (footnote b, Andes 2002)

    # Rabbit lesion penetration, Table 2 'Rabbit lesion parameters' (LZD) and Eq. 5.
    lrate_lung <- fixed(log(10)); label("Plasma-to-uninvolved-lung rate constant (1/h)") # not printed in Table 2; the paper's 10 1/h default for poorly identified lesions (Methods, 'Rabbit lesion distribution')
    lkp_lung <- log(1.04); label("Uninvolved lung-to-plasma penetration ratio (unitless)") # Table 2 'Ratio normal' LZD = 1.04 (12)
    lrate_lesion <- fixed(log(10)); label("Plasma-to-cellular-lesion rate constant (1/h)") # Table 2 'Rate cellular' LZD = 10 FIX
    lkp_lesion <- log(0.977); label("Cellular lesion-to-plasma penetration ratio (unitless)") # Table 2 'Ratio cellular' LZD = 0.977 (14)
    lrate_lesion_outer <- fixed(log(10)); label("Plasma-to-outer-cellular-lesion rate constant (1/h)") # Table 2 'Rate outer cellular' LZD = 10 FIX
    lkp_lesion_outer <- log(0.994); label("Outer cellular lesion-to-plasma penetration ratio (unitless)") # Table 2 'Ratio outer cellular' LZD = 0.994 (15)
    lrate_lesion_inner <- fixed(log(10)); label("Plasma-to-inner-cellular-lesion rate constant (1/h)") # Table 2 'Rate inner cellular' LZD = 10 FIX
    lkp_lesion_inner <- log(0.957); label("Inner cellular lesion-to-plasma penetration ratio (unitless)") # Table 2 'Ratio inner cellular' LZD = 0.957 (24)
    lrate_caseum_outer <- fixed(log(10)); label("Plasma-to-outer-caseum rate constant (1/h)") # Table 2 'Rate outer caseum' LZD = 10 FIX
    lkp_caseum_outer <- log(1.05); label("Outer caseum-to-plasma penetration ratio (unitless)") # Table 2 'Ratio outer caseum' LZD = 1.05 (7.0)
    lrate_caseum_inner <- fixed(log(10)); label("Plasma-to-inner-caseum rate constant (1/h)") # Table 2 'Rate inner caseum' LZD = 10 FIX
    lkp_caseum_inner <- log(1.03); label("Inner caseum-to-plasma penetration ratio (unitless)") # Table 2 'Ratio inner caseum' LZD = 1.03 (3.0)

    propSd <- fixed(0); label("Proportional residual SD on Cc; not reported (fraction)")
  })
  model({
    ka <- exp(lka)
    clint <- exp(lclint)
    km <- exp(lkm)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    # Michaelis-Menten elimination, Vmax = CLint * Km (Appendix B 'Vm = CLint*Km').
    Cc <- central / vc
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - clint * km / (km + Cc) * Cc - q * Cc + q * peripheral1 / vp
    d/dt(peripheral1) <- q * Cc - q * peripheral1 / vp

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
