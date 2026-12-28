Golhen_2024_ivermectin <- function() {
  description <- paste(
    "Two-compartment population PK model for oral ivermectin in healthy adults",
    "comparing the orodispersible CHILD-IVITAB tablet with the conventional",
    "STROMECTOL tablet (Golhen 2024). Absorption runs through a depot, two",
    "transit compartments and an absorption compartment, all emptying at the",
    "formulation-specific ka (ktr = ka, MTT = 3 / ktr); CHILD-IVITAB carries a",
    "relative bioavailability against STROMECTOL. CL/F, Q/F, Vc/F and Vp/F are",
    "allometrically scaled to 18 kg with fixed exponents 0.75 and 1."
  )
  reference <- paste(
    "Golhen K, Buettcher M, Huwyler J, van den Anker J, Gotta V, Dao K,",
    "Rothuizen LE, Kobylinski K, Pfister M. Pharmacometrics to Evaluate Dosing",
    "of the Patient-Friendly Ivermectin CHILD-IVITAB in Children >= 15 kg and",
    "<15 kg. Pharmaceutics. 2024;16(9):1186. doi:10.3390/pharmaceutics16091186"
  )
  vignette <- "Golhen_2024_ivermectin"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline body weight; allometric scaling of CL/F and Q/F (exponent 0.75)",
        "and of Vc/F and Vp/F (exponent 1) centred on 18 kg, carried over from",
        "the Brussee et al. paediatric model the analysis started from."
      ),
      source_name = "weight"
    ),
    FORM_ODT = list(
      description = "Formulation indicator: 1 = CHILD-IVITAB orodispersible tablet, 0 = STROMECTOL conventional tablet",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Per-dose-record indicator. Comparator (0) is the marketed STROMECTOL 3 mg",
        "tablet swallowed with 150 mL water; 1 is CHILD-IVITAB (3 mg ODTs held",
        "between gum and cheek for 30 s, then rinsed down with 150 mL water).",
        "Selects the formulation-specific ka (and its IIV) and the CHILD-IVITAB",
        "relative bioavailability (with its IIV); STROMECTOL F is fixed to 1.",
        "The Monolix code's regressor TREATMENT == 1 is STROMECTOL, so",
        "FORM_ODT = 1 - (TREATMENT == 1)."
      ),
      source_name = "TREATMENT"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Screened on CL; not retained (RSE > 100%), Section 3.4."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "ivermectin", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "ivermectin", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "ivermectin", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "ivermectin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ivermectin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ivermectin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  dosing <- "depot"

  population <- list(
    species = "human",
    n_subjects = 16L,
    n_studies = 1L,
    age_median = "24.0 years (IQR 20.8-28.0)",
    weight_median = "63.7 kg (IQR 58.0-71.5)",
    height_median = "171 cm (IQR 168-178)",
    sex_female_pct = 43.8,
    race_ethnicity = c(African = 12.5, Caucasian = 62.5, `Hispanic/Latin American` = 6.3, Multiracial = 18.8),
    disease_state = "healthy adult volunteers",
    dose_range = "12 mg single oral dose of each formulation (four 3 mg tablets) in a fasted two-period crossover, washout >= 7 days",
    regions = "Switzerland (single centre, NCT05477810)",
    n_observations = 448L,
    notes = paste(
      "Golhen 2024 Table 1 demographics. 448 plasma concentrations (40 BLQ,",
      "LLOQ 0.5 ng/mL, handled by M3 censoring; 16 pre-dose) sampled to 96 h",
      "after each dose. Fitted in Monolix 2023 (SAEM)."
    )
  )

  ini({
    # Absorption: ka = ktr, estimated separately per formulation
    lka_odt <- log(2.41)
    label("Absorption and transit rate constant ka = ktr, CHILD-IVITAB (1/h)") # Table 2 'CHILD-IVITAB absorption rate constant and transit rate constant' = 2.41 (RSE 6%)
    lka_tablet <- log(1.56)
    label("Absorption and transit rate constant ka = ktr, STROMECTOL (1/h)") # Table 2 'STROMECTOL absorption rate constant and transit rate constant' = 1.56 (RSE 12%)

    # Disposition, typical values at 18 kg
    lcl <- log(5.8)
    label("Apparent clearance CL/F at 18 kg (L/h)") # Table 2 'Clearance (L/h) CL' = 5.8 (RSE 17%) x (WT/18)^0.75
    lvc <- log(60.29)
    label("Apparent central volume Vc/F at 18 kg (L)") # Table 2 'Volume of distribution (L) Vc' = 60.29 (RSE 24%) x (WT/18)
    lvp <- log(103.56)
    label("Apparent peripheral volume Vp/F at 18 kg (L)") # Table 2 'Volume of distribution (L) Vp' = 103.56 (RSE 16%) x (WT/18)
    lq <- log(9.73)
    label("Apparent intercompartmental clearance Q/F at 18 kg (L/h)") # Table 2 'Intercompartmental clearance (L/h) Q' = 9.73 (RSE 18%) x (WT/18)^0.75

    # Relative bioavailability
    lfdepot_odt <- log(1.30)
    label("Relative bioavailability of CHILD-IVITAB versus STROMECTOL (fraction)") # Table 2 'CHILD-IVITAB relative bioavailability Frel' = 1.30 (RSE 16%)
    lfdepot_tablet <- fixed(log(1))
    label("Bioavailability of STROMECTOL, reference formulation (fraction)") # Section 2.6 and 3.4 'F fixed to 1'; Supplement S10 code 'F1 = 1' for TREATMENT == 1

    # Allometric exponents, fixed (Section 2.3)
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL/F (unitless)") # Section 2.3 'coefficients fixed to 0.75 for clearance'
    cov_wt_q <- fixed(0.75)
    label("Allometric exponent of body weight on Q/F (unitless)") # Table 2 'Q ... x (WT/18)^0.75'
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on Vc/F (unitless)") # Section 2.3 'and 1 for volume'; Table 2 'Vc ... x (WT/18)'
    cov_wt_vp <- fixed(1)
    label("Allometric exponent of body weight on Vp/F (unitless)") # Table 2 'Vp ... x (WT/18)'

    # IIV: Monolix omega (SD of the log-normal random effect), squared here.
    etalka_odt ~ 0.0361 # Table 2 'IIV ka CHILD-IVITAB' omega = 0.19 -> 0.19^2
    etalka_tablet ~ 0.1849 # Table 2 'IIV ka STROMECTOL' omega = 0.43 -> 0.43^2
    # Block: omega CL 0.67, Vc 0.84, Vp 0.57, Frel 0.61 (Table 2); correlations
    # Vc-CL 0.95, Vp-CL 0.89, Frel-CL 0.80, Vc-Vp 0.92, Frel-Vc 0.84, Frel-Vp 0.92
    # (Section 3.2); covariance = r * omega_i * omega_j.
    etalcl + etalvc + etalvp + etalfdepot_odt ~ c(
      0.4489,
      0.53466, 0.7056,
      0.339891, 0.440496, 0.3249,
      0.32696, 0.430416, 0.319884, 0.3721
    )

    # Residual error: Monolix combined error, values are the SDs a and b
    addSd <- 0.69
    label("Additive residual error SD (ng/mL)") # Table 2 footnote 'Additive error (mg/L): 0.69 (15%)'; output Ccscaled is ng/mL, see vignette
    propSd <- 0.16
    label("Proportional residual error SD (fraction)") # Table 2 footnote 'proportional error: 0.16 (7%)'
  })

  model({
    # Formulation-specific absorption (ka = ktr)
    ka_odt <- exp(lka_odt + etalka_odt)
    ka_tablet <- exp(lka_tablet + etalka_tablet)
    ka <- ka_odt * FORM_ODT + ka_tablet * (1 - FORM_ODT)
    ktr <- ka

    # Allometrically scaled disposition
    cl <- exp(lcl + etalcl) * (WT / 18)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 18)^cov_wt_vc
    vp <- exp(lvp + etalvp) * (WT / 18)^cov_wt_vp
    q <- exp(lq) * (WT / 18)^cov_wt_q

    # Relative bioavailability; IIV applies to CHILD-IVITAB only
    fdepot_odt <- exp(lfdepot_odt + etalfdepot_odt)
    fdepot_tablet <- exp(lfdepot_tablet)
    fdepot <- fdepot_odt * FORM_ODT + fdepot_tablet * (1 - FORM_ODT)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Figure 1 chain: Depot -> Transit 1 -> Transit 2 -> Absorption (transit3),
    # first three at ktr, the absorption compartment at ka into Central.
    # Monolix pkmodel(Ktr, Mtt = 3/Ktr, ka) is the Savic chain with
    # n = Mtt * Ktr - 1 = 2 transit compartments, the same system.
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ka * transit3
    d/dt(central) <- ka * transit3 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot

    # Dose mg, volume L -> mg/L; x1000 for ng/mL (code 'Ccscaled = Cc * 1000')
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
