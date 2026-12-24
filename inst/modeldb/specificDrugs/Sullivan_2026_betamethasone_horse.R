Sullivan_2026_betamethasone_horse <- function() {
  description <- paste(
    "Veterinary (Thoroughbred horse). Three-compartment population PK model",
    "with first-order intramuscular absorption for betamethasone in plasma,",
    "coupled to an indirect-response (inhibition of production) model for",
    "plasma cortisol suppression, after a single 12 mg intramuscular dose of",
    "betamethasone sodium phosphate / betamethasone acetate (BTM-PA, BetaVet)",
    "to 24 healthy exercised Thoroughbred horses, fitted in Phoenix NLME",
    "(FOCE-ELS). Volumes (V/F, V2/F, V3/F) and clearances (CL/F, CL2/F, CL3/F)",
    "are reported per kilogram of body weight, so all six scale linearly with",
    "WT (exponent 1); Ka is not weight-normalized. Absorption (Ka = 0.272 1/h)",
    "is slower than elimination (Kel = Cl/Vc = 3.26 1/h), i.e. a flip-flop",
    "profile consistent with the slow-releasing acetate ester. The cortisol",
    "model fixes the PK parameters (sequential fit) and sets Imax and the",
    "sigmoidicity gamma to 1; cortisol starts at its baseline Kin/Kout.",
    "Doses are entered as mg of BTM-PA (the paper's PK modelling dose basis);",
    "Cc is betamethasone in ng/mL and cortisol is in ng/mL."
  )
  reference <- paste(
    "Sullivan J, Blea J, McKemie DS, Kass PH, Knych HK. (2026).",
    "Pharmacokinetics and Anti-Inflammatory Effects of Intramuscular",
    "Betamethasone in Exercised Thoroughbred Horses.",
    "Journal of Veterinary Pharmacology and Therapeutics 49(3):295-305.",
    "doi:10.1111/jvp.70052.",
    sep = " "
  )
  vignette <- "Sullivan_2026_betamethasone_horse"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )
  dosing <- "depot"

  # cortisol is a per-paper indirect-response biomarker state (ng/mL); it is
  # documented here rather than added to the canonical register (same
  # mechanism used by Tseng_2025_SR9009_qsp and Yu_2026_dexamethasone_horse).
  paper_specific_compartments <- c("cortisol")

  compartmentData <- list(
    depot = list(analyte = "betamethasone (BTM-PA)", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "betamethasone", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "betamethasone", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "betamethasone", units = "mg", specimen = "tissue", verified = TRUE),
    cortisol = list(analyte = "cortisol", units = "ng/mL", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Body weight recorded immediately before dosing (Methods, Drug Administration",
        "and Instrumentation). Sullivan 2026 Table 3 reports V/F, V2/F and V3/F in L/kg",
        "and Cl/F, Cl2/F and Cl3/F in mL/min/kg, so WT enters as a linear multiplier",
        "(exponent 1) on vc, vp, vp2, cl, q and q2; this per-kilogram normalization is",
        "the base model, not an estimated covariate effect (age, body weight and gender",
        "were screened as additional covariates and none was significant). Ka (1/h) is",
        "not weight-normalized. The paper does not print the cohort's mean body weight;",
        "530 kg (a typical Thoroughbred) reproduces the Figure 2 Monte Carlo detection",
        "times and is the maintainers' reference weight.",
        sep = " "
      ),
      source_name = "body weight (Methods, Drug Administration and Instrumentation)"
    )
  )

  population <- list(
    species = "horse (Thoroughbred)",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "4-7 years",
    weight_range = "not reported (maintainers use 530 kg, a typical Thoroughbred, as the reference weight)",
    sex_female_pct = 45.8,
    disease_state = "healthy, treadmill-exercised research herd (University of California, Davis)",
    dose_range = paste(
      "single 12 mg BTM-PA IM (BetaVet; 6.3 mg betamethasone sodium phosphate",
      "[4.79 mg betamethasone] + 5.7 mg betamethasone acetate [5.15 mg betamethasone]),",
      "cervical serratus ventralis muscle",
      sep = " "
    ),
    sampling = paste(
      "Plasma betamethasone at 0, 5, 10, 15, 30 and 45 min and 1, 2, 3, 4, 5, 6, 8, 12,",
      "18, 24, 30, 36, 48, 60, 72, 96 and 120 h, then days 7, 9, 11, 15 and 17 (to 408 h).",
      "Plasma cortisol from 30 min on the same schedule. LC-MS/MS; plasma betamethasone",
      "LOQ 0.0025 ng/mL (LOD 0.001), cortisol LOQ 5.0 ng/mL (LOD 2.0).",
      sep = " "
    ),
    regions = "United States (University of California, Davis)",
    notes = paste(
      "11 mares and 13 geldings. Baseline cortisol 61.1 +/- 27.7 ng/mL (mean +/- SD).",
      "Urine betamethasone (Tables 4-5) and the ex vivo eicosanoid endpoints (TXB2, PGE2,",
      "PGF2alpha, LTB4, 15-HETE, 5-HETE) were analysed by mixed-effects ANOVA against",
      "baseline only; no model was fitted to them, so none is packaged.",
      sep = " "
    )
  )

  ini({
    # ---- Betamethasone PK (Table 3, 'Model typical values (tv)') ----
    # The CV(%) column of Table 3 is the precision (RSE) of each estimate.
    lka <- log(0.272)
    label("First-order IM absorption rate constant Ka (1/h)") # Table 3: tvKa = 0.272 1/h (CV 5.85%)
    lvc <- log(0.108)
    label("Weight-normalized central volume V/F (L/kg)") # Table 3: tvV/F = 0.108 L/kg (CV 17.6%)
    lvp <- log(2.92)
    label("Weight-normalized first peripheral volume V2/F (L/kg)") # Table 3: tvV2/F = 2.92 L/kg (CV 9.08%)
    lvp2 <- log(5.60)
    label("Weight-normalized second peripheral volume V3/F (L/kg)") # Table 3: tvV3/F = 5.60 L/kg (CV 14.1%)
    # Clearances converted from mL/min/kg to L/h/kg (x 60 / 1000).
    # Cross-check: Kel = Cl/Vc = 0.351/0.108 = 3.25 1/h (Table 3 Ke = 3.26) and
    # log(2)/3.25 = 0.213 h (Table 3 HL Ke = 0.21 h).
    lcl <- log(0.351)
    label("Weight-normalized apparent clearance CL/F (L/h/kg)") # Table 3: tvCl/F = 5.85 mL/min/kg (CV 2.55%) -> 0.351 L/h/kg
    lq <- log(0.3822)
    label("Weight-normalized intercompartmental clearance to peripheral1 Q2/F (L/h/kg)") # Table 3: tvCl2/F = 6.37 mL/min/kg (CV 9.26%) -> 0.3822 L/h/kg
    lq2 <- log(0.1464)
    label("Weight-normalized intercompartmental clearance to peripheral2 Q3/F (L/h/kg)") # Table 3: tvCl3/F = 2.44 mL/min/kg (CV 11.9%) -> 0.1464 L/h/kg

    # Between-subject variability: Table 3 'Between subject variability' rows.
    # The 'estimate' column is the Phoenix NLME omega diagonal (variance of the
    # exponential eta): CV(%) = sqrt(exp(omega^2) - 1) * 100 reproduces every
    # printed CV% to 3 sig figs (e.g. 0.392 -> 69.4%, 0.457 -> 76.1%).
    etalka ~ 0.013 # Table 3 BSV Ka = 0.013 (CV 11.3%)
    etalvc ~ 0.392 # Table 3 BSV V = 0.392 (CV 69.4%)
    etalvp ~ 0.030 # Table 3 BSV V2 = 0.030 (CV 17.5%)
    etalvp2 ~ 0.457 # Table 3 BSV V3 = 0.457 (CV 76.1%)
    etalcl ~ 0.019 # Table 3 BSV Cl = 0.019 (CV 14.0%)
    etalq ~ 1.41e-6 # Table 3 BSV Cl2 = 1.41e-6 (CV 0.12%)
    etalq2 ~ 0.152 # Table 3 BSV Cl3 = 0.152 (CV 40.5%)

    # Results (p. 298): 'mixed additive/multiplicative residual error structure'.
    # Table 3 prints only stdev0 = 0.004 (CV 15.6%); the multiplicative component
    # (Phoenix CMixRatio / CMultStdev) is not reported. Encoded as additive
    # stdev0 with the proportional term fixed at 0; see vignette Errata.
    addSd <- 0.004
    label("Additive residual error, plasma betamethasone (ng/mL)") # Table 3: stdev0 = 0.004 (CV 15.6%)
    propSd <- fixed(0)
    label("Proportional residual error, plasma betamethasone; mixture component not reported (fraction)") # Results p. 298; value not in Table 3

    # ---- Cortisol indirect-response PD (Table 6) ----
    lkin <- log(16.0)
    label("Zero-order cortisol production rate Kin (ng/(mL*h))") # Table 6: Kin = 16.0 +/- 3.15 (CV 19.7%)
    lkout <- log(0.325)
    label("First-order cortisol loss rate Kout (1/h)") # Table 6: Kout = 0.325 +/- 0.02 (CV 4.85%)
    lic50 <- log(0.04)
    label("Betamethasone concentration for 50% inhibition of cortisol production IC50 (ng/mL)") # Table 6: IC50 = 0.04 +/- 0.01 (CV 27.0%)
    imax <- fixed(1)
    label("Maximal inhibition of cortisol production Imax (fraction)") # Table 6: Imax = 1.0 (fixed)
    gamma <- fixed(1)
    label("Sigmoidicity Hill exponent for cortisol inhibition (unitless)") # Table 6: Gamma = 1.0 (fixed)

    # Table 6 'omega^2' column reads as the CV as a fraction on 2 of 3 rows
    # (0.380 = 38.0%, 0.932 = 93.1%) and Kout's 0.380 duplicates Kin's while
    # contradicting its own 7.76%. The BSV% column via omega^2 = log(CV^2 + 1)
    # reproduces Supplementary Figure 3's individual cortisol curves; see Errata.
    etalkin ~ 0.1349 # Table 6 BSV Kin 38.0% -> log(0.38^2 + 1) = 0.1349
    etalkout ~ 0.00600 # Table 6 BSV Kout 7.76% -> log(0.0776^2 + 1) = 0.00600
    etalic50 ~ 0.6242 # Table 6 BSV IC50 93.1% -> log(0.931^2 + 1) = 0.6242

    # Results (p. 301): 'power residual error'. Table 6 prints Stdev0 = 1.59 and
    # no exponent; Phoenix NLME's built-in Power default (0.5) matches Supp Fig 3.
    propSd_cortisol <- 1.59
    label("Power residual error coefficient, plasma cortisol (ng/mL^0.5)") # Table 6: Stdev0 = 1.59 +/- 0.06 (CV 3.87%)
    powExp_cortisol <- fixed(0.5)
    label("Power residual error exponent, plasma cortisol (unitless)") # Phoenix NLME Power default; not printed in Table 6
  })

  model({
    # Per-kilogram volumes and clearances scale linearly with body weight.
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc) * WT
    vp <- exp(lvp + etalvp) * WT
    vp2 <- exp(lvp2 + etalvp2) * WT
    cl <- exp(lcl + etalcl) * WT
    q <- exp(lq + etalq) * WT
    q2 <- exp(lq2 + etalq2) * WT

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # IM depot (dose in mg of BTM-PA) -> central plasma, three-compartment
    # disposition with elimination from central.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central -
      k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # mg/L -> ng/mL
    Cc <- 1000 * central / vc

    # Cortisol indirect response: inhibition of zero-order production by
    # betamethasone (Cc, ng/mL). Imax and gamma fixed to 1.
    kin <- exp(lkin + etalkin)
    kout <- exp(lkout + etalkout)
    ic50 <- exp(lic50 + etalic50)
    inh <- imax * Cc^gamma / (ic50^gamma + Cc^gamma)
    cortisol(0) <- kin / kout
    d/dt(cortisol) <- kin * (1 - inh) - kout * cortisol

    Cc ~ add(addSd) + prop(propSd)
    cortisol ~ pow(propSd_cortisol, powExp_cortisol)
  })
}
