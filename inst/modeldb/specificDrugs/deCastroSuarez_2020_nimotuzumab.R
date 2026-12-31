deCastroSuarez_2020_nimotuzumab <- function() {
  description <- "Semi-mechanistic two-compartment QSS TMDD population PK model for nimotuzumab (anti-EGFR humanized IgG1) in adults with autosomal dominant polycystic kidney disease (Castro-Suarez 2020); EGFR binding represented in both central (Rtot) and peripheral (Rtotp) compartments under quasi-steady-state, plus a turnover mediator that stimulates non-specific clearance via a sigmoid Emax of free central nimotuzumab."
  reference <- paste(
    "de Castro-Suarez N, Trame MN, Ramos-Suzarte M, Davalos JM,",
    "Bacallao-Mendez",
    "RA, Maceo-Sinabele AR, Mangas-Sanjuan V, Reynaldo-Fernandez G,",
    "Rodriguez-Vera L. Semi-Mechanistic Pharmacokinetic Model to Guide the",
    "Dose Selection of Nimotuzumab in Patients with Autosomal Dominant",
    "Polycystic Kidney Disease. Pharmaceutics. 2020;12(12):1147.",
    "doi:10.3390/pharmaceutics12121147.",
    sep = " "
  )
  vignette <- "deCastroSuarez_2020_nimotuzumab"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  compartmentData <- list(
    central = list(analyte = "nimotuzumab", units = "mg", specimen = "plasma", verified = FALSE),
    peripheral1 = list(analyte = "nimotuzumab", units = "mg", specimen = "plasma", verified = FALSE),
    effect = list(analyte = "EGFR binding", units = "mg", specimen = "not applicable", verified = FALSE)
  )

  covariateData <- list(
    DOSE = list(
      description = "Subject's assigned single IV infusion dose level (50, 100, 200, or 400 mg in the original trial; vignette also extrapolates to 800 and 1200 mg)",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "Used as a binary indicator for the 50 mg cohort only: V1 = exp(lvc + etalvc) * (1 - 0.53 * (DOSE == 50)) reproduces Castro-Suarez 2020 Table 2 row 'V1 change (D = 50 mg) [%] = 53'. Direction (decrease vs increase) is not stated in the paper text and is taken as a 53% DECREASE in V1 for the 50 mg cohort based on visual inspection of Figure 4A; see vignette Errata. Constant per subject across all observations.",
      source_name = "Dose"
    )
  )

  population <- list(
    n_subjects = 20L,
    n_observations = 422L,
    n_studies = 1L,
    age_range = "21-61 years (median 42; mean 39, SD 11)",
    age_median = "42 years",
    weight_range = "approx 38-94 kg (median 65.7; mean 66.98, SD 14.69)",
    weight_median = "65.7 kg",
    height_median = "163.5 cm (mean 163.60, SD 8.99)",
    bsa_median = "1.70 m^2 (mean 1.72, SD 0.21)",
    serum_creatinine_median = "0.72 mg/dL (mean 0.77, SD 0.14)",
    crcl_median = "105.7 mL/min/1.73 m^2 (mean 103.43, SD 22.63)",
    tkv_mean = "Men 822.18 mL (SD 486.22; median 678.85). Women 924.14 mL (SD 404.27; median 846.55).",
    tcv_mean = "339.93 mL (SD 201.19; median 310.3)",
    sex_female_pct = 70,
    race_ethnicity = c(Caucasian = 75, AfroAmerican = 5, Other = 20),
    disease_state = "Adult patients with autosomal dominant polycystic kidney disease (ADPKD); inclusion required GFR >= 50 mL/min/1.73 m^2 and urinary protein excretion < 1 g/24 h.",
    dose_range = "Single 30-min IV infusion at one of four fixed doses: 50, 100, 200, or 400 mg (n=5 per cohort; total n=20).",
    regions = "Single-center Cuban phase I clinical trial (Cuban National Regulatory Agency CECMED 442/05.014.08-B); demographics from Castro-Suarez 2020 Table 1.",
    notes = "All 422 serum nimotuzumab concentrations were quantifiable (none below LOQ). Concentrations measured by ELISA capturing nimotuzumab via recombinant EGFR extracellular domain. Covariate search (body weight, height, age, BSA, CrCL, serum creatinine, total kidney volume, total cyst volume, sex, race) found no covariate statistically significant on any PK parameter; the model is therefore reported without covariate effects."
  )

  paper_specific_parameters <- c("lperipheral1_receptor_total")

  ini({
    # Structural PK parameters - Castro-Suarez 2020 Table 2 (final model). Reference body weight 65 kg.
    lcl    <- log(9.64e-3); label("Linear (non-target-mediated) clearance CL at typical mediator A3 = 1 (L/h)") # Castro-Suarez 2020 Table 2: CL = 9.64e-3 L/h
    lvc    <- log(2.63);    label("Apparent central volume of distribution V1 (L)")                               # Castro-Suarez 2020 Table 2: V1 = 2.63 L; dose-dependent shift for 50 mg cohort applied in model() as V1 * (1 - 0.53 * (DOSE == 50)) (see vignette Errata for V1 x 0.47-for-DOSE==50 rationale)
    lq     <- log(2.88e-2); label("Inter-compartmental clearance Q (L/h)")                                       # Castro-Suarez 2020 Table 2: Q = 2.88e-2 L/h
    lvp    <- log(9.92e-3); label("Apparent peripheral volume of distribution V2 (L)")                            # Castro-Suarez 2020 Table 2: V2 = 9.92e-3 L

    # QSS TMDD parameters - shared Kss in both compartments, separate Rtot / Rtotp.
    lkss   <- log(15.5);    label("Quasi-steady-state binding constant of nimotuzumab to EGFR, Kss (mg/L)")        # Castro-Suarez 2020 Table 2: Kss = 15.5 mg/L
    lkint  <- log(4.94e-3); label("First-order internalization rate of nimotuzumab-EGFR complex, kint (1/h)")     # Castro-Suarez 2020 Table 2: kint = 4.94e-3 1/h
    ltarget_total  <- log(1.05e-2); label("Apparent EGFR concentration in central compartment, Rtot (mg/L)")              # Castro-Suarez 2020 Table 2: Rtot = 1.05e-2 mg/L
    lperipheral1_receptor_total <- log(956);     label("Apparent EGFR concentration in peripheral compartment, Rtotp (mg/L)")          # Castro-Suarez 2020 Table 2: Rtotp = 956 mg/L

    # Mediator turnover parameters - sigmoid Emax stimulation of non-specific CL by free central nimotuzumab.
    # Hill coefficient gamma is fixed at 1 (it appears in equation (3) of the paper but is absent from
    # Table 2; the maintainers confirmed gamma = 1, reducing the sigmoid to a hyperbolic Emax). With A3(0) = 1,
    # ksyn = kout * A3(0) = kout so kin and kout share the same value.
    lkout  <- log(1.33e-2); label("First-order degradation rate of mediator, kout; kin = kout x A3(0) = kout (1/h)") # Castro-Suarez 2020 Table 2: kout = 1.33e-2 1/h
    lsmax  <- log(3.18);    label("Maximal stimulation of non-specific CL by mediator, Smax (unitless)")          # Castro-Suarez 2020 Table 2: Smax = 3.18
    lec50_mediator_synthesis   <- log(8.57);    label("Free nimotuzumab concentration achieving half of Smax, S50 (mg/L)")             # Castro-Suarez 2020 Table 2: S50 = 8.57 mg/L

    # Inter-individual variability - statistically significant only on Rtotp and Kout. Exponential
    # (log-normal) IIV. omega^2 = log(CV^2 + 1):
    #   135% CV -> omega^2 = log(1.35^2 + 1) = 1.0376
    #   197% CV -> omega^2 = log(1.97^2 + 1) = 1.5853
    etalperipheral1_receptor_total ~ log(1 + 1.35^2)  # Castro-Suarez 2020 Table 2: Rtotp IIV 135% CV (eta-shrinkage 14%)
    etalkout  ~ 1.5853  # Castro-Suarez 2020 Table 2: Kout  IIV 197% CV (eta-shrinkage 21%)

    # Residual error: additive on the log-transformed observations, reported
    # as 48% (RSE 4%), used as the SD on the log scale.
    expSd <- 0.48; label("Residual SD on the log scale (unitless)") # Castro-Suarez 2020 Table 2: additive residual on log scale, 48%
  })

  model({
    # Individual PK parameters. Only Rtotp and Kout carry IIV per the published final model.
    cl    <- exp(lcl)
    # Dose-dependent V1 shift for the 50 mg cohort - Castro-Suarez 2020 Table 2 row
    # "V1 change (D = 50 mg) [%] = 53". Direction (decrease) is the maintainers'
    # interpretation of Figure 4A (faster early decline at 50 mg); see vignette Errata.
    vc    <- exp(lvc) * (1 - 0.53 * (DOSE == 50))
    q     <- exp(lq)
    vp    <- exp(lvp)
    kss   <- exp(lkss)
    kint  <- exp(lkint)
    target_total  <- exp(ltarget_total)
    peripheral1_receptor_total <- exp(lperipheral1_receptor_total + etalperipheral1_receptor_total)
    kout  <- exp(lkout  + etalkout)
    smax  <- exp(lsmax)
    ec50_mediator_synthesis   <- exp(lec50_mediator_synthesis)

    # kin from steady-state condition on the mediator (Castro-Suarez 2020 §2.3, equation (3) initial
    # conditions): A3(0) = 1 and dA3/dt = 0 at baseline imply kin = kout * A3(0) = kout.
    kin <- kout

    # Initial mediator (effect) state (dimensionless; baseline = 1 per paper). The canonical
    # nlmixr2lib compartment name "effect" is used for the indirect-response turnover species the
    # paper calls A3 / "mediator"; its level multiplies the linear CL term in central.
    # central and peripheral1 default to 0.
    effect(0) <- 1

    # ---- QSS TMDD: solve free nimotuzumab concentration in each compartment ----
    # Total drug concentration in the central / peripheral compartments (mg/L = ug/mL):
    #   ctot = Atotal / V
    # Free concentration cfree solves: ctot = cfree + R * cfree / (Kss + cfree), giving the closed form
    #   cfree = 0.5 * ((ctot - R - Kss) + sqrt((ctot - R - Kss)^2 + 4 * Kss * ctot))
    # which is the standard QSS-TMDD algebraic free-drug solution (Gibiansky et al. 2008).
    Cc_total <- central / vc
    disc1 <- Cc_total - target_total - kss
    Cc_unbound   <- 0.5 * (disc1 + sqrt(disc1 * disc1 + 4 * kss * Cc_total))

    peripheral1_total <- peripheral1 / vp
    disc2 <- peripheral1_total - peripheral1_receptor_total - kss
    peripheral1_unbound   <- 0.5 * (disc2 + sqrt(disc2 * disc2 + 4 * kss * peripheral1_total))

    # Internalized (bound) drug amount in central compartment, used by the kint elimination term.
    central_bound <- vc * target_total * Cc_unbound / (kss + Cc_unbound)

    # ---- ODEs (Castro-Suarez 2020 equations (1)-(3)) ----
    # central tracks the TOTAL nimotuzumab amount in central compartment (mg); the dose enters here.
    # Linear elimination is on free drug, modulated by the mediator state A3 (=effect compartment).
    # Distribution between central <-> peripheral is on FREE drug only.
    # kint elimination is on the bound complex amount in central; no kint elimination from peripheral
    # (paper §2.3: "No elimination process of the complex was assumed from the peripheral compartment").
    d/dt(central)     <- -cl * effect * Cc_unbound - q * Cc_unbound + q * peripheral1_unbound - kint * central_bound
    d/dt(peripheral1) <-  q * Cc_unbound - q * peripheral1_unbound

    # Mediator (effect): zero-order synthesis kin stimulated by a sigmoid Emax of free central drug
    # (gamma fixed at 1 -> hyperbolic Emax), and first-order degradation by kout.
    d/dt(effect)      <-  kin * (1 + smax * Cc_unbound / (ec50_mediator_synthesis + Cc_unbound)) - kout * effect

    # Observation: total nimotuzumab concentration in serum (free + EGFR-bound), measured by the
    # receptor-binding ELISA. Total = ctot1 by construction of the QSS solution.
    Cc <- Cc_total
    Cc ~ lnorm(expSd)
  })
}
