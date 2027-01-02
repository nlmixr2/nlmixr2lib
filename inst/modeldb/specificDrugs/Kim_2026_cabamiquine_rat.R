Kim_2026_cabamiquine_rat <- function() {
  description <- paste0(
    "Preclinical (rat, pregnant Sprague-Dawley dams). Two-compartment ",
    "population PK model for cabamiquine (free base) with first-order ",
    "absorption and linear elimination, fitted to whole-blood ",
    "toxicokinetic data from the rat embryo-fetal development (EFD) study ",
    "of Kim 2026. Parameters (Supplementary Table S9) are apparent ",
    "(per relative bioavailability) and weight-normalised (per kg): ",
    "CL/F 1.24 L/h/kg, Vc/F 29 L/kg, Q/F 43.8 L/h/kg, Vp/F 55.9 L/kg, ",
    "ka 1.04 1/h, with relative bioavailability fixed to 1. Doses are ",
    "given in mg/kg and the concentration Cc is therefore in mg/L ",
    "(= ug/mL; the paper tabulates ng/mL, i.e. Cc x 1000). The 30 % ",
    "interindividual variability placed on CL, F and Q was an assumption ",
    "for the paper's simulation bands, not an estimate (see the vignette ",
    "Assumptions and deviations). The companion rat pyronaridine model is ",
    "Kim_2026_pyronaridine_rat; the human exposure simulations reused the ",
    "published cabamiquine model of Courlet 2023, which is not packaged ",
    "here."
  )
  reference <- paste(
    "Kim W, Cho GS, Gado A, Baeurle THH, Karimi H, Venezia F, Oeuvray C,",
    "Spangenberg T, Wicha SG, Demarta-Gatsi C. Developmental Toxicity Study",
    "for the Antimalarial Drug Combination Cabamiquine-Pyronaridine Using a",
    "Translational Approach. Birth Defects Res. 2026;118(1):e70105.",
    "doi:10.1002/bdr2.70105. PMCID PMC13624371.",
    "Parameter estimates from Supplementary Table S9.",
    sep = " "
  )
  vignette <- "Kim_2026_cabamiquine_pyronaridine"

  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "mg/L"
  )

  compartmentData <- list(
    depot = list(analyte = "cabamiquine", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cabamiquine", units = "mg/kg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "cabamiquine", units = "mg/kg", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "rat (pregnant Sprague-Dawley dam)",
    n_subjects = 18L,
    n_studies = 1L,
    n_observations = "3 toxicokinetic animals per dose group sampled pre-dose and at ~0.5, 1, 3, 6 and 24 h post-dose on GD6 and GD16 (Kim 2026 Toxicokinetics)",
    disease_state = "healthy pregnant rats dosed during organogenesis (GD6-GD17)",
    dose_range = "cabamiquine free base 24 or 80 mg/kg every other day by oral gavage (Table 2, Groups 2, 4 and 5)",
    regions = "Not reported (GLP EFD study)",
    notes = paste0(
      "Cabamiquine was administered by oral gavage every other day from ",
      "gestation day 6 to 17. Whole-blood concentrations were measured by ",
      "LC-MS/MS (Labcorp-Madison Bioanalytical). Both compounds showed ",
      "dose-proportional systemic exposure and accumulation on repeated ",
      "dosing (cabamiquine AUC accumulation ratio up to 2.49; Table 5). ",
      "The model was fitted in Berkeley Madonna 10.6; 95 % confidence ",
      "intervals were derived by profile likelihood (Kreutz 2013)."
    )
  )

  ini({
    # Structural parameters from Kim 2026 Supplementary Table S9. All are
    # apparent (per relative bioavailability Fabs0) and weight-normalised
    # (per kg). Values were estimated in Berkeley Madonna with
    # profile-likelihood 95 % CIs; they are not fixed except Fabs0.
    lka <- log(1.04)
    label("First-order absorption rate constant ka (1/h)") # Kim 2026 Table S9, ka = 1.04 [0.72 - 5.5]

    lcl <- log(1.24)
    label("Apparent clearance CL/F (L/h/kg)") # Kim 2026 Table S9, CL = 1.24 [1.147 - 1.35]

    lvc <- log(29)
    label("Apparent central volume Vc/F (L/kg)") # Kim 2026 Table S9, Vc = 29 [15.3 - 34.8]

    lq <- log(43.8)
    label("Apparent intercompartmental clearance Q/F (L/h/kg)") # Kim 2026 Table S9, Q1 = 43.8 [10.5 - 108.8]

    lvp <- log(55.9)
    label("Apparent peripheral volume Vp/F (L/kg)") # Kim 2026 Table S9, Vp1 = 55.9 [34.9 - 83.1]

    # Relative bioavailability fixed to 1 in the source fit.
    lfdepot <- fixed(log(1))
    label("Relative bioavailability F (fraction)") # Kim 2026 Table S9, Fabs0 = 1 (FIX)

    # Interindividual variability. Kim 2026 placed 30 % IIV on CL, F and Q
    # 'only ... for simulations' (Rat EFD section; Figures S4/S5 legends);
    # it was an assumed simulation input, not an estimate, so it is held
    # fixed here. Variance for a 30 % CV log-normal is log(1 + 0.30^2).
    etalcl ~ fixed(0.0861777)     # assumed 30% CV (Kim 2026, Figure S4 legend: 'IIV (30%) on CL, F and Q'); not estimated
    etalfdepot ~ fixed(0.0861777) # assumed 30% CV (Kim 2026, Figure S4 legend); not estimated
    etalq ~ fixed(0.0861777)      # assumed 30% CV (Kim 2026, Figure S4 legend); not estimated

    # Residual error was not tabulated for the rat PK fit (Figures S4/S5 show
    # mean-concentration fits and GOF plots only). Held at a small
    # proportional value so typical-value simulation is well posed.
    propSd <- fixed(0.1)
    label("Proportional residual error (fraction)") # not reported in Kim 2026 (Table S9 gives structural estimates and profile-likelihood CIs only); see vignette Assumptions and deviations
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot + etalfdepot)

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
