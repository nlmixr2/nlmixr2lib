LeBihan_2016_act451840_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, female NMRI). One-compartment oral pharmacokinetic",
    "model with saturable Michaelis-Menten absorption and linear elimination",
    "for whole-blood ACT-451840 (Le Bihan 2016, Table 3). Fitted by naive",
    "pooling in Phoenix WinNonlin 6.3 to composite blood concentration-time",
    "profiles from healthy female NMRI mice dosed orally in corn oil at 10,",
    "100, and 300 mg/kg (n = 4 mice per dose, 12 mice total) and used to",
    "predict blood exposure across all 17 single- and triple-dose regimens",
    "of the Plasmodium berghei efficacy study (Figure 6 and S2 Tab).",
    "Parameters are weight-normalized per kg body weight (V/F = 4.3 L/kg,",
    "CL/F = 2.4 L/h/kg, Vmax = 21 mg/h/kg, Km = 64 mg/kg), correcting three",
    "unit print errors in Table 3 ('L/h', 'ug/h/kg', and 'ug/mL') that are",
    "uniquely verified against all 17 predicted Cmax, Tmax, and AUC values",
    "in Figure 6 and S2 Tab (matching within 0.3-1.8%, the 2-significant-",
    "digit rounding of Table 3). Deterministic typical-value model: no",
    "inter-individual variability or residual-error SD was reported, so",
    "propSd is held at 0. Companion AUC-driven pharmacodynamic Emax models",
    "from Table 4 are packaged as LeBihan_2016_act451840_mouse_survival and",
    "LeBihan_2016_act451840_mouse_activity."
  )
  reference <- paste(
    "Le Bihan A, de Kanter R, Angulo-Barturen I, et al. (2016).",
    "Characterization of Novel Antimalarial Compound ACT-451840: Preclinical",
    "Assessment of Activity and Dose-Efficacy Modeling.",
    "PLoS Med. 2016;13(10):e1002138.",
    "doi:10.1371/journal.pmed.1002138. PMID: 27701420. PMCID: PMC5049785.",
    sep = " "
  )
  vignette <- "LeBihan_2016_act451840_mouse"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ng/mL"
  )

  compartmentData <- list(
    depot = list(
      analyte = "ACT-451840",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ACT-451840",
      units = "mg/kg",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (NMRI, female)",
    n_subjects = 12L,
    n_studies = 1L,
    sex_female_pct = 100,
    disease_state = "Healthy female NMRI mice for PK model fitting (confirmed unchanged in Plasmodium berghei ANKA-infected female NMRI mice, S3 Fig)",
    dose_range = "10, 100, and 300 mg/kg single oral gavage in corn oil (n = 4 mice per dose); simulated across 3-300 mg/kg single-dose and 3-day q.d./b.i.d. regimens",
    regions = "Switzerland (Actelion Pharmaceuticals, Allschwil; Swiss TPH, Basel)",
    sampling = paste(
      "Composite serial blood sampling: 0.5, 2, 4, and 8 h from 2 mice and",
      "1, 3, 6, and 24 h from 2 other mice per dose (4 mice per dose);",
      "whole-blood ACT-451840 quantified by LC-MS/MS after protein",
      "precipitation (Methods, Pharmacokinetic Studies). Blood-to-plasma",
      "ratio measured in human whole blood was 0.6 (S3 Text)."
    ),
    notes = paste(
      "Model fitted by naive pooling in Phoenix WinNonlin 6.3 to the 10,",
      "100, and 300 mg/kg healthy-mouse blood profiles (Table 2 and S3 Fig).",
      "Infected-mouse check samples at 1, 4, and 24 h after the first dose of",
      "triple-dose regimens (15 and 30 mg/kg b.i.d.; 30, 50, 100, and",
      "300 mg/kg q.d.; n = 3 per timepoint and dose) showed no significant",
      "difference from healthy mice (S3 Fig)."
    )
  )

  ini({
    # Table 3 ('Parameter estimation of the mouse pharmacokinetic model'):
    # one-compartment oral PK model with saturable Michaelis-Menten absorption,
    # fitted by naive pooling in Phoenix WinNonlin 6.3. All parameters are
    # apparent (X/F) and weight-normalized per kg body weight.
    lvc <- log(4.3)
    label("Apparent central volume of distribution V/F (L/kg)") # Table 3: 'Volume of distribution/bioavailability (L/kg)' = 4.3

    lcl <- log(2.4)
    label("Apparent oral clearance CL/F (L/h/kg)") # Table 3: 'Clearance/bioavailability (L/h)' = 2.4; printed unit L/h is a typo for L/h/kg (Dose/AUC = 2.4 L/h/kg across all 17 regimens in Fig 6 and S2 Tab)

    lvmax <- log(21)
    label("Maximum oral absorption rate Vmax (mg/h/kg)") # Table 3: 'Max Absorption (ug/h/kg)' = 21; printed unit ug/h/kg is a 1000-fold typo for mg/h/kg (verified against all 17 regimens in Fig 6 and S2 Tab)

    lkm <- log(64)
    label("Depot amount at half-maximal absorption rate Km (mg/kg)") # Table 3: 'Concentration at half the maximal absorption (ug/mL)' = 64; printed unit ug/mL is a typo for depot amount in mg/kg (verified against all 17 regimens in Fig 6 and S2 Tab)

    # Residual error: Phoenix WinNonlin naive-pooled fit; no residual SD
    # reported in Le Bihan 2016, so propSd is held at 0.
    propSd <- fixed(0)
    label("Proportional residual error; not reported in Le Bihan 2016 (fraction)") # Le Bihan 2016 reports no residual error magnitude
  })

  model({
    # 1. Structural PK parameters (deterministic; no IIV reported)
    vc <- exp(lvc)
    cl <- exp(lcl)
    vmax <- exp(lvmax)
    km <- exp(lkm)

    # 2. Micro-constant
    kel <- cl / vc

    # 3. One-compartment PK ODEs with saturable Michaelis-Menten absorption
    #    (depot and central amounts in mg/kg; time in h)
    d/dt(depot) <- -vmax * depot / (km + depot)
    d/dt(central) <- vmax * depot / (km + depot) - kel * central

    # 4. Whole-blood concentration: (mg/kg) / (L/kg) = mg/L = ug/mL; * 1000 -> ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
