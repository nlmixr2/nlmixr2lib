Elhence_2022_isavuconazole <- function() {
  description <- paste(
    "Nonparametric population PK model for isavuconazole (dosed as the prodrug isavuconazonium",
    "sulfate) in children and adolescents receiving routine therapeutic drug monitoring for invasive",
    "fungal infection (Elhence 2022). Two compartments with a first-order oral absorption depot,",
    "parameterised in micro-constants: absorption (Ka) into a central compartment of volume V,",
    "first-order elimination (Ke) and bidirectional distribution (KCP central-to-peripheral, KPC",
    "peripheral-to-central). Body weight normalised to 70 kg scales V linearly and Ke, KCP and KPC",
    "with a fixed exponent of -0.25; Ka is not scaled. Intravenous doses are 1-h infusions into the",
    "central compartment and oral bioavailability is 1 (not estimated). DOSES ARE IN MG OF",
    "ISAVUCONAZONIUM SULFATE (the fitted data carried prodrug amounts; 372 mg isavuconazonium =",
    "200 mg isavuconazole) and concentrations are isavuconazole in mg/L, so V and CL = Ke * V are",
    "apparent values in prodrug-dose units. The model was fitted with the Pmetrics nonparametric",
    "adaptive grid (NPAG) algorithm, so between-subject variability is a DISCRETE joint distribution",
    "of 8 support points (Supplementary Table S1) rather than an omega matrix; the ini() values are",
    "the population medians of Table 1 and this file carries NO inter-individual variability. The",
    "vignette reproduces the nonparametric distribution from the published support points."
  )
  reference <- paste(
    "Elhence H, Mongkolrattanothai K, Mohandas S, Neely MN.",
    "Isavuconazole Pharmacokinetics and Pharmacodynamics in Children.",
    "Pharmaceutics. 2022;15(1):75. doi:10.3390/pharmaceutics15010075.",
    "Parameter values from Table 1; support points from Supplementary Table S1."
  )
  vignette <- "Elhence_2022_isavuconazole"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Measured weight, interpolated linearly between measurements within a subject",
        "(Methods 2.5). Normalised to a reference weight of 70 kg: V = V0 * (WT/70) and",
        "Ke, KCP, KPC = K0 * (WT/70)^-0.25 with both exponents fixed (Methods 2.5, Results 3.3).",
        "A fitted exponent on CL in the clearance parameterisation gave 0.72, so the theoretical",
        "allometric exponents were retained. Study population mean 50.9 kg (SD 26.8), range",
        "9.3-116.6 kg (Results 3.1)."
      ),
      source_name = "WT"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "isavuconazonium sulfate (dose-equivalent)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "isavuconazole (in isavuconazonium sulfate dose-equivalents)",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "isavuconazole (in isavuconazonium sulfate dose-equivalents)",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 26L,
    n_studies = 1L,
    age_range = "10.8 months to 20.3 years",
    age_mean = "12.7 years (SD 5.5)",
    weight_range = "9.3-116.6 kg",
    weight_mean = "50.9 kg (SD 26.8)",
    sex_female_pct = 26.9,
    race_ethnicity = "Not reported",
    disease_state = paste(
      "Paediatric inpatients receiving isavuconazole for proven (38%), probable (31%) or",
      "possible (31%) invasive fungal infection (EORTC criteria), mostly pulmonary (69%), with",
      "Candida, Aspergillus and Mucorales the main pathogens; underlying leukemia or lymphoma in",
      "the large majority."
    ),
    dose_range = paste(
      "Isavuconazonium sulfate IV (1-h infusion) or oral, about 10 mg/kg per dose (80% between",
      "9.7 and 10.6 mg/kg; range 5.9-11.3 mg/kg) capped at the adult 372 mg; loading every 8 h",
      "for 6 doses then once daily. 455 doses modelled, 33% oral."
    ),
    regions = "United States (single centre, Children's Hospital Los Angeles)",
    notes = paste(
      "Retrospective review of routine therapeutic drug monitoring, 1 January 2019 to",
      "31 May 2020; 45 serum concentrations (18 subjects with one sample), 64% troughs 20-25 h",
      "post-dose. Isavuconazole assayed by HPLC/MS/MS, linear range 0.10-10.0 ug/mL",
      "(Methods 2.4). 19 of 26 (73%) were male (Results 3.1)."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Population medians of the final nonparametric (NPAG) model, Table 1
    # 'Median (95% CI)' column. The suffix 0 in the Table 1 names (V0, Ke0,
    # KCP0, KPC0) marks the value for a 70-kg subject; Ka has no suffix and
    # is not weight-scaled. The 95% CI is the precision of the median, not
    # between-subject variability. The discrete joint distribution of the
    # 8 support points (Table S1) is transcribed in the vignette.
    # ------------------------------------------------------------------

    lka <- log(12.00)
    label("Absorption rate constant (1/h)") # Table 1, Ka median 12.00 (at the NPAG upper bound)

    lkel <- log(0.10)
    label("Elimination rate constant from central, 70 kg (1/h)") # Table 1, Ke0 median 0.10

    lvc <- log(45.50)
    label("Central volume of distribution, 70 kg, prodrug-dose units (L)") # Table 1, V0 median 45.50

    lk12 <- log(2.42)
    label("Central-to-peripheral rate constant, 70 kg (1/h)") # Table 1, KCP0 median 2.42

    lk21 <- log(0.51)
    label("Peripheral-to-central rate constant, 70 kg (1/h)") # Table 1, KPC0 median 0.51

    cov_wt_vc <- fixed(1)
    label("Allometric exponent of WT/70 on V (unitless)") # Results 3.3, fixed exponent 1

    cov_wt_k <- fixed(-0.25)
    label("Allometric exponent of WT/70 on Ke, KCP, KPC (unitless)") # Results 3.3, fixed exponent -0.25

    # ------------------------------------------------------------------
    # Residual error. Pmetrics weights each observation by the inverse
    # variance (lambda + SD)^-2 with the fixed assay polynomial
    # SD = C0 + C1 * c, C0 = C1 = 0.1, C2 = C3 = 0 (Methods 2.5). The SDs add
    # linearly, which is nlmixr2's combined1 form. The estimated additive
    # lambda is not reported, so the additive term carries C0 only.
    # ------------------------------------------------------------------

    addSd <- fixed(0.1)
    label("Additive residual SD (mg/L)") # Methods 2.5, assay polynomial C0 = 0.1 (lambda not reported)

    propSd <- fixed(0.1)
    label("Proportional residual SD (fraction)") # Methods 2.5, assay polynomial C1 = 0.1
  })

  model({
    # No eta terms: the source model is nonparametric, so between-subject
    # variability is the discrete support-point distribution of Table S1 and
    # cannot be written as an omega matrix.
    wtRatio <- WT / 70
    ka <- exp(lka)
    kel <- exp(lkel) * wtRatio^cov_wt_k
    k12 <- exp(lk12) * wtRatio^cov_wt_k
    k21 <- exp(lk21) * wtRatio^cov_wt_k
    vc <- exp(lvc) * wtRatio^cov_wt_vc

    # Oral doses enter the depot; IV doses are 1-h infusions into central.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg isavuconazonium sulfate / apparent volume in L gives
    # isavuconazole concentration in mg/L.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
