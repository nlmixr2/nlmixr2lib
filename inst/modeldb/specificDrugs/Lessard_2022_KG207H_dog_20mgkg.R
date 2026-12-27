Lessard_2022_KG207H_dog_20mgkg <- function() {
  description <- paste(
    "Preclinical (beagle dog). Two-compartment serum PK model of KG207-H (FC5(H3)-hFc-ABP), a",
    "blood-brain-barrier-crossing fusion protein of the humanised single-domain",
    "antibody FC5, a human IgG1 Fc fragment and an amyloid-beta oligomer-binding",
    "peptide, after a single 20 mg/kg short intravenous infusion (5-7 min, cephalic catheter).",
    "Fitted by the authors in WinNonlin to the naive-pooled serum concentrations",
    "of this one dose group (Lessard 2022 Table I, 'Dog, 20 mg/kg' column), with",
    "first-order elimination from central. Volumes and clearances are per kg",
    "body weight. No between-animal variability was estimated and no residual",
    "error was reported, so the model is typical-value only. CSF KG207-H and CSF",
    "amyloid-beta were analysed only by NCA in the paper and are not modelled.",
    "Sibling dose groups from the same paper: Lessard_2022_KG207H_rat_15mgkg, Lessard_2022_KG207H_rat_30mgkg, Lessard_2022_KG207H_dog_5mgkg, Lessard_2022_KG207H_dog_50mgkg.",
    sep = " "
  )
  reference <- paste(
    "Lessard E, Rennie K, Haqqani A, Ling B, Whitfield J, Paradis A, Araujo J,",
    "Yoganathan N, Gillard J, Stanimirovic D, Chakravarthy B. Pharmacokinetics and Pharmacodynamic Effect of a Blood-Brain",
    "Barrier-Crossing Fusion Protein Therapeutic for Alzheimer's Disease in Rat",
    "and Dog. Pharm Res. 2022;39(7):1497-1507. doi:10.1007/s11095-022-03285-z.",
    sep = " "
  )
  vignette <- "Lessard_2022_KG207H"

  # Table I reports volumes in mL/kg, clearances in mL/h/kg and concentrations
  # in nmol/mL. Doses are given in mg/kg, so compartment amounts are mg/kg and
  # central/vc is mg/mL; the model converts to nmol/mL with the 87.7 kDa
  # molecular weight stated in Results.
  units <- list(time = "h", dosing = "mg/kg", concentration = "nmol/mL")
  # The dog dose was a short infusion (Methods, PK Analysis: 'short
  # infusion for dog'; Beagle Dog Study: 5-7 min plus saline flush); give
  # it as an infusion into central with the duration in hours.
  dosing <- "central"

  compartmentData <- list(
    central = list(
      analyte = "KG207-H",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "KG207-H",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "beagle dog (aged, 7-13 years)",
    n_subjects = 4L,
    n_studies = 1L,
    age_range = "7-13 years (all 16 dogs of the study)",
    sex_female_pct = 68.75,
    disease_state = "Healthy middle-aged and older beagle dogs (a model of sporadic age-related cerebral amyloid-beta accumulation)",
    dose_range = "20 mg/kg KG207-H single short intravenous infusion over about 5-7 min, followed by a 1-3 mL saline flush",
    regions = "Canada (InterVivo Solutions, Ontario)",
    notes = paste(
      "Sixteen dogs (5 male, 11 female; the sex percentage is for the whole study)",
      "were split into four groups of four matched on age, body weight and sex",
      "and given PBS or KG207-H 5, 20 or 50 mg/kg (Methods, Beagle Dog Study);",
      "Figure 4 reports n = 3-4 per group. Body weights were not reported. Serum",
      "sampled before dosing and at 0.25, 0.5, 1, 2, 4 and 8 h and 1, 2, 3, 4, 7,",
      "8, 9 and 14 days; CSF at 2, 4 and 8 h and 1, 2, 3, 4, 7, 8 and 14 days.",
      "Serum KG207-H measured by sandwich ELISA (cross-checked against nanoLC-SRM",
      "on a subset), CSF by nanoLC-SRM. The serum data of the group were analysed",
      "as a naive pool in WinNonlin 8.3.",
      sep = " "
    )
  )

  ini({
    # Lessard 2022 Table I, 'Dog, 20 mg/kg' column: estimate (%CV) of the
    # two-compartment WinNonlin fit to the naive-pooled serum data of this
    # dose group (Methods, PK Analysis). Parameterised as the paper reports
    # it: CL, CLD, V1 and V2.
    lcl <- log(2.4)
    label("Total body clearance CL (mL/h/kg)")
    # Table I, row 'CL' = 2.4 mL/hr./kg (CV 5.3%)

    lq <- log(2.2)
    label("Intercompartmental clearance CLD (mL/h/kg)")
    # Table I, row 'CLD' = 2.2 mL/hr./kg (CV 25%)

    lvc <- log(62)
    label("Central volume of distribution V1 (mL/kg)")
    # Table I, row 'V1' = 62 mL/kg (CV 8.4%)

    lvp <- log(104)
    label("Peripheral volume of distribution V2 (mL/kg)")
    # Table I, row 'V2' = 104 mL/kg (CV 15%)

    # The WinNonlin weighting scheme and residual magnitude are not reported.
    # A proportional SD is carried at zero so the model is simulable; typical
    # values are unaffected.
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    cl <- exp(lcl)
    q <- exp(lq)
    vc <- exp(lvc)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment model with first-order elimination from central
    # (Methods, PK Analysis).
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Results: molecular weight of KG207-H 87.7 kDa. (mg/kg) / (mL/kg) = mg/mL;
    # mg/mL * 1e6 / (87700 g/mol) = nmol/mL.
    mw <- 87700
    Cc <- central / vc * 1e6 / mw
    Cc ~ prop(propSd)
  })
}
