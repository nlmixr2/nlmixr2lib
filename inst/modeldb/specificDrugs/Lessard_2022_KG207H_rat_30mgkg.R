Lessard_2022_KG207H_rat_30mgkg <- function() {
  description <- paste(
    "Preclinical (rat). Two-compartment serum PK model of KG207-H (FC5(H3)-hFc-ABP), a",
    "blood-brain-barrier-crossing fusion protein of the humanised single-domain",
    "antibody FC5, a human IgG1 Fc fragment and an amyloid-beta oligomer-binding",
    "peptide, after a single 30 mg/kg intravenous bolus (lateral tail vein).",
    "Fitted by the authors in WinNonlin to the naive-pooled serum concentrations",
    "of this one dose group (Lessard 2022 Table I, 'Rat, 30 mg/kg' column), with",
    "first-order elimination from central. Volumes and clearances are per kg",
    "body weight. No between-animal variability was estimated and no residual",
    "error was reported, so the model is typical-value only. CSF KG207-H and CSF",
    "amyloid-beta were analysed only by NCA in the paper and are not modelled.",
    "Sibling dose groups from the same paper: Lessard_2022_KG207H_rat_15mgkg, Lessard_2022_KG207H_dog_5mgkg, Lessard_2022_KG207H_dog_20mgkg, Lessard_2022_KG207H_dog_50mgkg.",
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
  # The rat dose is an intravenous bolus (Methods, PK Analysis: 'bolus for rat').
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
    species = "rat (Wistar, male)",
    n_subjects = 4L,
    n_studies = 1L,
    age_range = "4-6 weeks",
    weight_range = "190-230 g",
    sex_female_pct = 0,
    disease_state = "Healthy wild-type rats (endogenous amyloid-beta, no amyloid pathology)",
    dose_range = "30 mg/kg KG207-H single intravenous bolus via the lateral tail vein",
    regions = "Canada (National Research Council, Human Health Therapeutics Research Centre)",
    notes = paste(
      "Four rats per dose group (Methods, In Vivo PK Experiments). Serum sampled",
      "from the tail vein at 0.5, 1, 2, 6, 24, 48, 72, 96, 168, 240 and 336 h; CSF from the cisterna magna at",
      "6, 24, 48, 72 and 168 h. KG207-H in serum and CSF quantified by multiplexed",
      "nanoLC-SRM mass spectrometry (LLOQ 0.02 nmol/mL serum, 0.1 nM CSF). The",
      "serum data of the group were analysed as a naive pool in WinNonlin 8.3.",
      sep = " "
    )
  )

  ini({
    # Lessard 2022 Table I, 'Rat, 30 mg/kg' column: estimate (%CV) of the
    # two-compartment WinNonlin fit to the naive-pooled serum data of this
    # dose group (Methods, PK Analysis). Parameterised as the paper reports
    # it: CL, CLD, V1 and V2.
    lcl <- log(3.6)
    label("Total body clearance CL (mL/h/kg)")
    # Table I, row 'CL' = 3.6 mL/hr./kg (CV 1.5%)

    lq <- log(7.4)
    label("Intercompartmental clearance CLD (mL/h/kg)")
    # Table I, row 'CLD' = 7.4 mL/hr./kg (CV 7.1%)

    lvc <- log(116)
    label("Central volume of distribution V1 (mL/kg)")
    # Table I, row 'V1' = 116 mL/kg (CV 2.6%)

    lvp <- log(293)
    label("Peripheral volume of distribution V2 (mL/kg)")
    # Table I, row 'V2' = 293 mL/kg (CV 3.7%)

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
