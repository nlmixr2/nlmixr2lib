Greene_2020_ketoprofen_trout_iv <- function() {
  description <- paste(
    "Preclinical (rainbow trout).",
    "One-compartment population PK model for racemic ketoprofen in",
    "aquaculture-raised rainbow trout (Oncorhynchus mykiss) following a",
    "single 3 mg/kg intravenous (IV) bolus injection (Greene 2020, Table 1,",
    "IV route). Fitted in Phoenix NLME v8.4 in micro-constant form (V, Ke);",
    "inter-individual variability and residual error were estimated by the",
    "authors but not numerically reported, so this model encodes the",
    "published typical values with proportional residual SD fixed at zero.",
    "Per-kg normalisation: dosing in mg/kg over V in L/kg gives plasma",
    "concentrations directly in ug/mL (= mg/L). See sibling models",
    "Greene_2020_ketoprofen_trout_im (trout IM),",
    "Greene_2020_R_ketoprofen_tilapia and Greene_2020_S_ketoprofen_tilapia",
    "(Nile tilapia IM enantiomers).",
    sep = " "
  )
  reference <- paste(
    "Greene W, Mylniczenko ND, Storms T, Burns CM, Lewbart GA, Byrd L,",
    "Papich MG.",
    "Pharmacokinetics of Ketoprofen in Nile Tilapia (Oreochromis niloticus)",
    "and Rainbow Trout (Oncorhynchus mykiss).",
    "Front Vet Sci. 2020;7:585324.",
    "doi:10.3389/fvets.2020.585324.",
    sep = " "
  )
  vignette <- "Greene_2020_ketoprofen"

  # Per-kg normalisation: Table 1 reports theta_V in L/kg and dose in mg/kg,
  # so central amount is mg/kg and central / vc is mg/L == ug/mL.
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )

  compartmentData <- list(
    central = list(
      analyte = "ketoprofen",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "rainbow trout (Oncorhynchus mykiss)",
    n_subjects = 12L,
    n_studies = 1L,
    weight_range = "mean 819 g (IV group; range not reported)",
    disease_state = "Clinically healthy aquaculture-raised trout",
    dose_range = paste(
      "Single 3 mg/kg IV bolus of racemic ketoprofen",
      "(Ketofen 100 mg/mL injectable solution, Zoetis Inc.)"
    ),
    regions = "United States (John G. Shedd Aquarium, Chicago, Illinois)",
    water_temperature = "15 C",
    co_medication = "Tricaine methanesulfonate (MS-222) anesthesia at 100 mg/L for 3-5 min at each sampling session",
    notes = paste(
      "IV arm of 24 rainbow trout (12 IV, 12 IM) acclimated >= 30 days in",
      "floating baskets at 15 C. Sparse sampling via caudal tail vein: 6 fish",
      "sampled at 0, 0.5, 3, 12, 48, 96 h and 6 fish at 0, 1.5, 6, 24, 72 h.",
      "Total racemic ketoprofen quantified by non-chiral reverse-phase HPLC-UV",
      "at 258 nm (LLOQ 10 ng/mL, recovery 95%, intra/inter-assay CV < 10%).",
      "No adverse effects observed. See Greene 2020 Methods and Table 1."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Structural parameters -- Greene 2020 Table 1, 'IV route 3 mg/kg'
    # column. One-compartment single-bolus Phoenix NLME fit with primary
    # parameters theta_V (L/kg) and theta_Ke (1/h). Note that Table 1
    # rounds theta_V and theta_Ke to 2 decimal places (unrounded values
    # implied by Table 1 C0 = 24.07 ug/mL and t1/2 = 3.91 h are 0.1246
    # L/kg and 0.1773 1/h); the printed Table 1 estimates are encoded
    # verbatim here.
    # ------------------------------------------------------------------
    lvc <- log(0.12); label("Volume of distribution (L/kg)") # Table 1, IV route 3 mg/kg: theta_V = 0.12 L/kg
    lkel <- log(0.18); label("Elimination rate constant (1/h)") # Table 1, IV route 3 mg/kg: theta_Ke = 0.18 1/hr

    # ------------------------------------------------------------------
    # IIV and residual error -- Methods 'Pharmacokinetic Analysis' states
    # that exponential IIV and a residual intra-subject error term were
    # included in the Phoenix NLME fit (and Figure 1B plots individual
    # trajectories), but no numeric omega or sigma estimates are reported
    # anywhere in the paper or figures. No eta terms are included and
    # propSd is held at 0 rather than inventing variances.
    # ------------------------------------------------------------------
    propSd <- fixed(0); label("Proportional residual error; not reported (fraction)") # Methods describe residual error; numeric value not reported in Table 1
  })

  model({
    vc <- exp(lvc)
    kel <- exp(lkel)

    d/dt(central) <- -kel * central

    # mg/kg divided by L/kg gives mg/L == ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
