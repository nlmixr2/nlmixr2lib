Greene_2020_ketoprofen_trout_im <- function() {
  description <- paste(
    "Preclinical (rainbow trout).",
    "One-compartment population PK model for racemic ketoprofen in",
    "aquaculture-raised rainbow trout (Oncorhynchus mykiss) following a",
    "single 3 mg/kg intramuscular (IM) injection (Greene 2020, Table 1,",
    "IM route). Fitted in Phoenix NLME v8.4 as a single-bolus apparent",
    "one-compartment model in micro-constant form (V/F, Ke) with no",
    "absorption rate constant (confirmed by Methods, Table 1 secondary",
    "identities Cmax = Dose/(V/F) and MRT = 1/Ke, and Figure 1A/1C",
    "monoexponential trajectories from t = 0). Inter-individual variability",
    "and residual error were estimated by the authors but not numerically",
    "reported, so this model encodes the published typical values with",
    "proportional residual SD fixed at zero. Per-kg normalisation: dosing",
    "in mg/kg over V/F in L/kg gives plasma concentrations directly in",
    "ug/mL (= mg/L). See sibling models Greene_2020_ketoprofen_trout_iv",
    "(trout IV), Greene_2020_R_ketoprofen_tilapia and",
    "Greene_2020_S_ketoprofen_tilapia (Nile tilapia IM enantiomers).",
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

  # Per-kg normalisation: Table 1 reports theta_V (apparent V/F) in L/kg and
  # dose in mg/kg, so central amount is mg/kg and central / vc is mg/L == ug/mL.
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
    weight_range = "mean 775 g (IM group; range not reported)",
    disease_state = "Clinically healthy aquaculture-raised trout",
    dose_range = paste(
      "Single 3 mg/kg IM injection of racemic ketoprofen",
      "(Ketofen 100 mg/mL injectable solution, Zoetis Inc.)"
    ),
    regions = "United States (John G. Shedd Aquarium, Chicago, Illinois)",
    water_temperature = "15 C",
    co_medication = "Tricaine methanesulfonate (MS-222) anesthesia at 100 mg/L for 3-5 min at each sampling session",
    notes = paste(
      "IM arm of 24 rainbow trout (12 IV, 12 IM) acclimated >= 30 days in",
      "floating baskets at 15 C. Sparse sampling via caudal tail vein: 6 fish",
      "sampled at 0, 0.5, 3, 12, 48, 96 h and 6 fish at 0, 1.5, 6, 24, 72 h.",
      "Total racemic ketoprofen quantified by non-chiral reverse-phase HPLC-UV",
      "at 258 nm (LLOQ 10 ng/mL, recovery 95%, intra/inter-assay CV < 10%).",
      "Relative IM bioavailability estimated post-hoc from AUC_IM / AUC_IV =",
      "115.24 / 135.69 = 85%. No adverse effects observed. See Greene 2020",
      "Methods and Table 1."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Structural parameters -- Greene 2020 Table 1, 'IM route 3 mg/kg'
    # column. Although the Figure 1 caption mentions first-order absorption,
    # Methods states 'using a single bolus input' and Table 1 reports only
    # theta_V (apparent V/F, L/kg) and theta_Ke (1/h) with no Ka. Table 1
    # secondary metrics confirm the single-bolus apparent model exactly:
    # Cmax = 3000/165.3 = 18.15 ug/mL, MRT = 1/0.1575 = 6.35 h, t1/2 =
    # ln(2)/0.1575 = 4.40 h, and AUC = Cmax * MRT = 115.24 ug*h/mL;
    # Figure 1A and 1C likewise start at t = 0 with straight log-linear
    # decay. Printed 2-decimal Table 1 estimates are encoded verbatim here.
    # ------------------------------------------------------------------
    lvc <- log(0.17); label("Apparent volume of distribution V/F (L/kg)") # Table 1, IM route 3 mg/kg: theta_V = 0.17 L/kg
    lkel <- log(0.16); label("Elimination rate constant (1/h)") # Table 1, IM route 3 mg/kg: theta_Ke = 0.16 1/hr

    # ------------------------------------------------------------------
    # IIV and residual error -- Methods 'Pharmacokinetic Analysis' states
    # that exponential IIV and a residual intra-subject error term were
    # included in the Phoenix NLME fit (and Figure 1A plots individual
    # trajectories), but no numeric omega or sigma estimates are reported
    # anywhere in the paper or figures. No eta terms are included and
    # propSd is held at 0 rather than inventing variances.
    # ------------------------------------------------------------------
    propSd <- fixed(0); label("Proportional residual error; not reported (fraction)") # Methods describe residual error; numeric value not reported in Table 1
  })

  model({
    vc <- exp(lvc)
    kel <- exp(lkel)

    # Single-bolus apparent one-compartment model fitted to IM data in
    # Greene 2020 (no separate depot or absorption rate constant).
    d/dt(central) <- -kel * central

    # mg/kg divided by L/kg gives mg/L == ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
