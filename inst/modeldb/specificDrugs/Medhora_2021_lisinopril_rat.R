Medhora_2021_lisinopril_rat <- function() {
  description <- paste(
    "Preclinical (rat). Two-compartment population PK model for",
    "lisinopril in female WAG/RijCmcr rats given a single oral gavage",
    "(0.3 or 0.6 mg/rat) or intravenous tail-vein (0.06 mg/rat) dose 35",
    "days after 12.5-13 Gy leg-out partial-body irradiation, or in",
    "age-matched non-irradiated siblings. First-order absorption from a",
    "gut depot with bioavailability applied to the absorbed flux, a",
    "plasma (central) compartment exchanging with one peripheral (organ)",
    "compartment, and renal clearance into a cumulative urine compartment.",
    "Prior irradiation multiplies the absorption rate, renal clearance,",
    "inter-compartmental clearance and bioavailability by estimated",
    "ratios. Amounts in umol, concentrations in umol/L. Fit with nlmixr",
    "to plasma concentrations and 24-h cumulative urinary amounts."
  )
  reference <- paste(
    "Medhora M, Phadnis P, Narayanan J, Gasperetti T, Zielonka J,",
    "Moulder JE, Fish BL, Szabo A.",
    "Radiation Increases Bioavailability of Lisinopril, a Mitigator of",
    "Radiation-Induced Toxicities.",
    "Frontiers in Pharmacology. 2021;12:646076.",
    "doi:10.3389/fphar.2021.646076.",
    sep = " "
  )
  vignette <- "Medhora_2021_lisinopril_rat"

  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  compartmentData <- list(
    depot = list(analyte = "lisinopril", units = "umol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "lisinopril", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "lisinopril", units = "umol", specimen = "tissue", verified = TRUE),
    urine = list(analyte = "lisinopril", units = "umol", specimen = "urine", verified = TRUE)
  )

  covariateData <- list(
    PRIOR_RADIATION = list(
      description = "Prior partial-body irradiation indicator (1 = irradiated, 0 = non-irradiated sibling)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = non-irradiated (Table 2 base parameters)",
      notes = paste(
        "Irradiated rats received 12.5 or 13 Gy leg-out partial-body",
        "X-irradiation (one hind limb shielded, 2 Gy to that leg) 35 days",
        "before the single lisinopril dose; controls were age-matched",
        "non-irradiated siblings. The model applies the Table 3 ratios",
        "multiplicatively to the Table 2 base parameters ('The model",
        "parameters for irradiated animals can be calculated using the",
        "base rate estimate from Table 2 multiplied by the corresponding",
        "ratio from Table 3'). The ratios describe the 35-day latent",
        "period only; the paper cautions that PK may differ at the",
        "gut-injury (days 6-10) and kidney-injury (after day 90) times."
      ),
      source_name = "Group (Radiation / No radiation)"
    )
  )

  population <- list(
    species = "rat (female WAG/RijCmcr)",
    n_subjects = 219L,
    n_studies = 1L,
    age_range = "11-12 weeks at irradiation; dosed 35 days later",
    weight_range = "about 155 g at irradiation",
    sex_female_pct = 100,
    disease_state = paste(
      "Rats 35 days after 12.5-13 Gy leg-out partial-body irradiation",
      "(latent period between acute radiation syndrome and delayed lung,",
      "heart and kidney injury; blood urea nitrogen and urine",
      "protein/creatinine unchanged from controls), and age-matched",
      "non-irradiated siblings. Rats given 13 Gy received enrofloxacin and",
      "subcutaneous saline supportive care on days 1-14."
    ),
    dose_range = paste(
      "Single lisinopril dose: 0.3 or 0.6 mg/rat by oral gavage (0.4 mL),",
      "or 0.06 mg/rat by intravenous tail-vein injection (0.4 mL)."
    ),
    regions = "United States (Medical College of Wisconsin)",
    notes = paste(
      "n_subjects is the sum of the Table 1 sample-size column (115",
      "non-irradiated including 4 undosed controls, 104 irradiated).",
      "Plasma was sampled 1-4 times per rat (0-48 h after gavage; 5 min,",
      "1.5 h and 24 h after IV); 24-h urine was collected in a metabolic",
      "cage. Measured amounts were divided by spike-in extraction",
      "efficiencies before modelling. Lung, liver and kidney levels were",
      "measured but not used in the fit."
    )
  )

  ini({
    # Table 2 (non-irradiated base estimates; 95% CI in comments). The
    # paper does not say on which scale each parameter was estimated; the
    # canonical log scale is used for all six.
    lka <- log(0.279); label("Absorption rate constant, non-irradiated (1/h)") # Table 2 'Absorption rate' 0.279 (0.197-0.395) 1/hr
    lcl <- log(0.009); label("Renal clearance, non-irradiated (L/h)") # Table 2 'Renal clearance rate' 0.009 (0.008-0.011) L/hr
    lvc <- log(0.008); label("Central (plasma) volume V2 (L)") # Table 2 'Central volume' 0.008 (0.007-0.010) L
    lq <- log(0.014); label("Inter-compartmental clearance, non-irradiated (L/h)") # Table 2 'Inter-compartmental clearance rate' 0.014 (0.011-0.017) L/hr
    lvp <- log(0.513); label("Peripheral volume V3 (L)") # Table 2 'Peripheral volume (lung)' 0.513 (0.360-0.730) L
    lfdepot <- log(0.192); label("Oral bioavailability, non-irradiated (fraction)") # Table 2 'Bioavailability' 0.192 (0.167-0.221)

    # Table 3 ratios (irradiated / non-irradiated), applied multiplicatively.
    # No volume ratio is reported: V2 and V3 are shared by both groups.
    cov_prior_radiation_ka <- 0.883; label("Ratio on ka for irradiated rats (unitless)") # Table 3 'Absorption rate ratio' 0.883 (0.599-1.300), p = 0.527
    cov_prior_radiation_cl <- 0.943; label("Ratio on CL for irradiated rats (unitless)") # Table 3 'Renal clearance rate ratio' 0.943 (0.756-1.177), p = 0.605
    cov_prior_radiation_q <- 0.615; label("Ratio on Q for irradiated rats (unitless)") # Table 3 'Inter-compartmental clearance rate ratio' 0.615 (0.445-0.850), p = 0.003
    cov_prior_radiation_fdepot <- 1.326; label("Ratio on F for irradiated rats (unitless)") # Table 3 'Bioavailability ratio' 1.326 (1.142-1.538), p < 0.001

    # Methods: "Multiple measurements from the same animal were linked via a
    # log-normally distributed multiplicative random effect on the
    # compartment volumes V2 and V3." The variance is not reported, so the
    # random effect is omitted (typical-value model); a zero-variance eta
    # would make OMEGA singular at simulation time.

    # Methods: "An additive error with compartment-specific variance was
    # assumed for the plasma, peripheral, and urine compartments." The
    # variances are not reported; held at zero. Only plasma and urine data
    # were fitted, so no peripheral output is declared.
    addSd <- fixed(0); label("Additive residual SD, plasma lisinopril; not reported (umol/L)") # Methods 'Two-Compartment Pharmacokinetics Model'; value not reported
    addSd_urine <- fixed(0); label("Additive residual SD, cumulative urine lisinopril; not reported (umol)") # Methods 'Two-Compartment Pharmacokinetics Model'; value not reported
  })
  model({
    ka <- exp(lka) * cov_prior_radiation_ka^PRIOR_RADIATION
    cl <- exp(lcl) * cov_prior_radiation_cl^PRIOR_RADIATION
    vc <- exp(lvc)
    q <- exp(lq) * cov_prior_radiation_q^PRIOR_RADIATION
    vp <- exp(lvp)
    fdepot <- exp(lfdepot) * cov_prior_radiation_fdepot^PRIOR_RADIATION

    Cc <- central / vc

    # Methods differential-equation system. F multiplies the absorbed flux
    # (F * ka * Ydepot enters plasma while ka * Ydepot leaves the gut), so
    # the depot holds the full gavage dose and the non-bioavailable
    # fraction is lost from the system; an IV dose into central is not
    # scaled by F.
    d / dt(depot) <- -ka * depot
    d / dt(central) <- fdepot * ka * depot - cl * Cc - q * Cc + q * peripheral1 / vp
    d / dt(peripheral1) <- q * Cc - q * peripheral1 / vp
    d / dt(urine) <- cl * Cc

    Cc ~ add(addSd)
    urine ~ add(addSd_urine)
  })
}
