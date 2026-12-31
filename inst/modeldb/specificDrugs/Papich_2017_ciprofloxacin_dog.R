Papich_2017_ciprofloxacin_dog <- function() {
  description <- paste(
    "Veterinary (dog). One-compartment population PK model with first-order",
    "oral absorption and first-order elimination for generic human-label",
    "ciprofloxacin tablets (250, 500, or 750 mg intact tablets, mean dose",
    "23.46 mg/kg once daily) in 34 client-owned clinical canine patients",
    "(Papich 2017). Parameterised in rate-constant form (Ka, Ke, V/F) per kg",
    "body weight, as published. Apparent volume of distribution V/F increases",
    "with body weight as (WT / 22.95)^0.55, so heavier dogs achieve lower",
    "plasma drug concentrations than smaller dogs at a given mg/kg dose.",
    "Exponential between-subject variability on Ka, Ke, and V/F and a",
    "multiplicative (proportional) residual error model were fitted in",
    "Phoenix NLME, but their variance and SD magnitudes are not reported in",
    "the source publication and are held at zero, so simulations are",
    "typical-value for a given body weight."
  )
  reference <- paste(
    "Papich MG. Ciprofloxacin Pharmacokinetics in Clinical Canine Patients.",
    "J Vet Intern Med. 2017;31(5):1508-1513. doi:10.1111/jvim.14788.",
    "PMID: 28771831. PMCID: PMC5598882.",
    sep = " "
  )
  vignette <- "Papich_2017_ciprofloxacin_dog"

  # All disposition parameters are reported per kg body weight (V/F in L/kg,
  # CL/F in L/kg/h; Table 2) and dosing is expressed in mg/kg (Table 1 and
  # Table 3). Compartment amounts are therefore carried in mg/kg so that
  # central / vc yields mg/L == ug/mL, matching the HPLC assay and Table 2.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(
      analyte = "ciprofloxacin",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ciprofloxacin",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed baseline body weight of each dog. Enters apparent volume",
        "of distribution V/F as a power function centred on the cohort mean",
        "weight of 22.95 kg (Table 1: mean 22.95, SD 10.52, range 4.6-57.0 kg):",
        "V/F = theta_V * (WT / 22.95)^0.55 * exp(eta_V) (Equation 4, Table 2).",
        "Because V/F is expressed per kg body weight (L/kg), a positive",
        "exponent of 0.55 means heavier dogs have a larger per-kg V/F (and",
        "correspondingly larger per-kg CL/F = Ke * V/F), producing lower",
        "plasma concentrations for the same mg/kg dose."
      ),
      source_name = "weight"
    )
  )

  # Methods ('Pharmacokinetic Analysis'): 'The covariates examined were dog
  # weight, dose (mg), and age.' Results: 'Other covariates tested were not
  # significant.' No parameter estimates were printed for age or dose.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened on Ka, Ke, and V/F during covariate analysis and not",
        "retained (Methods 'Pharmacokinetic Analysis'; Results). Table 1:",
        "mean 5.89 years, SD 3.41, range 1.0-16.0 years."
      ),
      source_name = "age"
    ),
    DOSE = list(
      description = "Total administered oral dose per dog",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened on Ka, Ke, and V/F as total tablet dose in mg and not",
        "retained (Methods 'Pharmacokinetic Analysis'; Results). Dogs",
        "received intact generic human-label tablets (250, 500, or 750 mg)",
        "approximating 25 mg/kg once daily (Table 1 per-kg dose: mean 23.46,",
        "SD 4.75, range 11.57-33.33 mg/kg)."
      ),
      source_name = "dose (mg)"
    )
  )

  population <- list(
    species = "dog (client-owned clinical canine patients, various breeds)",
    n_subjects = 34L,
    n_studies = 1L,
    age_range = "1.0-16.0 years (mean 5.89, SD 3.41; Table 1)",
    weight_range = "4.6-57.0 kg (mean 22.95, SD 10.52; Table 1)",
    disease_state = paste(
      "Client-owned clinical canine patients already scheduled to receive",
      "oral ciprofloxacin as a component of treatment for bacterial",
      "infections. Excluded if presenting with intestinal disease that could",
      "affect oral absorption, known bleeding disorders, or vomiting after",
      "oral tablet administration."
    ),
    dose_range = paste(
      "11.57-33.33 mg/kg (mean 23.46, SD 4.75; Table 1) PO once daily as",
      "intact generic human-label tablets (250, 500, or 750 mg) targeting",
      "approximately 25 mg/kg q24h."
    ),
    regions = "United States (North Carolina State University Veterinary Hospital, Raleigh, NC)",
    notes = paste(
      "Demographics from Table 1 and Methods ('Patient Population and Blood",
      "Sampling'). Breed, sex, condition treated, body condition score, and",
      "feeding schedule were recorded by Clinical Studies Core staff but not",
      "tabulated in the paper. Sparse sampling (3-4 blood samples per dog)",
      "was performed after at least 1 day of oral ciprofloxacin to ensure",
      "steady-state concentrations; total plasma ciprofloxacin was assayed",
      "by HPLC (Papich 2012 method). Population PK model fitted in Phoenix",
      "NLME (FOCE-ELS). Table 2 reports fixed-effect and secondary parameter",
      "estimates with SE and RSE% ('CV%'), but omits omega^2 and sigma."
    )
  )

  ini({
    # ---- Structural parameters (Table 2, n = 34) ----------------------------
    # Parameterised in Phoenix NLME by first-order absorption rate constant Ka,
    # first-order elimination rate constant Ke, and apparent volume of
    # distribution V/F per kg body weight (Methods Eq. 1).
    lka <- log(0.39)
    label("First-order oral absorption rate constant Ka (1/h)")
    # Table 2, row 'theta Ka' = 0.39 1/h (Std Err 0.08, RSE 20.28%).
    # Cross-check: log(2) / 0.39 = 1.777 h vs printed Ka T1/2 = 1.78 h.

    lkel <- log(0.16)
    label("First-order elimination rate constant Ke (1/h)")
    # Table 2, row 'theta Ke' = 0.16 1/h (Std Err 0.01, RSE 7.62%).
    # Cross-check: log(2) / 0.16 = 4.332 h vs printed Ke T1/2 = 4.35 h.

    lvc <- log(10.70)
    label("Apparent volume of distribution V/F at 22.95 kg mean weight (L/kg)")
    # Table 2, row 'theta V/F' = 10.70 L/kg (Std Err 1.26, RSE 11.72%).
    # Cross-check: CL/F = Ke * V/F = 0.16 * 10.70 = 1.712 L/kg/h vs printed
    # 1.71 L/kg/h; Tmax = log(0.39/0.16)/(0.39-0.16) = 3.874 h vs printed 3.88 h.

    # ---- Covariate effect on V/F (Equation 4, Table 2) ----------------------
    cov_wt_vc <- 0.55
    label("Power exponent of (WT / 22.95 kg) on apparent volume V/F (unitless)")
    # Table 2, row 'dVdWeight' = 0.55 (Std Err 0.13, RSE 23.08%); Eq. 4.

    # ---- Inter-individual variability (Equation 2, Figure 1) ----------------
    # Eq. 2 defines exponential IIV P_i = P_pop * exp(eta_iP) with independent
    # normal etas of mean 0 and variance omega^2; Figure 1 shows individual
    # etas for Ka (nKa, panel A), Ke (nKe, panel B, ~1e-8), and V/F (nV,
    # panel C). Table 2 reports only fixed-effect RSE% ('CV%') and does not
    # publish the omega^2 variances anywhere in the paper; held at zero.
    etalka ~ fixed(0)  # Eq. 2 and Fig. 1A (nKa): exponential IIV declared; omega^2 not reported
    etalkel ~ fixed(0) # Eq. 2 and Fig. 1B (nKe): exponential IIV declared; omega^2 not reported
    etalvc ~ fixed(0)  # Eq. 2, Eq. 4, and Fig. 1C (nV): exponential IIV declared; omega^2 not reported

    # ---- Residual unexplained variability (Equation 3) ----------------------
    # Eq. 3 defines a multiplicative (proportional) residual error model,
    # Cobs_ij = Cpred_ij * (1 + eps_ij) with eps ~ N(0, sigma^2), chosen over
    # additive, log-additive, power, and mixed models. The magnitude sigma is
    # not reported in Table 2 or the text; held at zero.
    propSd <- fixed(0)
    label("Proportional residual error; not reported (fraction)")
    # Eq. 3 multiplicative residual error; magnitude not reported in source
  })

  model({
    # Reference body weight: cohort mean weight of 22.95 kg (Table 1; Eq. 4).
    ref_wt <- 22.95

    # Individual parameters (Eq. 2 and Eq. 4).
    ka <- exp(lka + etalka)
    kel <- exp(lkel + etalkel)
    vc <- exp(lvc + etalvc) * (WT / ref_wt)^cov_wt_vc

    # One-compartment oral PK with first-order absorption and elimination
    # (analytic solution is Eq. 1). Bioavailability F is unidentifiable without
    # an IV arm and is absorbed into V/F (vc).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Total plasma ciprofloxacin concentration (mg/kg / (L/kg) = mg/L = ug/mL).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
