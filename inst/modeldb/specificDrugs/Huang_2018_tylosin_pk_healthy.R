Huang_2018_tylosin_pk_healthy <- function() {
  description <- paste0(
    "Preclinical (pig, Duroc x Large White x Landrace, healthy). ",
    "One-compartment pharmacokinetic model with first-order absorption for serum tylosin ",
    "in healthy pigs after a single 10 mg/kg intramuscular dose (Huang 2018 Table 2, ",
    "'Healthy' column). Huang 2018 fitted individual serum concentration-time profiles ",
    "from eight healthy pigs by nonlinear least squares regression in WinNonlin 5.2 ",
    "(Methods 'PK analysis') and reported mean +/- SD estimates: ka = 0.521 +/- 0.061 /h, ",
    "ke = 0.518 +/- 0.060 /h and CL/F = 15.944 +/- 2.946 mL/min/kg (= 0.95664 L/h/kg; ",
    "Table 2 omits '/kg' in the unit column, but Dose/AUC mass balance and the Table 6 ",
    "dosage calculation confirm per-kg normalization). Apparent central volume follows ",
    "algebraically as V/F = (CL/F) / ke = 1.8468 L/kg. All states and doses are expressed ",
    "per kg body weight (dose in mg/kg, CL/F in L/h/kg, V/F in L/kg), so central / vc ",
    "yields serum concentration directly in mg/L (= ug/mL). Because Huang 2018 fitted each ",
    "pig separately and reported only arithmetic means and SDs with no population variance ",
    "or residual-error model, there are no eta parameters and addSd is held at 0 for ",
    "typical-value simulation. Sibling models from the same paper: ",
    "Huang_2018_tylosin_pk_infected (infected-pig PK), ",
    "Huang_2018_tylosin_pkpd_healthy and Huang_2018_tylosin_pkpd_infected ",
    "(ex vivo sigmoid Emax PK/PD integration models against Streptococcus suis CVCC606)."
  )
  reference <- paste(
    "Huang L, Zhang H, Li M, Ahmad I, Wang Y, Yuan Z. (2018).",
    "Pharmacokinetic-pharmacodynamic modeling of tylosin against Streptococcus suis in pigs.",
    "BMC Veterinary Research 14:319.",
    "doi:10.1186/s12917-018-1645-3. PMID: 30355326. PMCID: PMC6201559.",
    "PK structure: Results 'Pharmacokinetics of tylosin in pigs' and Methods 'PK analysis'.",
    "Parameter estimates: Table 2, Healthy column. Concentration-time profile: Figure 3.",
    sep = " "
  )
  vignette <- "Huang_2018_tylosin"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )

  compartmentData <- list(
    depot = list(
      analyte = "tylosin",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "tylosin",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "pig (Duroc x Large White x Landrace, healthy)",
    n_subjects = 8L,
    n_studies = 1L,
    age_median = "6 weeks (acclimatized 1 week before experiment)",
    weight_range = "16 +/- 2 kg (mean +/- SD across all 16 study pigs)",
    sex = "male and female",
    disease_state = "Clinically healthy control pigs (Group B)",
    dose_range = "10 mg/kg body weight tylosin (50 mg/mL injectable solution) as a single intramuscular dose",
    sampling = "2 mL blood without anticoagulant at 0, 0.17, 0.33, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 10 and 12 h post-dose; serum assayed by UV-HPLC (286 nm; LOD 30 ng/mL, LOQ 50 ng/mL)",
    regions = "China (Huazhong Agricultural University, Wuhan, Hubei)",
    notes = paste0(
      "Sixteen pigs were randomized equally into Group A (infected with Streptococcus suis ",
      "CVCC606, n = 8; packaged as Huang_2018_tylosin_pk_infected) and Group B (healthy ",
      "control, n = 8; packaged here). Table 2 healthy PK parameters (mean +/- SD): ",
      "ka 0.521 +/- 0.061 /h, ke 0.518 +/- 0.060 /h, T1/2ka 1.347 +/- 0.155 h, ",
      "T1/2ke 1.354 +/- 0.150 h, Tmax 1.948 +/- 0.219 h, Cmax 2.056 +/- 0.426 ug/mL, ",
      "AUC 10.804 +/- 2.204 h*ug/mL, MRT 3.588 +/- 0.469 h, CL/F 15.944 +/- 2.946 mL/min/kg. ",
      "Serum protein binding of tylosin is cited as 40% (fu = 0.60; Gingerich 1977)."
    )
  )

  ini({
    # =================================================================
    # Huang 2018 Table 2 -- one-compartment PK with first-order input
    # column: Healthy (mean +/- SD, n = 8)
    # =================================================================
    # Table 2 reports ka, ke and CL/F directly (no V/F row); V/F is
    # derived in model() as cl / kel (= 1.8468 L/kg). Table 2 prints
    # the CL/F unit as 'mL/min', omitting '/kg'; Dose/AUC mass balance
    # (10 mg/kg / 10.804 h*ug/mL = 0.926 L/h/kg ~= 15.4 mL/min/kg) and
    # the Table 6 dose equation confirm per-kg units (mL/min/kg),
    # converted here via * 60 / 1000 to L/h/kg.
    lka  <- log(0.521)
    label("First-order intramuscular absorption rate constant (1/h)") # Huang 2018 Table 2, Healthy, ka = 0.521 +/- 0.061 /h
    lkel <- log(0.518)
    label("First-order elimination rate constant (1/h)") # Huang 2018 Table 2, Healthy, ke = 0.518 +/- 0.060 /h
    lcl  <- log(15.944 * 60 / 1000)
    label("Apparent body clearance CL/F (L/h/kg)") # Huang 2018 Table 2, Healthy, CL/F = 15.944 +/- 2.946 mL/min[/kg] = 0.95664 L/h/kg

    # =================================================================
    # Residual error
    # =================================================================
    # Huang 2018 fitted each pig individually in WinNonlin 5.2 and
    # reported no residual-error model, so addSd is held at 0 for
    # deterministic typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on serum tylosin concentration; not reported in Huang 2018 (ug/mL)") # Huang 2018 Methods 'PK analysis' and Table 2 report no residual error
  })

  model({
    ka  <- exp(lka)
    kel <- exp(lkel)
    cl  <- exp(lcl)
    vc  <- cl / kel

    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # (mg/kg) / (L/kg) = mg/L = ug/mL
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
