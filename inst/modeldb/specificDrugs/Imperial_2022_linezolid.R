Imperial_2022_linezolid <- function() {
  description <- paste(
    "Two-compartment oral population pharmacokinetic model of linezolid with",
    "first-order absorption and saturable (Michaelis-Menten) elimination in",
    "adults with extensively drug-resistant or treatment-intolerant/",
    "nonresponsive multidrug-resistant tuberculosis from the Nix-TB trial",
    "(Imperial 2022). Elimination is Vmax*Cp/(Km + Cp) with Vmax = CLint*Km;",
    "inter-individual variability on Vmax, central volume and absorption",
    "rate; and two proportional residual errors split at 2 h after the dose.",
    "No demographic covariate was retained. This PK model drives the three",
    "sequential toxicodynamic siblings for peripheral neuropathy",
    "(modellib('Imperial_2022_linezolid_neuropathy')), hemoglobin",
    "(modellib('Imperial_2022_linezolid_hemoglobin')) and platelet count",
    "(modellib('Imperial_2022_linezolid_platelet')).",
    sep = " "
  )
  reference <- paste(
    "Imperial MZ, Nedelman JR, Conradie F, Savic RM.",
    "Proposed Linezolid Dosing Strategies to Minimize Adverse Events for",
    "Treatment of Extensively Drug-Resistant Tuberculosis.",
    "Clin Infect Dis. 2022;74(10):1736-1747.",
    "doi:10.1093/cid/ciab699. PMID:34604901. PMCID:PMC9155613.",
    sep = " "
  )
  vignette <- "Imperial_2022_linezolid"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L"
  )

  compartmentData <- list(
    depot = list(analyte = "linezolid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "linezolid", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "linezolid", units = "mg", specimen = "tissue", verified = TRUE)
  )

  # Age, sex, body weight, BMI and HIV status were screened by stepwise
  # covariate modelling (Supplemental Methods) but none was retained on any
  # PK parameter (Results: 'The exposure-response relationships were not
  # affected by patients' age, sex, body weight, body mass index, or HIV
  # status.'). Documented, not used.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened, not retained on any PK parameter (Supplemental Methods)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened, not retained on any PK parameter (Supplemental Methods)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened, not retained on any PK parameter (Supplemental Methods)."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened, not retained on any PK parameter (Supplemental Methods)."
    ),
    STUDY_GSUS2004072 = list(
      description = "HIV-positive status indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIV negative)",
      notes = "Screened, not retained on any PK parameter (Supplemental Methods)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 88L,
    n_studies = 1L,
    age_range = "18-60 years (medians 31 and 36 in the two initial-dose groups; Table 1)",
    weight_range = "29-112 kg (medians 59 and 54 kg; Table 1)",
    sex_female_pct = 48,
    race_ethnicity = "Not tabulated; enrolled at sites in South Africa",
    disease_state = paste(
      "Pulmonary extensively drug-resistant tuberculosis (XDR-TB) or",
      "treatment-intolerant/nonresponsive multidrug-resistant tuberculosis",
      "(TI/NR MDR-TB); 42-54% living with HIV (Table 1)."
    ),
    dose_range = paste(
      "Oral linezolid 1200 mg daily as part of the 6-month BPaL regimen",
      "(bedaquiline + pretomanid + linezolid): 600 mg twice daily (first 44",
      "participants) or 1200 mg once daily (remaining 65); dose reductions,",
      "interruptions and discontinuations for toxicity were recorded and",
      "modelled."
    ),
    regions = "South Africa (Nix-TB trial, NCT02333799)",
    notes = paste(
      "88 of 109 participants used for model development (16 for testing, 5",
      "excluded for unverifiable dosing histories). 497 linezolid plasma",
      "concentrations: pre-dose troughs at weeks 2, 8 and 16 in all",
      "participants plus a 24-h intensive profile at week 16 in a subset of",
      "25. Fitted by population nonlinear mixed effects with NONMEM 7.4.1."
    )
  )

  ini({
    lvmax <- log(126.4)
    label("Maximum rate of saturable linezolid elimination, Vmax = CLint * Km (mg/h)")
    # Supp Table 1 defines Vmax = CLint * Km; Supp Table 2 CLint = 7.9 L/h (RSE 38) and Km = 16 mg/L -> Vmax = 7.9 * 16 = 126.4 mg/h
    lkm <- log(16)
    label("Michaelis-Menten constant Km (mg/L)")
    # Supp Table 2 'Michaelis-Menten Constant, Km' = 16 mg/L (RSE 90)
    lvc <- log(49)
    label("Apparent central volume of distribution Vc/F (L)")
    # Supp Table 2 'Volume of distribution, Vc' = 49 L (RSE 11)
    lka <- log(1.1)
    label("First-order absorption rate constant ka (1/h)")
    # Supp Table 2 'Rate of absorption, ka' = 1.1 1/h (RSE 22)
    lq <- log(0.8)
    label("Apparent intercompartmental clearance Q/F (L/h)")
    # Supp Table 2 'Intercompartment clearance, Q' = 0.8 L/h (RSE 90)
    lvp <- log(14)
    label("Apparent peripheral volume of distribution Vp/F (L)")
    # Supp Table 2 'Peripheral Volume, Vp' = 14 L (RSE 40)

    etalvmax ~ 0.031886
    # Supp Table 2 IIV on CLint = 18% CV (RSE 48) -> log(1 + 0.18^2) = 0.031886; applies to Vmax because Km carries no IIV
    etalvc ~ 0.09749
    # Supp Table 2 IIV on Vc = 32% CV (RSE 15) -> log(1 + 0.32^2) = 0.09749
    etalka ~ 0.543777
    # Supp Table 2 IIV on ka = 85% CV (RSE 21) -> log(1 + 0.85^2) = 0.543777

    propSd_Cc_early <- 0.52
    label("Proportional residual SD for samples within 2 h of the dose (fraction)")
    # Supp Table 2 'proportional residual error within 2 hours of dose administration, sigma1' = 0.52 (RSE 16)
    propSd_Cc_late <- 0.14
    label("Proportional residual SD for samples 2 h or more after the dose (fraction)")
    # Supp Table 2 'proportional residual error 2 hours or more after dose administration, sigma2' = 0.14 (RSE 17)
  })

  model({
    vmax <- exp(lvmax + etalvmax)
    km <- exp(lkm)
    vc <- exp(lvc + etalvc)
    ka <- exp(lka + etalka)
    q <- exp(lq)
    vp <- exp(lvp)

    cp <- central / vc

    # Supp Table 1: dAc/dt = ka*A - (Vmax*Ac/(Ac/Vc + Km))/Vc + Q/Vp*Ap -
    # Q/Vc*Ac. The saturable term equals Vmax*Cp/(Km + Cp) with Cp = Ac/Vc.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - vmax * cp / (km + cp) + q / vp * peripheral1 - q / vc * central
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1

    Cc <- cp

    # Two proportional residual errors split at 2 h after the most recent
    # dose (Supp Table 1 / Supp Table 2); tad() is the time since the last
    # dose event.
    early_flag <- tad() < 2
    propSd <- propSd_Cc_early * early_flag + propSd_Cc_late * (1 - early_flag)
    Cc ~ prop(propSd)
  })
}
