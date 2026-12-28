Radhakrishnan_2019_busulfan <- function() {
  description <- paste(
    "One-compartment population PK model for intravenous busulfan (6-h infusion)",
    "as single-agent pre-transplant conditioning in elderly patients (age >= 65 years)",
    "with multiple myeloma (Radhakrishnan 2019). Base one-compartment linear",
    "disposition model fitted in NONMEM v7.3 / PDx-Pop v5.1 to 12 patients across",
    "five dose-escalation cohorts (3.2 to 5.6 mg/kg ideal or adjusted body weight",
    "daily over 2 to 4 days). Typical-value only: the paper reports structural",
    "estimates CL = 10.2 L/h and V = 49.2 L without NONMEM between-subject",
    "variability or residual error magnitudes, so no eta parameters are included",
    "and propSd is held at zero.",
    sep = " "
  )
  reference <- paste(
    "Radhakrishnan SV, Boyer M, Sherwin CM, Zangari M, Tricot G.",
    "A Phase 1 Study of Intravenous Busulfan as a Conditioning Regimen for Multiple Myeloma.",
    "Cell Transplant. 2019;28(12):1624-1631. doi:10.1177/0963689719880541.",
    sep = " "
  )
  vignette <- "Radhakrishnan_2019_busulfan"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "busulfan", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "68-80 years",
    age_median = "73 years (mean 73 years across all 13 enrolled patients; Table 1)",
    weight_range = "Not reported in source",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported in source",
    disease_state = "Symptomatic multiple myeloma (elderly patients >= 65 years, SWOG performance status 0-2) undergoing autologous stem cell transplantation (ISS stage I: n = 3, II: n = 6, III: n = 2, unknown: n = 2; Table 1)",
    dose_range = "3.2 mg/kg IV over 6 h daily x 3 days (Cohort I, n = 3; 2 in PK), 3.2 mg/kg x 4 days (Cohort II, n = 3), 4.3 mg/kg x 3 days (Cohort III, n = 3), 5.6 mg/kg on Days -1 and -3 (Cohort IV, n = 3), 5.6 mg/kg on Days -1 and -2 (Cohort V, n = 1); doses calculated from ideal body weight (or adjusted body weight if actual weight > 30% above IBW)",
    regions = "USA (Salt Lake City, UT; Huntsman Cancer Institute, University of Utah)",
    co_medication = "Dexamethasone 20 mg/day on Days -4 to -1 and +2 to +5; seizure prophylaxis with oral phenytoin or IV fosphenytoin; G-CSF starting Day +6; institutional antimicrobial prophylaxis",
    notes = paste(
      "Phase 1/2 open-label 3+3 dose-escalation study (NCT00934232, University of Utah IRB #32857,",
      "enrolled September 2009 to May 2011; Table 1). Thirteen patients received 38 total IV infusions",
      "of Busulfex over 6 h; Patient 3 (Cohort I) was excluded from PK assessments due to a",
      "documentation error, leaving 12 patients in the PK analysis. Plasma samples were drawn before",
      "infusion and at 3, 5.92, 6.25, 6.5, 7, 8, 10, 12, 18, and 24 h and assayed by HPLC-UV.",
      "Non-compartmental analysis in Phoenix WinNonlin v6.3 (Table 2, n = 12) yielded mean (CV%)",
      "CLss 9.85 L/h (23.2%), Vz 48.23 L (24.9%), half-life 3.42 h (16.3%), Tmax 6.26 h (5.2%),",
      "Cmax 3.76 mg/L (41.7%), AUC0-inf 87.91 h*mg/L (20.7%), and AUClast 87.07 h*mg/L (20.3%),",
      "with accumulation index 1.02 (<= 2% accumulation). A base one-compartment model in NONMEM",
      "v7.3 / PDx-Pop v5.1 fitted better than a two-compartment model, estimating CL = 10.2 L/h",
      "and V = 49.2 L; no NONMEM IIV or residual-error parameters were reported.",
      sep = " "
    )
  )

  ini({
    # Base one-compartment IV infusion model fitted in NONMEM v7.3 / PDx-Pop v5.1
    # (Results, 'Pharmacokinetic Analysis'; Discussion).
    lcl <- log(10.2); label("Clearance (L/h)") # Results 'Pharmacokinetic Analysis': CL = 10.2 L/h
    lvc <- log(49.2); label("Central volume of distribution (L)") # Results 'Pharmacokinetic Analysis': V = 49.2 L

    # Residual error: neither the residual-error form nor magnitude was reported
    # in Radhakrishnan 2019; held at zero for deterministic typical-value simulation.
    propSd <- fixed(0); label("Proportional residual error; not published (fraction)") # Not reported in Radhakrishnan 2019; set to 0 for typical-value simulation
  })

  model({
    # Individual parameters (typical-value only; no IIV or covariates reported)
    cl <- exp(lcl)
    vc <- exp(lvc)

    # Micro-constant
    kel <- cl / vc

    # ODE system (IV infusion into central compartment over 6 h)
    d/dt(central) <- -kel * central

    # Observation: dose in mg and vc in L give mg/L (matching Table 2 Cmax and AUC units)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
