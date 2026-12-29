Zhou_2015_cefquinome_mouse_pk <- function() {
  description <- paste(
    "Preclinical (mouse, female ICR with a subcutaneous catheter-associated",
    "Staphylococcus aureus MRSA M4 biofilm infection). One-compartment",
    "model with first-order absorption for plasma cefquinome after a",
    "single intramuscular dose (Zhou 2015 Methods, 'Pharmacokinetics';",
    "Results, 'Pharmacokinetics of Cefquinome'). Zhou 2015 fitted each of",
    "seven dose groups (2-256 mg/kg) separately in WinNonlin 6.1 and",
    "printed the per-group parameters and their mean in Table 2; this file",
    "carries the Table 2 'Mean' row: CL/F = 1.20 L/h/kg, V/F = 0.61 L/kg",
    "and an absorption half-life of 0.04 h (ka = ln(2)/0.04 = 17.3 1/h).",
    "These give an elimination half-life of 0.35 h and a Tmax of 0.14 h",
    "(Table 2 mean Tmax 0.14 h). The per-group fits are dose dependent",
    "(CL/F 1.12-1.69 L/h/kg at 2-64 mg/kg but 0.75-0.78 L/h/kg at 128 and",
    "256 mg/kg), which a single typical-value model cannot reproduce; the",
    "mean model under-predicts AUC at 128-256 mg/kg by about a third (see",
    "the vignette). Doses are in mg/kg and concentrations in ug/mL (total",
    "drug; plasma protein binding 7.4 percent in mouse, Wang 2014 as cited).",
    "Intramuscular bioavailability 98.3 percent was reported, but the",
    "parameters are apparent (/F) as fitted. No between-animal variability",
    "or residual error was reported, so the model is typical-value only and",
    "propSd is fixed at 0. The PD sibling models",
    "(Zhou_2015_cefquinome_<isolate>_<cell>_<index> and",
    "Zhou_2015_cefquinome_biofilm_aucmbic) take the PK/PD index as a",
    "covariate, as the paper's own PD analysis did."
  )
  reference <- paste(
    "Zhou YF, Shi W, Yu Y, Tao MT, Xiong YQ, Sun J, Liu YH. (2015).",
    "Pharmacokinetic/pharmacodynamic correlation of cefquinome against",
    "experimental catheter-associated biofilm infection due to",
    "Staphylococcus aureus. Frontiers in Microbiology 6:1513.",
    "doi:10.3389/fmicb.2015.01513. PMCID: PMC4703793.",
    sep = " "
  )
  vignette <- "Zhou_2015_cefquinome"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )

  compartmentData <- list(
    depot = list(analyte = "cefquinome", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cefquinome", units = "mg/kg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "mouse (ICR, female)",
    n_subjects = 42L,
    n_studies = 1L,
    age_range = "6 weeks",
    weight_range = "24-27 g",
    sex_female_pct = 100,
    disease_state = "Subcutaneous catheter-associated biofilm infection with MRSA M4 (catheters implanted 24 h before dosing). The authors report no significant PK difference from healthy mice or from mice infected with the other isolates (data not shown).",
    dose_range = "Single intramuscular doses of 2, 8, 16, 32, 64, 128 and 256 mg/kg, six mice per dose; retro-orbital plasma sampling at 0-6 h",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = "Plasma assayed by HPLC-ESI-MS/MS (LOQ 0.01 ug/mL). Per-group fits in WinNonlin 6.1; Table 2 mean +/- SD across groups: T1/2Kel 0.38 +/- 0.14 h, T1/2Ka 0.04 +/- 0.01 h, Tmax 0.14 +/- 0.03 h, V/F 0.61 +/- 0.11 L/kg, CL/F 1.20 +/- 0.32 L/h/kg."
  )

  ini({
    # Zhou 2015 Table 2, 'Mean +/- SD' row. Only the absorption half-life
    # is printed for ka, so ka = ln(2) / T1/2Ka.
    lka <- log(log(2) / 0.04)
    label("First-order absorption rate constant from the intramuscular site ka (1/h)") # Table 2 mean 'T1/2Ka (h)' = 0.04; ka = ln(2)/0.04 = 17.33
    lcl <- log(1.20)
    label("Apparent clearance CL/F (L/h/kg)") # Table 2 mean 'Cl/F (L/kg x h)' = 1.20 +/- 0.32
    lvc <- log(0.61)
    label("Apparent volume of distribution V/F (L/kg)") # Table 2 mean 'Vd/F (L/kg)' = 0.61 +/- 0.11

    propSd <- fixed(0)
    label("Proportional residual SD (fraction)") # not reported
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg/kg / (L/kg) = mg/L = ug/mL (total cefquinome)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
