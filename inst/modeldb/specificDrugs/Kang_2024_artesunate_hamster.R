Kang_2024_artesunate_hamster <- function() {
  description <- paste(
    "Preclinical (golden hamster). Parent-metabolite PK model with",
    "auto-induction for oral artesunate and its active metabolite",
    "dihydroartemisinin in male golden hamsters given 60 or 120 mg/kg",
    "artesunate once daily for 3 days (Kang et al. 2024, Int J Mol Sci",
    "25:6998; data from Kang et al. 2023, Pharmaceutics 15:838).",
    "Artesunate (one compartment, first-order absorption) is eliminated",
    "entirely to dihydroartemisinin (one compartment) at a rate scaled by",
    "an enzyme pool whose production is stimulated by the artesunate",
    "concentration (Emax, EC50) and which turns over at kENZ. The metabolite",
    "volume and clearance are apparent (Vm/(F*Fm), CLm/(F*Fm)). Fitted to",
    "naive-pooled mean concentrations in Phoenix WinNonlin 8.4, so no",
    "between-subject variability. Amounts are molar and normalised to body",
    "weight (nmol/kg); concentrations are blood concentrations in nmol/L",
    "(plasma x 0.75). A different, minimal-PBPK analysis of the same",
    "hamster data is Kang_2023_artesunate_hamster_pbpk."
  )
  reference <- paste(
    "Kang DW, Kim JH, Kim KM, Cho SJ, Choi GW, Cho HY. Inter-Species",
    "Pharmacokinetic Modeling and Scaling for Drug Repurposing of",
    "Pyronaridine and Artesunate. Int J Mol Sci. 2024;25(13):6998.",
    "doi:10.3390/ijms25136998.",
    sep = " "
  )
  vignette <- "Kang_2024_pyronaridine_artesunate_interspecies"
  units <- list(time = "h", dosing = "nmol/kg", concentration = "nmol/L")

  # No covariates: naive-pooled fit with per-kg parameters (Table 1).
  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "artesunate", units = "nmol/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "artesunate", units = "nmol/kg", specimen = "whole blood", verified = TRUE),
    central_dihydroart = list(
      analyte = "dihydroartemisinin",
      units = "nmol/kg",
      specimen = "whole blood",
      verified = TRUE
    ),
    enz_pool = list(
      analyte = "metabolising enzyme (relative amount)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "hamster (male golden / Syrian, Janvier Labs)",
    n_subjects = 108L,
    n_studies = 1L,
    age_range = "adult",
    weight_range = "102.01 +/- 5.72 g (mean +/- SD)",
    sex_female_pct = 0,
    disease_state = "Healthy (uninfected) male golden hamsters.",
    dose_range = paste(
      "Oral pyronaridine tetraphosphate/artesunate once daily for 3 days:",
      "180/60 mg/kg (group H1, n = 60) or 360/120 mg/kg (group H2, n = 48);",
      "156,079 or 312,159 nmol/kg artesunate."
    ),
    regions = "Republic of Korea",
    notes = paste(
      "Kang 2024 Section 4.4 and Table 2; the hamster data are re-used from",
      "Kang 2023 (Pharmaceutics 15:838). Plasma concentrations converted to",
      "blood with a blood-to-plasma ratio of 0.75 (Results 2.1)."
    )
  )

  ini({
    lka <- log(2.08)
    label("Artesunate absorption rate constant ka (1/h)") # Kang 2024 Table 1, artesunate, hamster: ka = 2.08 1/h (CV 15.02%)
    lvc <- log(1571.71)
    label("Apparent artesunate volume V/F per kg body weight (L/kg)") # Kang 2024 Table 1, artesunate, hamster: V/F = 1571.71 L/kg (CV 18.95%)
    lcl <- log(3555.94)
    label("Apparent baseline artesunate clearance CL/F per kg body weight, forming dihydroartemisinin (L/h/kg)") # Kang 2024 Table 1, artesunate, hamster: CL/F = 3555.94 L/h/kg (CV 9.60%)
    lvc_dihydroart <- log(0.02)
    label("Apparent dihydroartemisinin volume Vm/(F*Fm) per kg body weight (L/kg)") # Kang 2024 Table 1, hamster: Vm/(F*Fm) = 0.02 L/kg (CV 11.70%)
    lcl_dihydroart <- log(117.68)
    label("Apparent dihydroartemisinin clearance CLm/(F*Fm) per kg body weight (L/h/kg)") # Kang 2024 Table 1, hamster: CLm/(F*Fm) = 117.68 L/h/kg (CV 9.66%)
    lkenz <- log(47.40)
    label("Enzyme-pool turnover rate constant kENZ (1/h)") # Kang 2024 Table 1, hamster: kenz = 47.40 1/h (CV 13.19%)
    lemax <- log(7.06)
    label("Maximal fractional increase in enzyme production Emax (unitless)") # Kang 2024 Table 1, hamster: Emax = 7.06 (CV 10.70%)
    lec50 <- log(0.42)
    label("Artesunate blood concentration giving half of Emax, EC50 (nmol/L)") # Kang 2024 Table 1, hamster: EC50 = 0.42 nmol/L (CV 13.37%)

    # Printed as multiplicative in Methods 4.6; read as additive SDs in
    # nmol/L (see the vignette Assumptions section).
    addSd <- 4.38
    label("Additive residual error for artesunate (nmol/L)") # Kang 2024 Table 1, hamster: epsilon (artesunate) = 4.38 (CV 14.21%)
    addSd_dihydroart <- 1033.76
    label("Additive residual error for dihydroartemisinin (nmol/L)") # Kang 2024 Table 1, hamster: epsilon (dihydroartemisinin) = 1033.76 (CV 12.12%)
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    cl <- exp(lcl)
    vc_dihydroart <- exp(lvc_dihydroart)
    cl_dihydroart <- exp(lcl_dihydroart)
    kenz <- exp(lkenz)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    kel <- cl / vc
    kel_dihydroart <- cl_dihydroart / vc_dihydroart

    Cc <- central / vc

    # Kang 2024 Table 3, parent-metabolite model with auto-induction in
    # hamsters: dA1/dt = ka*Aa - C*CL/F*AENZ;
    # dAm/dt = C*CL/F*AENZ - Cm*CLm/(F*Fm);
    # dAENZ/dt = kENZ*(1 + Emax*C/(EC50 + C)) - kENZ*AENZ.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central * enz_pool
    d/dt(central_dihydroart) <- kel * central * enz_pool - kel_dihydroart * central_dihydroart
    d/dt(enz_pool) <- kenz * (1 + emax * Cc / (ec50 + Cc)) - kenz * enz_pool
    # Drug-free steady state of the enzyme ODE (Figure 5c).
    enz_pool(0) <- 1

    Cc_dihydroart <- central_dihydroart / vc_dihydroart

    Cc ~ add(addSd)
    Cc_dihydroart ~ add(addSd_dihydroart)
  })
}
