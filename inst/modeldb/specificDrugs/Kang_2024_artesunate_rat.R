Kang_2024_artesunate_rat <- function() {
  description <- paste(
    "Preclinical (rat). Parent-metabolite population PK model with",
    "auto-induction for oral artesunate and its active metabolite",
    "dihydroartemisinin in male Sprague-Dawley rats given 20 mg/kg",
    "artesunate once or once daily for 3 days (Kang et al. 2024, Int J Mol",
    "Sci 25:6998). Artesunate has first-order absorption and two",
    "compartments; all of its elimination forms dihydroartemisinin",
    "(one compartment) at a rate scaled by an enzyme pool whose production",
    "is stimulated by the artesunate concentration (Emax, EC50) and which",
    "turns over at kENZ. Because the metabolite dose fraction Fm is",
    "unidentifiable, the metabolite volume and clearance are apparent",
    "(Vm/(F*Fm), CLm/(F*Fm)). Fitted by NLME (FOCE-ELS, Phoenix WinNonlin",
    "8.4). Amounts are molar and normalised to body weight (nmol/kg) and",
    "concentrations are blood concentrations in nmol/L (plasma x 0.75)."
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

  # No covariates; per-kg parameters (Table 1).
  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "artesunate", units = "nmol/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "artesunate", units = "nmol/kg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "artesunate", units = "nmol/kg", specimen = "tissue", verified = TRUE),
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
    species = "rat (Sprague-Dawley)",
    n_subjects = 11L,
    n_studies = 1L,
    age_range = "adult",
    weight_range = "205.2 +/- 7.3 g (mean +/- SD)",
    sex_female_pct = 0,
    disease_state = "Healthy male rats (IACUC220095, CHA University, Republic of Korea).",
    dose_range = paste(
      "Oral artesunate 20 mg/kg (52,027 nmol/kg) co-administered with",
      "pyronaridine tetraphosphate 60 mg/kg, either once (n = 6) or once",
      "daily for 3 days (n = 5)."
    ),
    regions = "Republic of Korea",
    notes = paste(
      "Kang 2024 Section 4.4 and Table 2 (groups R1 and R2). Plasma",
      "artesunate and dihydroartemisinin were converted to blood",
      "concentrations with a blood-to-plasma ratio of 0.75 (Results 2.1)."
    )
  )

  ini({
    lka <- log(1.54)
    label("Artesunate absorption rate constant ka (1/h)") # Kang 2024 Table 1, artesunate, rat: ka = 1.54 1/h (CV 24.85%)
    lvc <- log(33.03)
    label("Apparent artesunate central volume V/F per kg body weight (L/kg)") # Kang 2024 Table 1, artesunate, rat: V/F = 33.03 L/kg (CV 14.81%)
    lvp <- log(481.05)
    label("Apparent artesunate peripheral volume V2/F per kg body weight (L/kg)") # Kang 2024 Table 1, artesunate, rat: V2/F = 481.05 L/kg (CV 21.47%)
    lcl <- log(13.33)
    label("Apparent baseline artesunate clearance CL/F per kg body weight, forming dihydroartemisinin (L/h/kg)") # Kang 2024 Table 1, artesunate, rat: CL/F = 13.33 L/h/kg (CV 14.61%)
    lq <- log(82.69)
    label("Apparent artesunate intercompartmental clearance CL2/F per kg body weight (L/h/kg)") # Kang 2024 Table 1, artesunate, rat: CL2/F = 82.69 L/h/kg (CV 13.45%)
    lvc_dihydroart <- log(0.16)
    label("Apparent dihydroartemisinin volume Vm/(F*Fm) per kg body weight (L/kg)") # Kang 2024 Table 1, rat: Vm/(F*Fm) = 0.16 L/kg (CV 25.23%)
    lcl_dihydroart <- log(237.25)
    label("Apparent dihydroartemisinin clearance CLm/(F*Fm) per kg body weight (L/h/kg)") # Kang 2024 Table 1, rat: CLm/(F*Fm) = 237.25 L/h/kg (CV 34.09%)
    lkenz <- log(1.04)
    label("Enzyme-pool turnover rate constant kENZ (1/h)") # Kang 2024 Table 1, rat: kenz = 1.04 1/h (CV 28.48%)
    lemax <- log(76.89)
    label("Maximal fractional increase in enzyme production Emax (unitless)") # Kang 2024 Table 1, rat: Emax = 76.89 (CV 19.64%)
    lec50 <- log(0.49)
    label("Artesunate blood concentration giving half of Emax, EC50 (nmol/L)") # Kang 2024 Table 1, rat: EC50 = 0.49 nmol/L (CV 42.60%)

    # IIV column read as variances (Phoenix omega diagonal); see vignette.
    etalq ~ 0.18 # Kang 2024 Table 1, rat artesunate IIV on CL2/F = 0.18 (0.06)
    etalcl_dihydroart ~ 1.13 # Kang 2024 Table 1, rat IIV on CLm/(F*Fm) = 1.13 (0.29)
    etalkenz ~ 1.32 # Kang 2024 Table 1, rat IIV on kenz = 1.32 (0.41)

    # Methods 4.6 prints a multiplicative error for artesunate and
    # dihydroartemisinin, but the estimates (35.19 and 194.67) are
    # additive SDs in nmol/L; see the vignette Assumptions section.
    addSd <- 35.19
    label("Additive residual error for artesunate (nmol/L)") # Kang 2024 Table 1, rat: epsilon (artesunate) = 35.19 (CV 18.81%)
    addSd_dihydroart <- 194.67
    label("Additive residual error for dihydroartemisinin (nmol/L)") # Kang 2024 Table 1, rat: epsilon (dihydroartemisinin) = 194.67 (CV 25.47%)
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    vp <- exp(lvp)
    cl <- exp(lcl)
    q <- exp(lq + etalq)
    vc_dihydroart <- exp(lvc_dihydroart)
    cl_dihydroart <- exp(lcl_dihydroart + etalcl_dihydroart)
    kenz <- exp(lkenz + etalkenz)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    kel_dihydroart <- cl_dihydroart / vc_dihydroart

    Cc <- central / vc

    # Kang 2024 Table 3, parent-metabolite model with auto-induction in
    # rats: dA1/dt = ka*Aa + C2*CL2/F - C*CL2/F - C*CL/F*AENZ;
    # dAm/dt = C*CL/F*AENZ - Cm*CLm/(F*Fm);
    # dAENZ/dt = kENZ*(1 + Emax*C/(EC50 + C)) - kENZ*AENZ.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - k12 * central + k21 * peripheral1 - kel * central * enz_pool
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_dihydroart) <- kel * central * enz_pool - kel_dihydroart * central_dihydroart
    d/dt(enz_pool) <- kenz * (1 + emax * Cc / (ec50 + Cc)) - kenz * enz_pool
    # Drug-free steady state of the enzyme ODE (Figure 5d).
    enz_pool(0) <- 1

    Cc_dihydroart <- central_dihydroart / vc_dihydroart

    Cc ~ add(addSd)
    Cc_dihydroart ~ add(addSd_dihydroart)
  })
}
