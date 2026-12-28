ODonnell_2024_sulbactam_monotherapy_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Two-compartment pharmacokinetic model for",
    "subcutaneous sulbactam administered alone in neutropenic CD-1 mice with",
    "Acinetobacter baumannii thigh infection (O'Donnell 2024, Supplemental",
    "Information Table 4, 'Sulbactam Alone' column). Fitted in Phoenix 6.2",
    "WinNonlin / NLME with first-order subcutaneous absorption and",
    "weight-normalized apparent disposition parameters (V1/F, V2/F, CL1/F,",
    "CL2/F); murine plasma unbound fraction is 100%, so total plasma",
    "concentration equals unbound concentration. Between-subject variability",
    "and residual error were not reported for the monotherapy column in",
    "Table S4, so no etas are declared and the log-normal residual SD is",
    "fixed at zero. Companion models from the same study for 4:1",
    "sulbactam:durlobactam co-administration are",
    "modellib('ODonnell_2024_sulbactam_combination_mouse') and",
    "modellib('ODonnell_2024_durlobactam_mouse').",
    sep = " "
  )
  reference <- paste(
    "O'Donnell J, Tanudra A, Chen A, Newman J, McLeod SM, Tommasi R,",
    "Leggett JE. In vivo dose response and efficacy of the beta-lactamase",
    "inhibitor, durlobactam, in combination with sulbactam against the",
    "Acinetobacter baumannii-calcoaceticus complex. Antimicrob Agents",
    "Chemother. 2024;68(1):e00800-23. doi:10.1128/aac.00800-23.",
    "Murine PK parameters from Supplemental Information Table 4 ('Sulbactam",
    "Alone' column); study design from Materials and Methods",
    "('In vivo neutropenic lung and thigh infection models' and",
    "'Pharmacokinetic-pharmacodynamic analysis').",
    sep = " "
  )
  vignette <- "ODonnell_2024_sulbactam_durlobactam_mouse"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(
      analyte = "sulbactam",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "sulbactam",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "sulbactam",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (CD-1, neutropenic, Acinetobacter baumannii thigh infection)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_range = "15-18 g",
    disease_state = paste(
      "Neutropenic murine Acinetobacter baumannii thigh infection (used for",
      "PK model development) and lung infection (plasma PK matched thigh",
      "infection). Mice were rendered neutropenic with cyclophosphamide prior",
      "to intramuscular thigh inoculation or intratracheal lung instillation.",
      sep = " "
    ),
    dose_range = "Subcutaneous sulbactam alone administered q3h (8 doses) or q6h (4 doses) starting 2 h post-infection; plasma PK sampled over 0.5-12 h post-dose",
    notes = paste(
      "Materials and Methods ('In vivo neutropenic lung and thigh infection",
      "models' and 'Pharmacokinetic-pharmacodynamic analysis'): total mouse",
      "count for the sulbactam-alone PK dataset was not stated separately",
      "(combination PK studies used n = 3 samples/timepoint at 0.5, 1, 2, 3,",
      "4, 6, 8, 10, and 12 h post-dose). Ex vivo murine plasma unbound",
      "fraction was 100% across 0.4-50 uM (0.093-11.7 ug/mL for sulbactam).",
      "No covariates were included beyond weight-normalized dosing (mg/kg)",
      "and weight-normalized volumes/clearances (L/kg, L/kg/h).",
      sep = " "
    )
  )

  ini({
    # Structural parameters -- Supplemental Information Table 4, column
    # 'Sulbactam Alone'. Bioavailability F is absorbed into apparent V1, V2,
    # CL1, and CL2 because only subcutaneous dosing was studied.
    lka <- log(6); label("Subcutaneous absorption rate constant Ka (1/h)") # Supplement Table S4, 'Sulbactam Alone', Ka = 6 (12.5% CV) 1/h
    lvc <- log(1.8847); label("Apparent central volume of distribution V1/F (L/kg)") # Supplement Table S4, 'Sulbactam Alone', V1 = 1.8847 L/kg (RSE not reported)
    lvp <- log(0.57845); label("Apparent peripheral volume of distribution V2/F (L/kg)") # Supplement Table S4, 'Sulbactam Alone', V2 = 0.57845 L/kg (RSE not reported)
    lcl <- log(4.4514); label("Apparent central clearance CL1/F (L/kg/h)") # Supplement Table S4, 'Sulbactam Alone', Cl1 = 4.4514 L/kg/h (RSE not reported)
    lq <- log(0.09736); label("Apparent intercompartmental clearance CL2/F (L/kg/h)") # Supplement Table S4, 'Sulbactam Alone', Cl2 = 0.09736 L/kg/h (RSE not reported)

    # Residual error -- Methods specify a log-additive error model for the
    # two-compartment PK fits, but Std Dev (as well as Omega_Cl and Omega_V2)
    # was left blank in Table S4 for 'Sulbactam Alone'. Set to zero per
    # standing convention for unreported RUV; see vignette Assumptions and
    # deviations.
    expSd <- fixed(0); label("Additive residual SD on the log-transformed concentration scale; not reported in source (unitless)") # Supplement Table S4, 'Sulbactam Alone', Std Dev cell blank; Methods specify log-additive error model
  })

  model({
    # 1. Typical PK parameters (no IIV reported for sulbactam monotherapy)
    ka <- exp(lka)
    vc <- exp(lvc)
    vp <- exp(lvp)
    cl <- exp(lcl)
    q <- exp(lq)

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Two-compartment ODE system with first-order SC absorption
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Observation (mg/kg divided by L/kg gives mg/L = ug/mL; fu = 1 in mice)
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
