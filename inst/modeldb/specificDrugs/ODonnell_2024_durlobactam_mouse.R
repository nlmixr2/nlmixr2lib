ODonnell_2024_durlobactam_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Two-compartment population pharmacokinetic model",
    "for subcutaneous durlobactam (AZD2514 / ETX2514) co-administered with",
    "sulbactam at a 4:1 sulbactam:durlobactam dose ratio in neutropenic CD-1",
    "mice with Acinetobacter baumannii thigh infection (O'Donnell 2024,",
    "Supplemental Information Table 4, 'Durlobactam in presence of sulbactam'",
    "column). Fitted in Phoenix 6.2 NLME with first-order subcutaneous",
    "absorption, weight-normalized apparent disposition parameters (V1/F,",
    "V2/F, CL1/F, CL2/F), between-subject variability on clearance and",
    "peripheral volume, and a log-additive residual error model. Murine",
    "plasma unbound fraction is 100%, so total plasma concentration equals",
    "unbound concentration. Companion sulbactam models from the same study",
    "are modellib('ODonnell_2024_sulbactam_combination_mouse') and",
    "modellib('ODonnell_2024_sulbactam_monotherapy_mouse').",
    sep = " "
  )
  reference <- paste(
    "O'Donnell J, Tanudra A, Chen A, Newman J, McLeod SM, Tommasi R,",
    "Leggett JE. In vivo dose response and efficacy of the beta-lactamase",
    "inhibitor, durlobactam, in combination with sulbactam against the",
    "Acinetobacter baumannii-calcoaceticus complex. Antimicrob Agents",
    "Chemother. 2024;68(1):e00800-23. doi:10.1128/aac.00800-23.",
    "Murine popPK parameters from Supplemental Information Table 4",
    "('Durlobactam in presence of sulbactam' column); model fits in",
    "Supplemental Figure 2; study design from Materials and Methods.",
    sep = " "
  )
  vignette <- "ODonnell_2024_sulbactam_durlobactam_mouse"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(
      analyte = "durlobactam",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "durlobactam",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "durlobactam",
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
      "popPK model development) and lung infection (plasma PK matched thigh",
      "infection). Mice were rendered neutropenic with cyclophosphamide prior",
      "to intramuscular thigh inoculation or intratracheal lung instillation.",
      sep = " "
    ),
    dose_range = "Subcutaneous durlobactam 5-80 mg/kg co-administered with sulbactam at a 4:1 SUL:DUR ratio (20:5, 40:10, 60:15, 80:20, 160:40, up to 320:80 mg/kg SUL:DUR); lung/ELF PK study at 100:25 mg/kg",
    notes = paste(
      "Materials and Methods ('In vivo neutropenic lung and thigh infection",
      "models' and 'Pharmacokinetic-pharmacodynamic analysis'): plasma PK",
      "sampling used n = 3 samples/timepoint at 0.5, 1, 2, 3, 4, 6, 8, 10,",
      "and 12 h post-dose across 4:1 SUL:DUR dose levels (20:5 to 320:80",
      "mg/kg; total mouse count not stated explicitly). Ex vivo murine plasma",
      "unbound fraction was 100% across 0.4-50 uM (0.111-13.9 ug/mL for",
      "durlobactam). No covariates were included beyond weight-normalized",
      "dosing (mg/kg) and weight-normalized volumes/clearances (L/kg, L/kg/h).",
      sep = " "
    )
  )

  ini({
    # Structural parameters -- Supplemental Information Table 4, column
    # 'Durlobactam in presence of sulbactam'. Bioavailability F is absorbed
    # into apparent V1, V2, CL1, and CL2 because only SC dosing was studied.
    lka <- log(13.5); label("Subcutaneous absorption rate constant Ka (1/h)") # Supplement Table S4, 'Durlobactam in presence of sulbactam', Ka = 13.5 (32.6% CV) 1/h
    lvc <- log(1.2508); label("Apparent central volume of distribution V1/F (L/kg)") # Supplement Table S4, 'Durlobactam in presence of sulbactam', V1 = 1.2508 (8.4% CV) L/kg
    lvp <- log(0.2282); label("Apparent peripheral volume of distribution V2/F (L/kg)") # Supplement Table S4, 'Durlobactam in presence of sulbactam', V2 = 0.2282 (14.5% CV) L/kg
    lcl <- log(3.0747); label("Apparent central clearance CL1/F (L/kg/h)") # Supplement Table S4, 'Durlobactam in presence of sulbactam', Cl1 = 3.0747 (7.3% CV) L/kg/h
    lq <- log(0.0641); label("Apparent intercompartmental clearance CL2/F (L/kg/h)") # Supplement Table S4, 'Durlobactam in presence of sulbactam', Cl2 = 0.0641 (14.8% CV) L/kg/h

    # Between-subject variability -- Phoenix NLME Omega variances on the
    # log-normal scale (Table S4 rows 'Omega_Cl' and 'Omega_V2').
    etalcl ~ 0.014 # Supplement Table S4, 'Durlobactam in presence of sulbactam', Omega_Cl = 0.014 (variance; ~11.9% CV)
    etalvp ~ 0.052 # Supplement Table S4, 'Durlobactam in presence of sulbactam', Omega_V2 = 0.052 (variance; ~23.1% CV)

    # Residual error -- Methods specify a log-additive error model; Table S4
    # footnote c defines Std Dev as the standard deviation of epsilon
    # (CObs = C * exp(eps), i.e., lnorm(expSd) on the linear scale).
    expSd <- 0.554; label("Additive residual SD on the log-transformed concentration scale (unitless)") # Supplement Table S4, 'Durlobactam in presence of sulbactam', Std Dev = 0.554 (4.4% CV), footnote c: SD of epsilon
  })

  model({
    # 1. Individual PK parameters
    ka <- exp(lka)
    vc <- exp(lvc)
    vp <- exp(lvp + etalvp)
    cl <- exp(lcl + etalcl)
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
