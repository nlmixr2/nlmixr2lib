Mulla_2005_vancomycin <- function() {
  description <- paste(
    "Two-compartment intravenous population PK model for vancomycin in",
    "term/near-term neonates, children, and adults receiving extracorporeal",
    "membrane oxygenation (ECMO), with linear body-weight scaling on all",
    "parameters, inverse serum creatinine and piecewise age effects on",
    "clearance, and a dichotomous age shift on central volume."
  )
  reference <- paste(
    "Mulla H, Pooboni S. Population pharmacokinetics of vancomycin in",
    "patients receiving extracorporeal membrane oxygenation.",
    "Br J Clin Pharmacol. 2005;60(3):265-275.",
    "doi:10.1111/j.1365-2125.2005.02432.x"
  )
  vignette <- "Mulla_2005_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Linear weight scaling without an intercept on CL, Q, Vc, and Vp",
        "(Mulla 2005 Results p. 268 and Table 2). Cohort mean 36.0 kg",
        "(overall range 2.5-116 kg; children subgroup range 2.4-57 kg)."
      ),
      source_name        = "Weight"
    ),
    AGE = list(
      description        = "Subject postnatal age",
      units              = "years",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Mulla 2005 Table 3 specifies age in days with breakpoints at 1000 days",
        "(CL linear rise up to 1000 days, plateau above 1000 days) and 4000 days",
        "(dichotomous Vc step). Converted internally via age_days = AGE * 365.25.",
        "Cohort mean 13.2 years (range 0 days to 61.5 years)."
      ),
      source_name        = "Age (days)"
    ),
    CREAT = list(
      description        = "Serum creatinine",
      units              = "umol/L",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Enters clearance inversely (1/CREAT) after a power exponent was",
        "estimated at -0.9 and simplified to -1 without a significant change",
        "in OFV (Mulla 2005 Results p. 268, Tables 2-3). Cohort mean",
        "97.3 umol/L (range 26.5-224.5 umol/L; 88 umol/L = 1 mg/dL)."
      ),
      source_name        = "Cr"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description        = "Female sex indicator; screened and not retained",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (male)",
      notes              = "Mulla 2005 Methods p. 266 and Table 1 (29 male, 16 female). Not retained in final model."
    ),
    GA = list(
      description        = "Gestational age at birth (neonates); documented and not retained",
      units              = "weeks",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Mulla 2005 Methods p. 266 and Results p. 268 (neonates median 40.4 weeks, range 34.3-42 weeks). Not retained in final model."
    ),
    PAGE = list(
      description        = "Postconceptional / postmenstrual age (neonates); documented and not retained",
      units              = "weeks",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Mulla 2005 Methods p. 266. Documented for neonates where available; postnatal age was retained instead."
    ),
    BUN = list(
      description        = "Serum urea; documented and not retained",
      units              = "mmol/L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Mulla 2005 Methods p. 266 ('urea'). Not retained in final model."
    ),
    ECMO_VA_STATUS = list(
      description        = "Veno-arterial (VA) vs veno-venous (VV) ECMO cannulation mode; documented and not retained",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (veno-venous ECMO)",
      notes              = "Mulla 2005 Methods p. 266 and Table 1 (33 VV, 6 VA, 6 undetermined; VA < 20% of population). Not retained in final model."
    ),
    RRT_CRRT_STATUS = list(
      description        = "Continuous veno-venous haemofiltration (CVVH) status; tested and not retained",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (off CVVH)",
      notes              = "Mulla 2005 Results p. 268 and Table 1 (13/45 patients on CVVH). No significant difference in CL on vs off CVVH (P = 0.183)."
    )
  )

  compartmentData <- list(
    central     = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species               = "human",
    n_subjects            = 45L,
    n_studies             = 1L,
    age_range             = "0 days to 61.5 years (neonates 0-28 days, children 62 days-15.0 years, adults 16.7-61.5 years)",
    age_mean              = "13.2 years (neonates 8.2 days, children 3.7 years, adults 31.4 years)",
    weight_range          = "2.5-116 kg (overall Table 1; children subgroup 2.4-57 kg)",
    weight_mean           = "36.0 kg (neonates 3.5 kg, children 14.3 kg, adults 78.8 kg)",
    sex_female_pct        = 35.6,
    race_ethnicity        = "Not reported (single-center UK cohort)",
    disease_state         = "Critically ill term/near-term neonates, children, and adults receiving extracorporeal membrane oxygenation (ECMO) for severe respiratory or cardiorespiratory failure",
    dose_range            = "Prophylactic: 15 mg/kg in neonates and children, 1000 mg in adults; infection treatment: 10-15 mg/kg every 6-24 h in children, 750-1000 mg every 12-24 h in adults; 1 h IV infusion",
    regions               = "United Kingdom (Glenfield Hospital, University Hospitals of Leicester NHS Trust)",
    gestational_age_range = "34.3-42 weeks (median 40.4 weeks in neonates)",
    renal_function        = "Serum creatinine mean 97.3 umol/L (range 26.5-224.5 umol/L; medians: neonates 64.3, children 68.8, adults 142.8 umol/L); 13/45 (29%) received CVVH",
    ecmo_details          = "Cannulation: 33 VV, 6 VA, 6 undetermined; ECMO duration mean 264.4 h (range 50-907 h); outcome: 27 survived, 18 deceased",
    n_concentrations      = 366L,
    notes                 = paste(
      "Demographics from Mulla 2005 Table 1 (p. 267) and Results (p. 267-268).",
      "Pooled prospective rich sampling (n = 26, 227 observations) and",
      "retrospective sparse routine TDM (n = 19, 139 observations) analysed",
      "with WinNonMix Professional 2.0.1 (FOCE). External validation cohort",
      "(Table 6, p. 272): 20 patients (8 neonates, 4 children, 8 adults),",
      "110 observations, bias -7.7%, precision 26.7%. Duration of ECMO,",
      "diagnosis, outcome, urine output, and ECMO pump flow rates were also",
      "documented; pump flow rate and age on Q lowered OFV (Table 2) but were",
      "omitted for lack of improvement in scatterplots/IIV (Results p. 268)."
    )
  )

  ini({
    # Structural parameters (Mulla 2005 Table 3, p. 271; Table 2, p. 269)
    # CL (L/kg/h) = [2.4 + 0.0018 * Age (days)] / Cr (umol/L) if Age < 1000 days
    # CL (L/kg/h) = 4.3 / Cr (umol/L)                         if Age > 1000 days
    lcl      <- log(4.3);       label("Mature clearance coefficient on WT/CREAT for age >= 1000 days (L*umol/L/h/kg)")  # Mulla 2005 Table 3: 4.3/Cr if Age > 1000 days (SE 0.24)
    lcl_pna0 <- log(2.4);       label("Clearance coefficient on WT/CREAT at age 0 days for age < 1000 days (L*umol/L/h/kg)")  # Mulla 2005 Table 3: [2.4 + 0.0018*Age]/Cr if Age < 1000 days (SE 0.18)
    e_age_cl <- 0.0018;         label("Linear postnatal-age slope on clearance coefficient for age < 1000 days (L*umol/L/h/kg/day)")  # Mulla 2005 Table 3: 0.0018 * Age (days) if Age < 1000 days
    lq       <- log(0.09);      label("Inter-compartmental clearance per kg (L/h/kg)")                                  # Mulla 2005 Table 3: Q = 0.09 L/kg/h (SE 0.023)
    lvc      <- log(0.45);      label("Central volume of distribution per kg for age < 4000 days (L/kg)")               # Mulla 2005 Table 3: V1 = 0.45 L/kg if Age < 4000 days (SE 0.038)
    e_age_vc <- 0.37 - 0.45;    label("Dichotomous age shift on central volume per kg for age >= 4000 days (L/kg)")     # Mulla 2005 Table 2 '(V1 - theta5)*Weight' and Table 3: V1 = 0.37 L/kg (SE 0.042) if Age > 4000 days (Abstract/Discussion prose report 0.36 L/kg)
    lvp      <- log(0.25);      label("Peripheral (tissue) volume of distribution per kg (L/kg)")                       # Mulla 2005 Table 3: VT = 0.25 L/kg (SE 0.037)

    # Inter-individual variability (Mulla 2005 Table 3, p. 271; diagonal omega)
    # Reported as %CV for log-normal parameters; converted via omega^2 = log(CV^2 + 1)
    etalcl ~ log(1 + 0.25^2)    # Mulla 2005 Table 3: Population variability CL = 25% CV
    etalvc ~ log(1 + 0.25^2)    # Mulla 2005 Table 3: Population variability V1 = 25% CV
    etalq  ~ log(1 + 0.91^2)    # Mulla 2005 Table 3: Population variability Q = 91% CV
    etalvp ~ log(1 + 0.48^2)    # Mulla 2005 Table 3: Population variability VT = 48% CV

    # Residual error (Mulla 2005 Table 3, p. 271: 12.1% +/- 2.1 mg/L)
    propSd <- 0.121;            label("Proportional residual error (fraction)")                                         # Mulla 2005 Table 3: 12.1% proportional residual error
    addSd  <- 2.1;              label("Additive residual error (mg/L)")                                                 # Mulla 2005 Table 3: 2.1 mg/L additive residual error
  })

  model({
    # 1. Derived covariate terms (canonical AGE is in years; Table 3 uses days)
    age_days <- AGE * 365.25
    if (age_days < 1000) {
      cl_coef <- exp(lcl_pna0) + e_age_cl * age_days
    } else {
      cl_coef <- exp(lcl)
    }
    if (age_days < 4000) {
      vc_per_kg <- exp(lvc)
    } else {
      vc_per_kg <- exp(lvc) + e_age_vc
    }

    # 2. Individual PK parameters (linear weight scaling; log-normal IIV)
    cl <- (cl_coef / CREAT) * WT * exp(etalcl)
    q  <- exp(lq + etalq) * WT
    vc <- vc_per_kg * WT * exp(etalvc)
    vp <- exp(lvp + etalvp) * WT

    # 3. Micro-constants (1/h)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODE system (amounts in mg, time in h)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Observation and combined residual error (mg / L = mg/L)
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
