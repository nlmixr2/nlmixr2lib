FDA_2010_alfuzosin <- function() {
  description <- "Two-compartment population PK model for oral alfuzosin (solution and extended-release tablet) in pediatric patients (2-16 years) with elevated detrusor leak point pressure of neuropathic etiology"
  reference <- paste(
    "U.S. Food and Drug Administration (FDA). Clinical Pharmacology and",
    "Biopharmaceutics Review (including Pharmacometrics Review): Uroxatral",
    "(alfuzosin HCl), NDA 021287 / SUPPL-16 (Pediatric Efficacy Supplement),",
    "decision date 2010-12-15 (signed 2010-12-10; Reference ID 2875057).",
    "Sponsor (sanofi-aventis) Population PK Analysis Report (Study POH0209),",
    "Table 5 (review pp. 50-51; PDF pp. 47-48).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/21287s016_Alfuzosin_Cllinpharmltr.pdf"
  )
  vignette <- "FDA_2010_alfuzosin"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Related linearly to apparent clearance: CL/F (L/h) = 7.88 + 0.535 * WT",
        "(FDA review p. 50 / PDF p. 47; Table 5). Pediatric popPK cohort spanned",
        "approximately 10-88 kg (Figure 4, review p. 46 / PDF p. 43)."
      ),
      source_name        = "WT"
    ),
    FORM_SOLUTION = list(
      description        = "Oral-solution formulation indicator (1 = 0.2 mg/mL oral solution, 0 = 1.5 mg extended-release pediatric tablet)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (1.5 mg extended-release pediatric tablet; typical Ka = 0.0990 1/h)",
      notes              = paste(
        "The FDA review writes Ka (1/h) = TVKA + theta(6) * (1 - FORN) with",
        "FORN = 1 for tablet and FORN = 0 for solution (review pp. 50-51 / PDF",
        "pp. 47-48, Table 5 footnote a). Defining FORM_SOLUTION = 1 - FORN keeps",
        "the tablet as the reference category (Ka = 0.0990 1/h) and applies the",
        "positive additive shift theta(6) = 0.194 1/h directly for the oral",
        "solution (typical Ka = 0.293 1/h). Children 2-7 years received oral",
        "solution TID; children/adolescents 8-16 years received ER tablets BID."
      ),
      source_name        = "FORN (FORM_SOLUTION = 1 - FORN)"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex indicator (female)",
      units       = "(binary)",
      type        = "binary",
      notes       = "Screened in Study POH0209 (n = 209); not statistically significant and not retained in the final model (FDA review p. 50 / PDF p. 47).",
      source_name = "Sex"
    ),
    AGE = list(
      description = "Age",
      units       = "years",
      type        = "continuous",
      notes       = "Screened in Study POH0209 (n = 209; range 2-16 years); not statistically significant after inclusion of body weight and not retained in the final model (FDA review p. 50 / PDF p. 47).",
      source_name = "Age"
    ),
    RACE = list(
      description = "Race",
      units       = "(categorical)",
      type        = "categorical",
      notes       = "Screened in Study POH0209 (n = 209); not statistically significant and not retained in the final model (FDA review p. 50 / PDF p. 47).",
      source_name = "Race"
    ),
    CRCL = list(
      description = "Creatinine clearance",
      units       = "mL/min",
      type        = "continuous",
      notes       = "Screened in Study POH0209 (n = 209); not statistically significant and not retained in the final model (FDA review p. 50 / PDF p. 47).",
      source_name = "CLCR"
    ),
    DOSE = list(
      description = "Dose group (0.1 vs 0.2 mg/kg/day)",
      units       = "mg/kg/day",
      type        = "binary",
      notes       = "Screened as a binary covariate (0.1 vs 0.2 mg/kg/day) in Study POH0209 (n = 209); not statistically significant and not retained in the final model (FDA review p. 50 / PDF p. 47).",
      source_name = "Dose"
    )
  )

  compartmentData <- list(
    depot       = list(analyte = "alfuzosin", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "alfuzosin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "alfuzosin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species        = "human",
    n_subjects     = 209L,
    n_observations = 841L,
    n_studies      = 3L,
    age_range      = "2-16 years",
    weight_range   = "approx. 10-88 kg (read from Figure 4; text compares ~10 kg vs ~70 kg)",
    disease_state  = "pediatric patients with elevated detrusor leak point pressure (>= 40 cm H2O) of neuropathic etiology, with or without hydronephrosis",
    dose_range     = "0.1 or 0.2 mg/kg/day orally (0.2 mg/mL solution TID for ages 2-7 years, ceiling 7.5 mg/day; 1.5 mg ER tablet BID for ages 8-16 years, ceiling 10 mg/day)",
    formulations   = "oral solution (n = 134, 572 samples) and extended-release tablet (n = 75, 269 samples)",
    notes          = paste(
      "Sponsor (sanofi-aventis) pooled population PK analysis (Study POH0209)",
      "across Studies PKM6270, EFC5722, and EFC6269 (FDA review pp. 46, 50-51 /",
      "PDF pp. 43, 47-48). Baseline sex, race, and numeric weight summary",
      "statistics for the 209-patient popPK dataset were not tabulated in the",
      "FDA review."
    )
  )

  ini({
    # Structural PK parameters (FDA review Table 5, p. 51 / PDF p. 48; equations p. 50 / PDF p. 47)
    lcl <- log(7.88);          label("Intercept of apparent clearance at WT = 0 kg (L/h)")             # Table 5, theta(1) 'CL/F, L/h' = 7.88 (RSE 22.2%, 95% CI [4.37, 11.4])
    lvc <- log(12.9);          label("Apparent central volume of distribution (L)")                    # Table 5, theta(2) 'V2/F, L' = 12.9 (RSE 21.8%, 95% CI [7.31, 18.6])
    lq  <- fixed(log(5.7));    label("Apparent intercompartmental clearance (L/h)")                    # Table 5, theta(3) 'Q/F, L/h' = 'Fixed to 5.7'
    lvp <- log(185);           label("Apparent peripheral volume of distribution (L)")                 # Table 5, theta(4) 'V3/F, L' = 185 (RSE 15.7%, 95% CI [127, 243])
    lka <- log(0.0990);        label("First-order absorption rate constant for ER tablet (1/h)")       # Table 5, theta(5) 'Ka, h-1' = 0.0990 (RSE 11.5%, 95% CI [0.0761, 0.122]); 'Ka for tablet = theta(5)'

    # Covariate effects (FDA review p. 50 / PDF p. 47 equations; Table 5, p. 51 / PDF p. 48)
    e_form_solution_ka <- 0.194; label("Additive shift in absorption rate constant for oral solution vs tablet (1/h)") # Table 5, theta(6) 'formulation effect on Ka' = 0.194 (RSE 11.9%, 95% CI [0.147, 0.240]); 'Ka for solution = theta(5) + theta(6)'
    e_wt_cl            <- 0.535; label("Linear body-weight slope on apparent clearance (L/h/kg)")                     # Table 5, theta(7) 'body weight effect on CL/F' = 0.535 (RSE 14.1%, 95% CI [0.383, 0.686]); CL/F = 7.88 + 0.535 * WT

    # Inter-individual variability (diagonal OMEGA; Table 5 reports CV% = 100 * sqrt(omega^2),
    # confirmed by all four 95% CIs matching 100 * sqrt(omega^2 * (1 +/- 2 * RSE)), e.g.
    # V3/F 159% with RSE 20.8% -> 100 * sqrt(1.59^2 * (1 +/- 2 * 0.208)) = [121.5, 189.2] vs printed [121, 189]).
    etalcl ~ 0.178084 # Table 5, IIV 'CL/F' = 42.2% CV (RSE 12.4%, 95% CI [36.6, 47.1], shrinkage 11.2%); omega^2 = 0.422^2
    etalvc ~ 0.330625 # Table 5, IIV 'V2/F' = 57.5% CV (RSE 46.9%, 95% CI [14.4, 80.1], shrinkage 72.4%); omega^2 = 0.575^2
    etalvp ~ 2.5281   # Table 5, IIV 'V3/F' = 159% CV (RSE 20.8%, 95% CI [121, 189], shrinkage 74.1%); omega^2 = 1.59^2
    etalka ~ 0.1521   # Table 5, IIV 'Ka' = 39.0% CV (RSE 23.0%, 95% CI [28.7, 47.1], shrinkage 42.3%); omega^2 = 0.390^2

    # Residual error (proportional)
    propSd <- 0.365; label("Proportional residual error SD (fraction)") # Table 5, Residual variability sigma = 36.5% (RSE 7.84%, 95% CI [33.5, 39.3], shrinkage 68.4%)
  })

  model({
    # Typical and individual PK parameters (FDA review p. 50 / PDF p. 47; Table 5)
    tvcl <- exp(lcl) + e_wt_cl * WT
    cl   <- tvcl * exp(etalcl)
    vc   <- exp(lvc + etalvc)
    q    <- exp(lq)
    vp   <- exp(lvp + etalvp)
    tvka <- exp(lka) + e_form_solution_ka * FORM_SOLUTION
    ka   <- tvka * exp(etalka)

    # Micro-constants (1/h)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment ODE system with first-order absorption (amounts in mg)
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Plasma concentration (mg/L * 1000 = ng/mL) and proportional residual error
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
