Birbeck_2019_levetiracetam <- function() {
  description <- "One-compartment population PK model for enteral levetiracetam in children with cerebral malaria"
  reference <- paste(
    "Birbeck GL, Herman ST, Capparelli EV, Dzinjalamala FK, Abdel Baki SG,",
    "Mallewa M, Toto NM, Postels DG, Gardiner JC, Taylor TE, Seydel KB (2019).",
    "A clinical trial of enteral Levetiracetam for acute seizures in pediatric",
    "cerebral malaria. BMC Pediatrics 19:399. doi:10.1186/s12887-019-1766-2"
  )
  vignette <- "Birbeck_2019_levetiracetam"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Time-fixed (admission body weight). Standard allometric scaling",
        "(Holford et al. 2013, ref 16): WT^0.75 on apparent clearance (CL/F)",
        "and WT^1 on apparent volume of distribution (V/F). Unnormalized",
        "(per 1 kg) so that ini() values match Table 2 verbatim (V in L/kg",
        "and CL in L/h/kg^0.75). Typical 3.5-year-old child weighs 12 kg",
        "(Results 'PK')."
      ),
      source_name        = "WT"
    ),
    CREAT = list(
      description        = "Admission serum creatinine",
      units              = "mg/dL",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Time-fixed admission serum creatinine in mg/dL (observed range",
        "0.33-1.84 mg/dL; exclusion criterion > 2.0 mg/dL). Applied as a",
        "power function (CREAT / 0.58)^e_creat_cl on CL/F with reference",
        "0.58 mg/dL (Results 'PK': typical 3.5-year-old weighing 12 kg with",
        "SCr = 0.58 mg/dL has CL/F = 0.091 L/h/kg; 0.169 * 12^0.75 / 12 =",
        "0.0908 L/h/kg, and (1.84 / 0.33)^1.37 = 10.5-fold change across",
        "the observed SCr range, matching 'predicted to change 10 fold')."
      ),
      source_name        = "SCr"
    ),
    MIX_LAGGED_ABS = list(
      description        = "Slow-absorption dose indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (normal absorption, no lag time)",
      notes              = paste(
        "Binary indicator (0 = normal absorption with zero lag time;",
        "1 = slow absorption with 1.96 h lag time). Methods 'PK studies'",
        "defined slow absorption as early (< 4 h post-dose) concentrations",
        "< 30% of individual predicted and modelled those doses with an",
        "absorption lag time. Observed in 4 doses (8% of administered doses;",
        "Results 'PK'). Set MIX_LAGGED_ABS = 0 for typical-patient",
        "predictions (reproducing the solid curve in Figure 1); draw",
        "Bernoulli(0.08) for cohort simulations including delayed absorption."
      ),
      source_name        = "slow absorption"
    )
  )

  # Covariates screened in the exploratory covariate analysis (Methods 'PK
  # studies'; OFV reduction >= 7.88, p < 0.005 required for inclusion) but not
  # retained in the final model. Documentation only -- none is referenced in
  # model().
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units       = "months",
      type        = "continuous",
      notes       = paste(
        "Screened in exploratory covariate analysis (Methods 'PK studies');",
        "not retained. Inclusion range 24-83 months; dose-escalation mean",
        "54.3 (median 53, range 26-81) months (Table 1); RCT eLVT arm mean",
        "41.4 (SD 10.6) months (Table 3)."
      )
    ),
    AST = list(
      description = "Aspartate aminotransferase (liver function test)",
      units       = "U/L",
      type        = "continuous",
      notes       = paste(
        "Liver function tests (AST, ALT, bilirubin per Additional file 2)",
        "were screened in the exploratory covariate analysis (Methods 'PK",
        "studies') and not retained in the final model."
      )
    ),
    ALT = list(
      description = "Alanine aminotransferase (liver function test)",
      units       = "U/L",
      type        = "continuous",
      notes       = paste(
        "Liver function tests were screened in the exploratory covariate",
        "analysis (Methods 'PK studies') and not retained in the final model."
      )
    ),
    TBILI = list(
      description = "Total serum bilirubin (liver function test)",
      units       = "mg/dL",
      type        = "continuous",
      notes       = paste(
        "Liver function tests were screened in the exploratory covariate",
        "analysis (Methods 'PK studies') and not retained in the final model."
      )
    )
  )

  compartmentData <- list(
    depot   = list(analyte = "levetiracetam", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "levetiracetam", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species        = "human",
    n_subjects     = 30L,
    n_studies      = 2L,
    age_range      = "24-83 months (inclusion); dose-escalation median 53 (range 26-81) months; RCT eLVT arm mean 41.4 (SD 10.6) months",
    weight_range   = "typical 12 kg at 3.5 years (individual cohort weight range not tabulated)",
    sex_female_pct = 46.7,
    race_ethnicity = "(not reported; Malawian pediatric cohort)",
    disease_state  = "Acute pediatric cerebral malaria (Blantyre Coma Score <= 2, P. falciparum infection, seizures within past 24 h)",
    dose_range     = "Enteral levetiracetam (100 mg/mL oral solution via NGT or PO): 40 mg/kg loading dose then 30 mg/kg Q12h for 72 h (4/23 RCT children escalated to 60 mg/kg load then 45 mg/kg Q12h)",
    regions        = "Malawi (Paediatric Research Ward, Queen Elizabeth Central Hospital, Blantyre)",
    renal_function = "Admission SCr range 0.33-1.84 mg/dL (exclusion > 2.0 mg/dL); typical reference 0.58 mg/dL; 5/30 eLVT children had SCr >= 0.9 mg/dL",
    n_observations = "131 plasma levetiracetam concentrations from 30 children (HPLC; dose-escalation at 0, 1.5, 4, 12, 24, 36, 40, 84 h; RCT at 0, 7, 24 h and 4-40 h post last dose)",
    notes          = paste(
      "Pooled PK analysis of the dose-escalation study (NCT01660672, n = 7,",
      "Table 1) and open-label RCT eLVT arm (NCT01982812, n = 23, Table 3).",
      "Table 2 caption prints 'n = 7' in error; Results 'PK' confirms 131",
      "concentrations from 30 subjects."
    )
  )

  ini({
    # Structural PK parameters (Table 2; NONMEM v7.2 FOCE, 1000-replicate bootstrap)
    lka   <- log(1.37)  ; label("First-order absorption rate constant (1/h)")                                 # Table 2: KA = 1.37 hr^-1 (SE 0.286; BS median 1.25, 95% CI 0.553-2.37)
    lcl   <- log(0.169) ; label("Apparent clearance per kg^0.75 at SCr 0.58 mg/dL (L/h/kg^0.75)")             # Table 2: CL = 0.169 L/h/kg^0.75 (SE 0.015; BS median 0.171, 95% CI 0.145-0.206)
    lvc   <- log(0.711) ; label("Apparent central volume of distribution per kg (L/kg)")                      # Table 2: V = 0.711 L/kg (SE 0.06; BS median 0.696, 95% CI 0.562-0.825)
    ltlag <- log(1.96)  ; label("Absorption lag time for slow-absorption doses (h)")                          # Table 2: Lag time = 1.96 h (SE 0.038; BS median 1.54, 95% CI 0.258-3.97)

    # Allometric scaling exponents (Methods 'PK studies', standard allometry ref 16; Table 2 units)
    e_wt_cl <- fixed(0.75) ; label("Allometric body weight exponent on apparent clearance (unitless)")        # Methods 'PK studies': standard allometric approach (ref 16); Table 2 CL units L/h/kg^0.75
    e_wt_vc <- fixed(1)    ; label("Allometric body weight exponent on apparent volume (unitless)")           # Methods 'PK studies': standard allometric approach (ref 16); Table 2 V units L/kg

    # Renal-function covariate effect on apparent clearance (Table 2; Results 'PK')
    e_creat_cl <- -1.37 ; label("Power exponent of admission serum creatinine on apparent clearance (unitless)") # Table 2: SCR factor = -1.37 (SE 0.343; BS median -1.34, 95% CI -2.06 to -0.631)

    # Inter-individual variability (Table 2; log-normal variance omega^2 = log(CV^2 + 1))
    etalcl ~ 0.169658 # Table 2: BSV-CL = 43% (SE 6%, BS median 42%, 95% CI 28-56%); log(0.43^2 + 1) = 0.169658
    etalvc ~ 0.060625 # Table 2: BSV-V = 25% (SE 5%, BS median 22%, 95% CI 5-39%); log(0.25^2 + 1) = 0.060625

    # Residual unexplained variability -- NOT reported in Birbeck 2019 (Table 2,
    # text, or Additional files 1-6). Held at 0 rather than invented; see
    # vignette Assumptions and deviations.
    propSd <- fixed(0) ; label("Proportional residual error; 0 -- not reported in the source (fraction)")     # Not reported in Birbeck 2019
  })

  model({
    # 1. Individual PK parameters
    ka   <- exp(lka)
    cl   <- exp(lcl + etalcl) * WT^e_wt_cl * (CREAT / 0.58)^e_creat_cl
    vc   <- exp(lvc + etalvc) * WT^e_wt_vc
    tlag <- exp(ltlag) * MIX_LAGGED_ABS

    # 2. Micro-constants
    kel <- cl / vc

    # 3. One-compartment ODE system with first-order enteral absorption
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 4. Conditional absorption lag time for slow-absorption doses
    alag(depot) <- tlag

    # 5. Observation (mg / L = ug/mL) and residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
