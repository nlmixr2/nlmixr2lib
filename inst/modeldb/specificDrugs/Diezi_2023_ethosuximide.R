Diezi_2023_ethosuximide <- function() {
  description <- paste(
    "Two-compartment population PK model for oral ethosuximide in healthy adult",
    "volunteers comparing lipid multiparticulate (LMP) granule formulations",
    "(granules A and B) with the reference Zarontin syrup (Diezi 2023).",
    "First-order absorption uses formulation-specific rate constants and BSVs",
    "for syrup versus granules; central volume of distribution scales linearly",
    "with body weight centered on 67.2 kg."
  )
  reference <- paste(
    "Diezi L, Dao K, Jullien V, Roussel-Maupetit C, Burton I, Andre P,",
    "Bardinet C, Rothuizen LE, Chtioui H, Manso-Silvan MA, Guittet C,",
    "Brunner-Ferber F, Vandenhende F, Chiron C, Granier LA, Buclin T.",
    "An innovative ethosuximide granule formulation designed for pediatric use:",
    "Comparative pharmacokinetics, safety, tolerability, and palatability",
    "profile versus reference syrup. Pharmacol Res Perspect.",
    "2023;11(1):e01032. doi:10.1002/prp2.1032"
  )
  vignette <- "Diezi_2023_ethosuximide"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Baseline body weight centered on the pooled study median of 67.2 kg",
        "(range 56-87 kg). Enters Vc/F linearly as",
        "1 + cov_wt_vc * (WT - 67.2) / 67.2 (Eq. 1 and Table 2 note).",
        "Estimated in healthy adults only; becomes non-positive below",
        "WT = 27.9 kg and should not be extrapolated to pediatric weights."
      ),
      source_name        = "WT"
    ),
    FORM_GRANULE = list(
      description        = "Formulation indicator: 1 = ethosuximide LMP granules (formulation A or B), 0 = reference Zarontin syrup",
      units              = "(binary)",
      type               = "binary",
      reference_category = 0,
      notes              = paste(
        "Per-dose-period indicator. Comparator (0) is the marketed reference",
        "Zarontin oral syrup (50 mg/mL, Pfizer); 1 represents either lipid",
        "multiparticulate granule formulation (granules A or optimized",
        "granules B, pooled into a single absorption rate constant",
        "ka_granulesA&B in the final model). Selects both the typical ka and",
        "its formulation-specific BSV."
      ),
      source_name        = "formulation"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description        = "Age",
      units              = "years",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Screened in stepwise forward selection and backward elimination",
        "(Section 2.5); not retained in the final model (adult range 19-40 years)."
      )
    ),
    SEXF = list(
      description        = "Sex indicator (1 = female, 0 = male)",
      units              = "(binary)",
      type               = "binary",
      reference_category = 0,
      notes              = paste(
        "Screened as gender in stepwise forward selection and backward",
        "elimination (Section 2.5); not retained in the final model."
      )
    )
  )

  compartmentData <- list(
    depot       = list(analyte = "ethosuximide", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "ethosuximide", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ethosuximide", units = "mg", specimen = "plasma", verified = TRUE)
  )

  dosing <- "depot"

  population <- list(
    species        = "human",
    n_subjects     = 12L,
    n_studies      = 1L,
    age_range      = "19-40 years (Panel A: 26 +/- 7, range 21-40; Panel B: 22 +/- 2, range 19-26)",
    weight_range   = "56-87 kg (Panel A: 67 +/- 10, range 60-87; Panel B: 69 +/- 7, range 56-75)",
    weight_median  = "67.2 kg",
    sex_female_pct = 41.7,
    disease_state  = "healthy adult volunteers",
    dose_range     = "10 mg/kg single oral dose (granules A, granules B, or reference Zarontin syrup) in two 3-way crossover panels",
    regions        = "Switzerland (single center, CHUV Lausanne; EudraCT 2013-004687-61)",
    notes          = paste(
      "Pooled healthy adult data from Panel A (n = 6, 4F/2M: granules A,",
      "placebo, Zarontin syrup) and Panel B (n = 6, 1F/5M: granules B,",
      "placebo, Zarontin syrup). Plasma samples collected pre-dose and at",
      "10, 20, 30, 45 min, 1, 2, 3, 4, 6, 9, 24, 48, 72, 96, 168, 336, and",
      "504 h post-dose (HPLC-UV, LOQ 0.1 ug/mL). Fitted in NONMEM 7.1.0",
      "(FOCEI). Demographics reported in Results Sections 3.1 and 3.2;",
      "WTmedian = 67.2 kg in Table 2 footnote."
    )
  )

  ini({
    # Structural PK parameters (Table 2, Final model)
    lcl <- log(0.569)
    label("Apparent clearance CL/F (L/h)") # Table 2 'CL (L/h)' = 0.569 (RSE 4%)
    lvc <- log(31.3)
    label("Apparent central volume of distribution Vc/F at 67.2 kg (L)") # Table 2 'Vc (L)' = 31.3 (RSE 4%)
    lq <- log(10.2)
    label("Apparent intercompartmental clearance Q/F (L/h)") # Table 2 'Q (L/h)' = 10.2 (RSE 18%)
    lvp <- log(13.9)
    label("Apparent peripheral volume of distribution Vp/F (L)") # Table 2 'Vp (L)' = 13.9 (RSE 9%)
    lka_syrup <- log(5.59)
    label("First-order absorption rate constant for reference syrup (1/h)") # Table 2 'kasyrup (h-1)' = 5.59 (RSE 36%)
    lka_granule <- log(2.06)
    label("First-order absorption rate constant for LMP granules A and B (1/h)") # Table 2 'kagranulesA&B (h-1)' = 2.06 (RSE 19%)

    # Covariate effects (Eq. 1 and Table 2)
    cov_wt_vc <- 1.71
    label("Linear fractional effect of body weight on Vc/F centered at 67.2 kg (unitless)") # Table 2 'theta_weight' = 1.71 (RSE 11%)

    # Between-subject variability: omega^2 = log((BSV%/100)^2 + 1) from Table 2 BSV(%)
    etalcl ~ 0.030506 # Table 2 'CL' BSV = 17.6% (RSE 12%), omega^2 = log(0.176^2 + 1)
    etalvc ~ 0.006865 # Table 2 'Vc' BSV = 8.3% (RSE 21%), omega^2 = log(0.083^2 + 1)
    etalka_syrup ~ 1.206243 # Table 2 'kasyrup' BSV = 153% (RSE 16%), omega^2 = log(1.53^2 + 1); sqrt(omega^2) = 1.098 matching text CV 110%
    etalka_granule ~ 0.361583 # Table 2 'kagranulesA&B' BSV = 66% (RSE 19%), omega^2 = log(0.66^2 + 1); sqrt(omega^2) = 0.601 matching text CV 61%

    # Residual error: combined additive and proportional (Results Section 3.4 and Table 2)
    propSd <- 0.156
    label("Proportional residual error SD (fraction)") # Table 2 'sigma_prop (CV%)' = 0.156 (RSE 10%), reported as fraction
    addSd <- 0.027
    label("Additive residual error SD (ug/mL)") # Table 2 'sigma_add (CV%)' = 0.027 (RSE 11%), SD in ug/mL (CV% header is a table typo)
  })

  model({
    # 1. Derived covariate terms
    wt_vc <- 1 + cov_wt_vc * (WT - 67.2) / 67.2

    # 2. Individual PK parameters
    ka_syrup   <- exp(lka_syrup + etalka_syrup)
    ka_granule <- exp(lka_granule + etalka_granule)
    ka         <- ka_syrup * (1 - FORM_GRANULE) + ka_granule * FORM_GRANULE
    cl         <- exp(lcl + etalcl)
    vc         <- exp(lvc + etalvc) * wt_vc
    q          <- exp(lq)
    vp         <- exp(lvp)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODE system
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                                k12 * central - k21 * peripheral1

    # 5. Observation and error (mg / L = ug / mL)
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
