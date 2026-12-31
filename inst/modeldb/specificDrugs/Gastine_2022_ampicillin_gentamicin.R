Gastine_2022_ampicillin_gentamicin <- function() {
  description <- paste(
    "Joint population PK model for intravenous ampicillin (one compartment)",
    "and gentamicin (two compartments) in neonates with suspected or proven",
    "sepsis in Kenya (Gastine 2022, NeoFosfo trial standard-of-care arm). Both",
    "drugs share one glomerular-filtration clearance; ampicillin adds a",
    "non-filtration clearance. Fixed allometric weight scaling to 70 kg",
    "(exponent 0.75 on clearances, 1 on volumes). The filtration clearance",
    "alone carries a fixed Rhodin postmenstrual-age sigmoid (TM50 47.7 weeks,",
    "Hill 3.4), a fixed exponential postnatal-age maturation from 44.9% of the",
    "mature value at birth (carried from Kane 2021 fosfomycin in the same",
    "cohort), and a power effect of serum creatinine relative to the Ceriotti",
    "age-expected value. IIV on both clearances (correlated) and gentamicin",
    "central volume; proportional residual error per drug. Ampicillin uses",
    "the unsuffixed compartments and output; gentamicin carries the",
    "_gentamicin suffix."
  )
  reference <- paste(
    "Gastine S, Obiero C, Kane Z, Williams P, Readman J, Murunga S, Thitiri J,",
    "Ellis S, Correia E, Nyaoke B, Kipper K, van den Anker J, Sharland M,",
    "Berkley JA, Standing JF. Simultaneous pharmacokinetic/pharmacodynamic",
    "(PKPD) assessment of ampicillin and gentamicin in the treatment of",
    "neonatal sepsis. J Antimicrob Chemother. 2022;77(2):448.",
    "doi:10.1093/jac/dkab413. The postnatal-age function (Gastine Eq. 1) and",
    "the Rhodin maturation constants are printed in the companion analysis of",
    "the same trial: Kane Z, Gastine S, Obiero C, et al. IV and oral",
    "fosfomycin pharmacokinetics in neonates with suspected clinical sepsis.",
    "J Antimicrob Chemother. 2021;76(7):1855. doi:10.1093/jac/dkab083.",
    "Age-expected serum creatinine per Ceriotti F, et al. Clin Chem.",
    "2008;54(3):559-566 (doi:10.1373/clinchem.2007.099648); postmenstrual-age",
    "maturation per Rhodin MM, et al. Pediatr Nephrol. 2009;24(1):67-76",
    "(doi:10.1007/s00467-008-0997-5)."
  )
  vignette <- "Gastine_2022_ampicillin_gentamicin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("central", "central_gentamicin")

  compartmentData <- list(
    central = list(analyte = "ampicillin", units = "mg", specimen = "plasma", verified = TRUE),
    central_gentamicin = list(analyte = "gentamicin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_gentamicin = list(analyte = "gentamicin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Current body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Fixed allometric scaling to a 70 kg adult: exponent 0.75 on the",
        "filtration clearance, the ampicillin non-filtration clearance and",
        "gentamicin Q; exponent 1 on the ampicillin volume and both gentamicin",
        "volumes (Methods 'PK model building'; Results 'PK model",
        "development'). Cohort median 2.8 kg, range 1.56-5.67 kg (Table 1)."
      ),
      source_name = "Weight"
    ),
    PAGE = list(
      description = "Postmenstrual age (gestational age plus postnatal age).",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the fixed Rhodin sigmoid PMA^3.4 / (47.7^3.4 + PMA^3.4) on",
        "the filtration clearance only. Supplied in WEEKS, the scale of the",
        "Rhodin constants (the register default for PAGE is months). The",
        "constants are not printed in Gastine 2022, which cites Rhodin 2009;",
        "they are printed in Kane 2021 (same trial, same group) and match",
        "Standing_2018_ceftriaxone.R and Alabdulkarim_2026_amikacin.R. Must",
        "agree with PNA: PAGE = GA + PNA_days / 7. Cohort gestational age",
        "34-44 weeks (median 38) and postnatal age 0-23 days (Table 1)."
      ),
      source_name = "PMA"
    ),
    PNA = list(
      description = "Postnatal (chronological) age since birth.",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The paper uses postnatal age in DAYS in the maturation function",
        "(Eq. 1; rate constant per day, Kane 2021 Table 2) and in YEARS in",
        "the Ceriotti typical-creatinine polynomial (Eq. 3). The canonical",
        "PNA column is in months; model() recovers days as PNA * 30.4375 and",
        "years as PNA / 12. PNA must be strictly positive: the Ceriotti",
        "polynomial contains ln(PNA_years), so at PNA = 0 the age-expected",
        "creatinine is infinite and the filtration clearance diverges. The",
        "paper does not say how its day-0 patients (Table 1 range 0-23 days)",
        "were handled; supply the exact age at each record (fractional days),",
        "never 0."
      ),
      source_name = "PNA"
    ),
    CREAT = list(
      description = "Measured serum creatinine.",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the filtration clearance as (CREAT / TSCR)^cov_creat_cl_renal",
        "(Eq. 2), where TSCR is the age-expected typical serum creatinine",
        "computed inside the model from postnatal age with the Ceriotti 2008",
        "polynomial printed as Eq. 3: TSCR = -2.37330 - 12.91367 *",
        "ln(PNA_years) + 23.93581 * PNA_years^0.5 (umol/L). No separate",
        "CREAT_REF column is needed. Table 1 reports creatinine at Day 0:",
        "median 96.5, range 35-142 umol/L. Kane 2021 notes the trial assay",
        "was a Jaffe method while Ceriotti used an enzymatic method."
      ),
      source_name = "SCR"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 59,
    n_studies = 1,
    n_observations = 373,
    age_range = "postnatal age 0-23 days (median 1); gestational age 34-44 weeks (median 38)",
    age_median = "1 day",
    weight_range = "1.56-5.67 kg",
    weight_median = "2.8 kg",
    sex_female_pct = 41,
    race_ethnicity = NULL,
    renal_function = "serum creatinine at Day 0 35-142 umol/L (median 96.5)",
    disease_state = paste(
      "hospitalised neonates with suspected or proven (clinical) sepsis",
      "receiving WHO standard-of-care ampicillin plus gentamicin"
    ),
    dose_range = paste(
      "ampicillin 50 mg/kg IV every 12 h (age < 7 days) or every 8 h (> 7",
      "days); gentamicin 3 mg/kg (< 2 kg) or 5 mg/kg (> 2 kg) IV every 24 h"
    ),
    regions = "Kenya (Kilifi County Hospital)",
    notes = paste(
      "Standard-of-care arm of the NeoFosfo open-label randomised trial",
      "(NCT03453177), March 2018 to March 2019 (Methods). 373 concentrations",
      "(181 ampicillin, 192 gentamicin) from 59 neonates, 3-5 samples per",
      "patient (Results; Table 1 prints 273 samples in total, which",
      "disagrees with the text). 16 ampicillin (LLOQ 0.5 mg/L) and 18",
      "gentamicin (LLOQ 0.1 mg/L) samples were below the limit of",
      "quantification. Plasma LC-MS/MS assays (Supplementary methods).",
      "NONMEM 7.4, FOCE-I. Male 35/59 (59%)."
    )
  )

  ini({
    # Structural parameters: typical values standardised to a 70 kg, fully
    # mature subject (Rhodin factor near 1, postnatal factor 1, creatinine at
    # its age-expected value). Methods 'PK model building': 'parameters were
    # scaled to a standard weight of 70 kg'.
    lcl_renal <- log(6.89)
    label("Glomerular-filtration clearance shared by ampicillin and gentamicin, CLGFR, at 70 kg (L/h)")
    # Table 2 'CLGFR (L/h)' = 6.89 (RSE 8%); abstract '6.89 L/h/70 kg'

    lcl_nonrenal <- log(5.3)
    label("Ampicillin non-filtration clearance, CLnon-GFR, at 70 kg (L/h)")
    # Table 2 'CLnon-GFR (L/h)' = 5.3 (RSE 11%); abstract '5.3 L/h/70 kg'

    lvc <- log(52.7)
    label("Ampicillin central volume, VdAmp, at 70 kg (L)")
    # Table 2 'Central VdAmp (L)' = 52.7 (RSE 11%)

    lvc_gentamicin <- log(26.4)
    label("Gentamicin central volume, VdGent, at 70 kg (L)")
    # Table 2 'Central VdGent (L)' = 26.4 (RSE 18%)

    lq_gentamicin <- log(0.956)
    label("Gentamicin intercompartmental clearance, QGent, at 70 kg (L/h)")
    # Table 2 'QGent (L/h)' = 0.956 (RSE 28%)

    lvp_gentamicin <- log(6.69)
    label("Gentamicin peripheral volume at 70 kg (L)")
    # Table 2 'Peripheral VdGent (L)' = 6.69 (RSE 36%)

    # Allometric exponents, fixed a priori
    cov_wt_cl_q <- fixed(0.75)
    label("Allometric exponent of body weight on clearances and Q (unitless)")
    # Methods 'PK model building': 'fixed exponent of 0.75 on clearance terms'

    cov_wt_vc_vp <- fixed(1)
    label("Allometric exponent of body weight on volumes (unitless)")
    # Methods 'PK model building': 'linear scaling on volume terms'; Results: exponent 1 for volume

    # Postmenstrual-age renal maturation (Rhodin 2009), fixed, on CLGFR only
    tmat50 <- fixed(47.7)
    label("Postmenstrual age at 50% of mature renal function (week)")
    # Carried from Kane 2021 Methods equation 'PMA^3.4 / (47.7^3.4 + PMA^3.4)' (same trial; Gastine cites Rhodin 2009 without the constants)

    hill_mat <- fixed(3.4)
    label("Hill coefficient of the postmenstrual-age maturation (unitless)")
    # Carried from Kane 2021 Methods equation 'PMA^3.4 / (47.7^3.4 + PMA^3.4)'

    # Postnatal-age maturation, Eq. 1: thetaM + (1 - thetaM) * (1 - exp(-PNA_days * thetaN)),
    # rewritten exactly as 1 + cl_renal_pna_famp * exp(-cl_renal_pna_kdes * PNA_days)
    # with cl_renal_pna_famp = thetaM - 1 and cl_renal_pna_kdes = thetaN.
    cl_renal_pna_famp <- fixed(-0.551)
    label("Fractional deficit of CLGFR at birth relative to the postnatally matured value, thetaM - 1 (unitless)")
    # Table 2 'PNAfract (%)' = 44.9 FIX, so thetaM - 1 = 0.449 - 1; Kane 2021 Table 2 thetaM = 0.449

    lcl_renal_pna_kdes <- fixed(log(0.117))
    label("Postnatal maturation rate constant of CLGFR, thetaN, per day of postnatal age (1/day)")
    # Table 2 'PNAcoeff' = 0.117 FIX; per-day unit from Kane 2021 Table 2 'thetaN (/day) 0.117'

    # Serum creatinine relative to the Ceriotti age-expected value, Eq. 2
    cov_creat_cl_renal <- -0.423
    label("Exponent of (CREAT / age-expected typical creatinine) on CLGFR (unitless)")
    # Table 2 'Creatinine on CLGFR' = -0.423 (RSE 53%)

    # IIV: Table 2 'IIV (%)' read as CV%, omega^2 = log(1 + CV^2).
    # Correlation 0.30 between the two clearances from the Discussion
    # ('covariance in the final model between the filtration and
    # non-filtration pathways was estimated to be low at 30%');
    # covariance = 0.30 * sqrt(0.13821727 * 0.18740528).
    etalcl_renal + etalcl_nonrenal ~ c(
      0.13821727,
      0.048282897, 0.18740528
    ) # Table 2 IIV 38.5% (CLGFR) and 45.4% (CLnon-GFR); Discussion correlation 30%
    etalvc_gentamicin ~ 0.15258030 # Table 2 'Central VdGent' IIV 40.6%

    # Residual error, proportional per drug
    propSd <- 0.536
    label("Proportional residual error, ampicillin (fraction)")
    # Table 2 'Proportional error (%), ampicillin' = 53.6 (RSE 13%)

    propSd_gentamicin <- 0.293
    label("Proportional residual error, gentamicin (fraction)")
    # Table 2 'Proportional error (%), gentamicin' = 29.3 (RSE 24%)
  })

  model({
    # 1. Derived covariate terms
    pna_days <- PNA * 30.4375
    pna_years <- PNA / 12

    # Rhodin sigmoid on postmenstrual age in weeks
    f_pma <- PAGE^hill_mat / (tmat50^hill_mat + PAGE^hill_mat)

    # Eq. 1 (postnatal-age maturation)
    cl_renal_pna_kdes <- exp(lcl_renal_pna_kdes)
    f_pna <- 1 + cl_renal_pna_famp * exp(-cl_renal_pna_kdes * pna_days)

    # Eq. 3 (Ceriotti age-expected creatinine, umol/L) and Eq. 2
    creat_typ <- -2.37330 - 12.91367 * log(pna_years) + 23.93581 * pna_years^0.5
    f_creat <- (CREAT / creat_typ)^cov_creat_cl_renal

    # 2. Individual parameters. Maturation and creatinine act on the
    # filtration clearance only (Discussion: 'added as a covariate on the
    # filtration-related clearance term only').
    cl_renal <- exp(lcl_renal + etalcl_renal) * (WT / 70)^cov_wt_cl_q * f_pma * f_pna * f_creat
    cl_nonrenal <- exp(lcl_nonrenal + etalcl_nonrenal) * (WT / 70)^cov_wt_cl_q

    # Ampicillin: total CL = filtration + non-filtration
    cl <- cl_renal + cl_nonrenal
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc_vp

    # Gentamicin: CL = filtration clearance alone
    cl_gentamicin <- cl_renal
    vc_gentamicin <- exp(lvc_gentamicin + etalvc_gentamicin) * (WT / 70)^cov_wt_vc_vp
    q_gentamicin <- exp(lq_gentamicin) * (WT / 70)^cov_wt_cl_q
    vp_gentamicin <- exp(lvp_gentamicin) * (WT / 70)^cov_wt_vc_vp

    # 3. Micro-constants
    kel <- cl / vc
    kel_gentamicin <- cl_gentamicin / vc_gentamicin
    k12_gentamicin <- q_gentamicin / vc_gentamicin
    k21_gentamicin <- q_gentamicin / vp_gentamicin

    # 4. ODE system (intravenous dosing into each central compartment)
    d/dt(central) <- -kel * central
    d/dt(central_gentamicin) <- -kel_gentamicin * central_gentamicin -
      k12_gentamicin * central_gentamicin + k21_gentamicin * peripheral1_gentamicin
    d/dt(peripheral1_gentamicin) <- k12_gentamicin * central_gentamicin -
      k21_gentamicin * peripheral1_gentamicin

    # 5. Observation and error
    Cc <- central / vc
    Cc_gentamicin <- central_gentamicin / vc_gentamicin
    Cc ~ prop(propSd)
    Cc_gentamicin ~ prop(propSd_gentamicin)
  })
}
