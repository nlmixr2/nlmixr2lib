Engbers_2020_ibuprofen <- function() {
  description <- "Enantiomer-specific population PK model for intravenous racemic ibuprofen in preterm neonates treated for patent ductus arteriosus (Engbers 2020). Two parallel one-compartment models with linear elimination, one for the pharmacologically active S-ibuprofen and one for R-ibuprofen, each dosed with half of the racemic dose and with no chiral inversion. S-ibuprofen clearance matures with postnatal age (power exponent 2.25, reference 6 days) and gestational age (power exponent 5.81, reference 26 weeks) and is 3.11-fold higher in neonates born small for gestational age; R-ibuprofen clearance increases linearly with postnatal age (32.3 mL/h per day around 189 mL/h at 6 days). Both volumes scale with current body weight through one shared power exponent (0.456, reference 860 g). Correlated IIV on S-ibuprofen clearance and volume; proportional residual error for S-ibuprofen and combined proportional + additive error for R-ibuprofen."
  reference <- "Engbers AGJ, Flint RB, Voller S, de Klerk JCA, Reiss IKM, Andriessen P, Liem KD, Degraeuwe PLJ, Croubels S, Millecam J, Allegaert K, Simons SHP, Knibbe CAJ. Enantiomer specific pharmacokinetics of ibuprofen in preterm neonates with patent ductus arteriosus. Br J Clin Pharmacol. 2020;86(10):2028-2039. doi:10.1111/bcp.14298"
  vignette <- "Engbers_2020_ibuprofen"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("central_s_enant", "central_r_enant")

  # What each ODE state holds, in what amount units, in what biological matrix.
  paper_specific_parameters <- c("cov_small_for_gestational_age_cl_s_enant")

  compartmentData <- list(
    central_s_enant = list(analyte = "S-ibuprofen", units = "mg", specimen = "plasma", verified = TRUE),
    central_r_enant = list(analyte = "R-ibuprofen", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    PNA = list(
      description = "Postnatal age (chronological since birth). Time-varying.",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = "Engbers 2020 Table 2 states PNA in DAYS with the reference 6 days for both clearances: CLS uses (PNA/6 days)^theta and CLR uses CLR,pop + theta * (PNA - 6 days). model() recovers days with PNA * 30.4375. Supply PNA as time-varying (it advances by 1 day per 24 h of treatment); the clearances change over a 3-day course. CLR becomes negative below PNA = 6 - 189/32.3 = 0.15 days, outside the observed range (PNA at treatment start 1-12 days, observations at 2-18 days).",
      source_name = "PNA"
    ),
    GA = list(
      description = "Gestational age at birth. Time-fixed per subject.",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on S-ibuprofen clearance, (GA / 26 weeks)^5.81 (Engbers 2020 Table 2). Observed range 24.0-30.1 weeks.",
      source_name = "GA"
    ),
    WT = list(
      description = "Current body weight. Time-varying.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Engbers 2020 Table 2 states WT in grams with reference 860 g; model() uses WT / 0.86 with WT in kg. One power exponent (0.456) is shared by the S- and R-ibuprofen volumes (Results, 'Population PK model of S- and R-ibuprofen'). The source interpolated weight linearly between measurements. Observed range 0.45-1.59 kg.",
      source_name = "WT"
    ),
    SMALL_FOR_GESTATIONAL_AGE = list(
      description = "Small for gestational age indicator (1 = birth weight below the 10th percentile of the gestational-age-specific birth-weight curve, 0 = appropriate for gestational age).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (appropriate for gestational age, AGA)",
      notes = "Multiplies the typical S-ibuprofen clearance by 3.11^SMALL_FOR_GESTATIONAL_AGE (Engbers 2020 Table 2, theta_SGA 'only applied for SGA preterm neonates'). SGA was defined as birth weight below the 10th percentile of the Dutch birth-weight charts of Hoftiezer 2019 (Engbers 2020 Results and reference 19). 7 of 67 neonates were SGA.",
      source_name = "SGA"
    )
  )

  covariatesDataExcluded <- list(
    WT_BIRTH = list(
      description = "Birth weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested on S-ibuprofen clearance and volume but not retained (Engbers 2020 Results, 'Population PK model of S-ibuprofen'). Cohort median 0.87 kg (range 0.47-1.45 kg).",
      source_name = "birth weight"
    ),
    PAGE = list(
      description = "Postmenstrual age.",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested but not retained; Engbers 2020 avoided entering PMA alongside the correlated PNA (Methods, 'PK model development').",
      source_name = "PMA"
    ),
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Significant on the S-ibuprofen volume, slightly more so than WT in the backward elimination, but WT was kept instead on goodness-of-fit grounds (Engbers 2020 Results, 'Population PK model of S-ibuprofen'). 32 of 67 neonates were female.",
      source_name = "sex"
    ),
    BILI = list(
      description = "Total serum bilirubin.",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested but not retained; missing values imputed with the population median (Engbers 2020 Methods). Cohort median 94.9 umol/L.",
      source_name = "bilirubin"
    ),
    ALB = list(
      description = "Serum albumin.",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested but not retained; missing values imputed with the population median (Engbers 2020 Methods). Cohort median 28.7 g/L.",
      source_name = "albumin"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 67L,
    n_studies = 1L,
    n_observations = 210L,
    age_range = "Gestational age 24.0-30.1 weeks (median 26.1); postnatal age at treatment start 1-12 days (median 3); observations at postnatal ages 2-18 days",
    weight_range = "Current weight 0.45-1.59 kg (median 0.83); birth weight 0.47-1.45 kg (median 0.87)",
    sex_female_pct = 47.8,
    race_ethnicity = NULL,
    disease_state = "Preterm neonates (born before 32 weeks of gestation) treated with intravenous ibuprofen for patent ductus arteriosus; 60 appropriate and 7 small for gestational age.",
    dose_range = "Racemic ibuprofen (Pedea) as 15-min (0-30 min) IV infusions, standard of care at 4 Dutch/Belgian NICUs; first-cycle loading dose median 11 (5-23) mg/kg, maintenance median 6 (4-15) mg/kg every 24 h; up to three treatment cycles.",
    regions = "Netherlands and Belgium (DINO study, NCT02421068)",
    co_medication = "Fluconazole in 19 of 67 neonates (tested, no effect retained).",
    notes = "Engbers 2020 Table 1. 210 plasma samples (S- and R-ibuprofen measured in each) from opportunistic sampling; LLOQ 1 mg/L for both enantiomers, with 2% of S- and 69% of R-ibuprofen samples below it (M3 method). Four neonates dosed gastro-enterally (1 sample each) were excluded."
  )

  ini({
    # S-ibuprofen (Engbers 2020 Table 2, 'R- and S-ibuprofen' final-model column).
    # Typical values refer to an AGA neonate with PNA 6 days, GA 26 weeks, WT 860 g.
    lcl_s_enant <- log(0.00398); label("S-ibuprofen clearance, typical AGA neonate at PNA 6 d, GA 26 wk (L/h)") # Table 2 CLS,pop 3.98 mL/h (RSE 8%)
    lvc_s_enant <- log(0.231); label("S-ibuprofen volume of distribution at WT 860 g (L)") # Table 2 VS,pop 231 mL (RSE 5%)
    cov_pna_cl_s_enant <- 2.25; label("Power exponent of postnatal age (PNA/6 days) on S-ibuprofen clearance (unitless)") # Table 2 theta_PNA,S 2.25 (RSE 6%)
    cov_ga_cl_s_enant <- 5.81; label("Power exponent of gestational age (GA/26 weeks) on S-ibuprofen clearance (unitless)") # Table 2 theta_GA 5.81 (RSE 15%)
    cov_small_for_gestational_age_cl_s_enant <- 3.11; label("Multiplicative factor on S-ibuprofen clearance for small-for-gestational-age neonates (unitless)") # Table 2 theta_SGA 3.11 (RSE 34%)

    # Shared body-weight exponent on both volumes. The Table 2 cell for the joint
    # model is empty; the Results text gives the joint estimate.
    cov_wt_vc <- 0.456; label("Power exponent of current weight (WT/860 g) shared by the S- and R-ibuprofen volumes (unitless)") # Results 'Population PK model of S- and R-ibuprofen': 1 exponent of 0.456 (RSE 36%)

    # R-ibuprofen (Engbers 2020 Table 2, 'R- and S-ibuprofen' column).
    lcl_r_enant <- log(0.189); label("R-ibuprofen clearance at PNA 6 d (L/h)") # Table 2 CLR,pop 189 mL/h (RSE 24%); the Abstract's 18 mL/h drops a digit
    cov_pna_cl_r_enant <- 0.0323; label("Linear slope of R-ibuprofen clearance on postnatal age in days (L/h/day)") # Table 2 theta_PNA,R 32.3 mL/h per day (RSE 48%)
    lvc_r_enant <- log(0.303); label("R-ibuprofen volume of distribution at WT 860 g (L)") # Table 2 VR,pop 303 mL (RSE 15%)

    # IIV on CLS and VS. Table 2 reports IIV as % (46.7 and 25.9), converted to
    # log-normal variances with omega^2 = log(CV^2 + 1); the 'Covariance IIV CLS ~ VS (%)'
    # row (48.1) is read as the correlation coefficient in percent, so
    # cov = 0.481 * sqrt(0.197283 * 0.064927) = 0.054438.
    # No IIV on CLR or VR could be identified.
    etalcl_s_enant + etalvc_s_enant ~ c(
      0.197283,
      0.054438, 0.064927
    ) # Table 2: IIV CLS 46.7% (RSE 21%), IIV VS 25.9% (RSE 19%), correlation 48.1% (RSE 36%)

    # Residual error (Table 2).
    propSd_s_enant <- 0.298; label("S-ibuprofen proportional residual error (fraction)") # Table 2 proportional error 29.8% (RSE 10%)
    propSd_r_enant <- 0.630; label("R-ibuprofen proportional residual error (fraction)") # Table 2 proportional error 63.0% (RSE 23%)
    addSd_r_enant <- 1.09; label("R-ibuprofen additive residual error (mg/L)") # Table 2 additive error 1.09 ug/mL (RSE 14%)
  })

  model({
    # Covariates in the source units: PNA in days, GA in weeks, WT relative to 860 g.
    pna_days <- PNA * 30.4375
    wt_ratio <- WT / 0.86

    cl_s_enant <- exp(lcl_s_enant + etalcl_s_enant) *
      (pna_days / 6)^cov_pna_cl_s_enant *
      (GA / 26)^cov_ga_cl_s_enant *
      cov_small_for_gestational_age_cl_s_enant^SMALL_FOR_GESTATIONAL_AGE
    vc_s_enant <- exp(lvc_s_enant + etalvc_s_enant) * wt_ratio^cov_wt_vc

    # Linear (additive) postnatal-age effect on R-ibuprofen clearance.
    cl_r_enant <- exp(lcl_r_enant) + cov_pna_cl_r_enant * (pna_days - 6)
    vc_r_enant <- exp(lvc_r_enant) * wt_ratio^cov_wt_vc

    kel_s_enant <- cl_s_enant / vc_s_enant
    kel_r_enant <- cl_r_enant / vc_r_enant

    # Each enantiomer receives half of the racemic dose; no chiral inversion.
    d/dt(central_s_enant) <- -kel_s_enant * central_s_enant
    d/dt(central_r_enant) <- -kel_r_enant * central_r_enant

    Cc_s_enant <- central_s_enant / vc_s_enant
    Cc_r_enant <- central_r_enant / vc_r_enant

    Cc_s_enant ~ prop(propSd_s_enant)
    Cc_r_enant ~ prop(propSd_r_enant) + add(addSd_r_enant)
  })
}
