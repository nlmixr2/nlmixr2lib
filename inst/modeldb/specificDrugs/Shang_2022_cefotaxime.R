Shang_2022_cefotaxime <- function() {
  description <- "One-compartment IV population PK model for cefotaxime in Chinese neonates with early-onset sepsis (Shang 2022). V is a single typical value with no covariate; CL scales with current body weight through an estimated power exponent (reference 2.31 kg) and with a power function of postnatal age in days (reference 1 day). IIV on V and CL; proportional residual error."
  reference <- "Shang ZH, Wu YE, Lv DM, Zhang W, Liu WQ, van den Anker J, Xu Y, Zhao W. Optimal dose of cefotaxime in neonates with early-onset sepsis: A developmental pharmacokinetic model-based evaluation. Front Pharmacol. 2022;13:916253. doi:10.3389/fphar.2022.916253"
  vignette <- "Shang_2022_cefotaxime"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Current body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Shang 2022 Table 2 writes CL = theta2 * (CW/2310)^theta3 * Fage with CW = current weight in grams; encoded here as WT / 2.31 with WT in kg. 2310 g is the cohort median current weight (Table 1: median 2310 g, range 1220-3970). Weight does not enter V.",
      source_name = "CW"
    ),
    PNA = list(
      description = "Postnatal age",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = "Shang 2022 Table 2 writes Fage = (PNA/1)^theta4 with PNA = postnatal age in days. model() converts the canonical months to days with PNA * 30.4375 before forming the ratio. Table 1 reports PNA median 1.0 day (range 1.0-3.0) for infants enrolled within 72 h of birth, so the source values appear to be recorded as day of life (day of birth = day 1) rather than elapsed time since birth; supply PNA on that scale (for example 1 + hours since birth / 24, then convert to months). The power form drives CL to zero as PNA approaches 0, so inputs below 1 day are an extrapolation.",
      source_name = "PNA"
    )
  )

  covariatesDataExcluded <- list(
    WT_BIRTH = list(
      description = "Birth weight",
      units = "kg",
      type = "continuous",
      notes = "Screened in the forward/backward covariate search (Methods 'Pharmacokinetic analysis') but not retained in the final model."
    ),
    GA = list(
      description = "Gestational age at birth",
      units = "weeks",
      type = "continuous",
      notes = "Screened on CL; GA gave a drop in OFV of only 3.62 versus 36.2 for PNA (Results 'Pharmacokinetic analysis and target attainment') and was not retained."
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "months",
      type = "continuous",
      notes = "Screened on CL; PMA gave a drop in OFV of 6.89 versus 36.2 for PNA (Results 'Pharmacokinetic analysis and target attainment') and was not retained."
    )
  )

  compartmentData <- list(
    central = list(analyte = "cefotaxime", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 51L,
    n_studies = 1L,
    n_concentrations = 101L,
    samples_per_subject = "at most 2 opportunistic (scavenged) samples per neonate",
    age_range = "PNA 1.0-3.0 days at baseline (median 1.0); PMA 30.1-41.3 weeks (median 35.9)",
    age_median = "PNA 1.0 day; PMA 35.9 weeks",
    ga_range = "30.0-41.1 weeks (median 35.7)",
    weight_range = "Current weight 1220-3970 g (median 2310); birth weight 1220-3970 g (median 2310)",
    weight_median = "2.31 kg",
    sex_female_pct = 39.2,
    race_ethnicity = "Chinese",
    disease_state = "Neonates (enrolled within 72 h of birth) with early-onset sepsis meeting the NICE criteria for starting antibiotic treatment",
    dose_range = "Cefotaxime 50 mg/kg per dose twice daily (BID), intravenous infusion over 30 min",
    regions = "China (NICU of the Affiliated Hospital of Xuzhou Medical University, Jiangsu)",
    notes = "Baseline characteristics from Shang 2022 Table 1 (51 neonates; 31 male, 20 female). Prospective open-label opportunistic-sampling study; 101 cefotaxime concentrations (7.18-347.61 mg/L) analysed by HPLC-UV (LLOQ 0.5 mg/L); NONMEM 7.4 FOCE-I."
  )

  ini({
    # Structural parameters (Shang 2022 Table 2, 'Full dataset Final estimate').
    # Reference subject: CW = 2310 g, PNA = 1 day.
    lvc <- log(0.873)
    label("Volume of distribution (L)") # Table 2: theta1 = 0.873 (RSE 5.00%)
    lcl <- log(0.0803)
    label("Typical CL at CW 2.31 kg and PNA 1 day (L/h)") # Table 2: theta2 = 0.0803 (RSE 6.00%)

    # Covariate exponents on CL (Table 2): CL = theta2 * (CW/2310)^theta3 * Fage,
    # Fage = (PNA/1)^theta4. Both exponents were estimated (Results: 'allometric
    # estimated size approach').
    cov_wt_cl <- 1.68
    label("Power exponent of current weight on CL (unitless)") # Table 2: theta3 = 1.68 (RSE 9.00%)
    cov_pna_cl <- 0.444
    label("Power exponent of postnatal age on CL (unitless)") # Table 2: theta4 = 0.444 (RSE 15.3%)

    # IIV (Table 2 'Inter-individual variability (%)'; exponential model,
    # omega^2 = log(CV^2 + 1)).
    etalvc ~ 0.04356 # Table 2: V IIV 21.1% -> log(0.211^2 + 1)
    etalcl ~ 0.03922 # Table 2: CL IIV 20.0% -> log(0.200^2 + 1)

    # Residual error (Results: 'residual variability was expressed as a
    # proportional model'; Table 2 14.2%).
    propSd <- 0.142
    label("Proportional residual error (fraction)") # Table 2: residual variability 14.2% (RSE 15.7%)
  })
  model({
    # Postnatal age in days (canonical PNA is in months) for the Table 2
    # Fage term, which is referenced to 1 day.
    pna_days <- PNA * 30.4375
    f_age <- (pna_days / 1)^cov_pna_cl

    vc <- exp(lvc + etalvc)
    cl <- exp(lcl + etalcl) * (WT / 2.31)^cov_wt_cl * f_age

    kel <- cl / vc

    d / dt(central) <- -kel * central

    # Dose in mg, vc in L -> mg/L (= ug/mL).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
