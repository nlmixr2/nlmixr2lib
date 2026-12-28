Bardol_2025_clonidine <- function() {
  description <- paste0(
    "One-compartment population PK model for intravenous clonidine in ",
    "mechanically ventilated, critically ill children (0-6 years) in the ",
    "pediatric intensive care unit, from the prematurely terminated CloSed ",
    "trial augmented with published prior PK data. Central compartment only ",
    "with IV loading dose and continuous infusion (no absorption). Clearance ",
    "carries the standard fixed allometric exponent 0.75 on body weight ",
    "(reference 70 kg) and a sigmoidal postmenstrual-age (PMA) maturation ",
    "function with parameters fixed to the clonidine values of Larsson et al. ",
    "(PMA50 = 61.6 weeks, Hill 2.42); central volume carries the standard ",
    "fixed allometric exponent 1 on body weight. IIV on CL and V; ",
    "proportional residual error."
  )
  reference <- paste(
    "Bardol M, Sheng Y, Baarslag MA, Ceci A, Dorje F, Ilmoja ML, Larsson P,",
    "Lonnqvist PA, Metsvaht T, Pokorna P, Rascher W, van Rosmalen J,",
    "Schroth M, Simonetti A, Tibboel D, Toni I, Tuleu C, Volkl TMK,",
    "Anderson BJ, Wimmer S, Standing JF, Neubert A.",
    "Pharmacokinetic and Pharmacodynamic Modeling of Clonidine and Midazolam",
    "for Sedation in Pediatric Intensive Care.",
    "Paediatr Anaesth. 2025;35(12):1053-1062.",
    "doi:10.1111/pan.70050.",
    sep = " "
  )
  vignette <- "Bardol_2025_clonidine_midazolam_sedation"
  paper_specific_parameters <- c("pma_tm50")
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  compartmentData <- list(
    central = list(analyte = "clonidine", units = "ug", specimen = "plasma", verified = FALSE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling with fixed exponents centred at 70 kg: CL x (WT/70)^0.75 and V x (WT/70)^1 (Methods 'Pharmacometric Modeling': 'body weight was included using allometric scaling (0.75 exponent for clearances and 1 for volumes)'). Table 1 median 4.0 kg (range 2.7-16.1) in the clonidine arm. Time-fixed per subject in the source analysis.",
      source_name = "WT"
    ),
    PAGE = list(
      description = "Postmenstrual age (gestational age at birth plus postnatal age)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "WEEKS, not the register-default months: the maturation half-time PMA50 = 61.6 weeks is only meaningful on that scale (see the PAGE entry in inst/references/covariate-columns.md, which provides for weeks). Drives the sigmoidal maturation fraction PAGE^Hill / (PMA50^Hill + PAGE^Hill) on clearance; Methods 'Pharmacometric Modeling': 'a postmenstrual age (PMA)-based sigmoidal maturation function was used to describe the influence of age on the clearances'. Maturation parameters fixed to the clonidine values of Larsson et al. (reference [16]): PMA50 = 61.6 weeks, Hill = 2.42 (Table 2, 'PMA_50clon 61.6 FIX', 'Hillclon 2.42 FIX'). Table 1 median PMA 45.9 weeks (range 36.7-242.7) in the clonidine arm. Time-varying.",
      source_name = "PMA"
    )
  )

  covariatesDataExcluded <- list(
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested (kidney function) as an exponential covariate on PK parameters and not retained: Methods 'No other covariate had a significant effect on the PK parameters of clonidine and midazolam' (Results 'Pharmacometric Modeling').",
      source_name = "creatinine"
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested (liver function) as an exponential covariate and not retained.",
      source_name = "aspartate aminotransferase"
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested (liver function) as an exponential covariate and not retained.",
      source_name = "alanine aminotransferase"
    ),
    GGT = list(
      description = "Gamma-glutamyl transferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested (liver function) as an exponential covariate and not retained.",
      source_name = "gamma-glutamyl transferase"
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested (liver function) as an exponential covariate and not retained.",
      source_name = "bilirubin"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    age_range = "0-6 years (gestational age at birth 36.3-40 weeks; postnatal age 0-1419 days; postmenstrual age 36.7-242.7 weeks)",
    age_median = "postmenstrual age 45.9 weeks; postnatal age 41 days",
    weight_range = "2.7-16.1 kg",
    weight_median = "4.0 kg",
    sex_female_pct = 40.0,
    race_ethnicity = NULL,
    disease_state = "Mechanically ventilated, critically ill children in the pediatric intensive care unit requiring continuous sedation for at least 24 h. 7 of 15 underwent major surgery under anesthesia before the investigational product; 10 of 15 received bridging propofol. All received continuous morphine for background analgesia.",
    dose_range = "IV clonidine: starting 2 ug/kg loading dose over 15 min followed by 1 ug/kg/h continuous infusion (doses halved in neonates with postnatal age < 28 days), titrated per a sedation algorithm; administered for up to 7 days. Trial simulations explored 4 ug/kg loading dose followed by 3 ug/kg/h.",
    regions = "Five European centers (CloSed trial; EudraCT 2014-003582-24, NCT02509273).",
    notes = "CloSed trial, prematurely terminated. 15 patients in the clonidine arm; 36 assay samples (2-4 per patient) used to build the clonidine PK model. Plasma clonidine measured by a UHPLC-MS/MS assay (reference [14]); values below the limit of quantification (< 5% of samples) imputed at LLOQ/2. CL and V standardized to a 70 kg reference adult by fixed allometric scaling; PMA maturation of CL fixed to published literature values. Pharmacogenetic screening (CYP/UGT/transporter/receptor SNPs) found no significant association with individual clearance."
  )

  ini({
    # Structural parameters -- Table 2 'Estimates from the final clonidine and
    # midazolam PK models', clonidine rows, standardized to a 70 kg reference
    # adult. Dose in ug, V in L, CL in L/h so central / V is ug/L = ng/mL.
    lcl <- log(28.0); label("Clonidine clearance at full maturation (L/h)") # Table 2 'CLclon (L/h/70 kg) 28.0 (20)'
    lvc <- log(202.4); label("Central volume of distribution (L)") # Table 2 'Vclon (L/70 kg) 202.4 (24)'

    # Fixed allometric exponents, centred at 70 kg (Methods 'Pharmacometric
    # Modeling': 0.75 for clearances, 1 for volumes).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of (WT/70) on CL (unitless)") # Methods: 'allometric scaling (0.75 exponent for clearances ...)'
    cov_wt_vc <- fixed(1); label("Allometric exponent of (WT/70) on V (unitless)") # Methods: '... and 1 for volumes'

    # Sigmoidal PMA maturation of clearance, PAGE^Hill / (PMA50^Hill +
    # PAGE^Hill), fixed to the Larsson et al. clonidine values (reference [16]).
    pma_tm50 <- fixed(61.6); label("Postmenstrual age at 50% of mature clearance (week)") # Table 2 'PMA_50clon 61.6 FIX'
    pma_hill <- fixed(2.42); label("Hill coefficient of the PMA maturation function (unitless)") # Table 2 'Hillclon 2.42 FIX'

    # IIV -- Table 2 reports the between-subject SD on the (approximately log)
    # scale as a percentage, i.e. omega x 100, so omega^2 = (IIV% / 100)^2.
    # (The joint PKPD model fixes the midazolam EC50 IIV at $OMEGA 6.06 and
    # Table 3 prints it as 246.6% = sqrt(6.06) x 100, which identifies the
    # reporting convention; see the vignette Assumptions and deviations.)
    etalcl ~ 0.496^2  # Table 2 'IIV CLclon (%) 49.6' -> omega^2 = 0.496^2 = 0.246
    etalvc ~ 0.877^2  # Table 2 'IIV Vclon (%) 87.7' -> omega^2 = 0.877^2 = 0.769

    # Residual error -- proportional only (Table 2 'Err propclon (%) 43.6'),
    # taken as the proportional SD.
    propSd <- 0.436; label("Proportional residual error (fraction)") # Table 2 'Err propclon (%) 43.6 (7)'
  })

  model({
    # Individual parameters. PAGE (postmenstrual age) is carried in weeks.
    maturation_cl <- PAGE^pma_hill / (pma_tm50^pma_hill + PAGE^pma_hill)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * maturation_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc

    kel <- cl / vc

    d / dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
