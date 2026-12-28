Bardol_2025_midazolam <- function() {
  description <- paste0(
    "One-compartment population PK model for intravenous midazolam with an ",
    "additional metabolite compartment for 1'-hydroxymidazolam (1-OH ",
    "midazolam) in mechanically ventilated, critically ill children (0-6 ",
    "years) in the pediatric intensive care unit, from the prematurely ",
    "terminated CloSed trial augmented with published prior PK data. ",
    "Midazolam is assumed to be metabolized entirely to 1-OH midazolam, so ",
    "the formation clearance is the total midazolam clearance. Clearances ",
    "carry the standard fixed allometric exponent 0.75 on body weight ",
    "(reference 70 kg) and a sigmoidal postmenstrual-age (PMA) maturation ",
    "function with parameters fixed to the midazolam values of Anderson et ",
    "al. (PMA50 = 73.6 weeks, Hill 3); volumes carry the standard fixed ",
    "allometric exponent 1 on body weight. IIV on the midazolam formation ",
    "clearance and midazolam volume; combined proportional and additive ",
    "residual error on both the parent and the metabolite."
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
    central = list(analyte = "midazolam", units = "ug", specimen = "plasma", verified = FALSE),
    central_1ohm = list(analyte = "1'-hydroxymidazolam", units = "ug", specimen = "plasma", verified = FALSE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling with fixed exponents centred at 70 kg: clearances x (WT/70)^0.75 and volumes x (WT/70)^1 (Methods 'Pharmacometric Modeling'). Table 1 median 3.3 kg (range 2.0-16.7) in the midazolam arm. Time-fixed per subject in the source analysis.",
      source_name = "WT"
    ),
    PAGE = list(
      description = "Postmenstrual age (gestational age at birth plus postnatal age)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "WEEKS, not the register-default months: the maturation half-time PMA50 = 73.6 weeks is only meaningful on that scale (see the PAGE entry in inst/references/covariate-columns.md). Drives the sigmoidal maturation fraction PAGE^Hill / (PMA50^Hill + PAGE^Hill) applied to both the midazolam formation clearance and the metabolite clearance (Methods: 'a PMA-based sigmoidal maturation function was used to describe the influence of age on the clearances of clonidine, midazolam, and 1-OH midazolam'). Maturation parameters fixed to the midazolam values of Anderson et al. (reference [17]): PMA50 = 73.6 weeks, Hill = 3 (Table 2, 'PMA_50mid 73.6 FIX', 'Hillmid 3 FIX'). Table 1 median PMA 40.1 weeks (range 36.3-371.9) in the midazolam arm. Time-varying.",
      source_name = "PMA"
    )
  )

  covariatesDataExcluded <- list(
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested (kidney function) as an exponential covariate on PK parameters and not retained (Results 'Pharmacometric Modeling': no other covariate had a significant effect).",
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
    n_subjects = 13L,
    n_studies = 1L,
    age_range = "0-6 years (gestational age at birth 36.3-40 weeks; postnatal age 0-2023 days; postmenstrual age 36.3-371.9 weeks)",
    age_median = "postmenstrual age 40.1 weeks; postnatal age 4 days",
    weight_range = "2.0-16.7 kg",
    weight_median = "3.3 kg",
    sex_female_pct = 61.5,
    race_ethnicity = NULL,
    disease_state = "Mechanically ventilated, critically ill children in the pediatric intensive care unit requiring continuous sedation for at least 24 h. 11 of 13 underwent major surgery under anesthesia before the investigational product; 6 of 13 received bridging propofol. All received continuous morphine for background analgesia.",
    dose_range = "IV midazolam: starting 200 ug/kg loading dose followed by 100 ug/kg/h continuous infusion (doses halved in neonates with postnatal age < 28 days), titrated per a sedation algorithm; administered for up to 7 days. Trial simulations explored 200 ug/kg loading dose followed by 200 ug/kg/h.",
    regions = "Five European centers (CloSed trial; EudraCT 2014-003582-24, NCT02509273).",
    notes = "CloSed trial, prematurely terminated. 13 patients in the midazolam arm; 37 assay samples (2-4 per patient) used to build the midazolam PK model. Plasma midazolam and 1-OH midazolam measured by a UHPLC-MS/MS assay (reference [14]); values below the limit of quantification (< 5% of samples) imputed at LLOQ/2. Clearances and volumes standardized to a 70 kg reference adult by fixed allometric scaling; PMA maturation of clearance fixed to published literature values. Pharmacogenetic screening (CYP/UGT/transporter/receptor SNPs) found no significant association with individual clearance."
  )

  ini({
    # Structural parameters -- Table 2 'Estimates from the final clonidine and
    # midazolam PK models', midazolam rows, standardized to a 70 kg reference
    # adult. Dose in ug, V in L, CL in L/h so amount / V is ug/L = ng/mL.
    # Midazolam is assumed metabolized entirely to 1-OH midazolam (Methods;
    # Supplement S7 control stream: DADT(1) = -K12*A(1); DADT(2) = K12*A(1) -
    # K20*A(2) with K12 = CLTM/V and K20 = CLOM/VM), so the midazolam
    # formation clearance CLmmid is the total midazolam clearance.
    lcl <- log(33.4); label("Midazolam formation (total) clearance at full maturation (L/h)") # Table 2 'CLmmid (L/h/70 kg) 33.4 (32)'
    lvc <- log(85.8); label("Midazolam central volume of distribution (L)") # Table 2 'Vmid (L/70 kg) 85.8 (30)'
    lcl_1ohm <- log(211.6); label("1-OH midazolam elimination clearance at full maturation (L/h)") # Table 2 'CLommid (L/h/70 kg) 211.6 (12)'
    lvc_1ohm <- log(90.8); label("1-OH midazolam (metabolite) volume of distribution (L)") # Table 2 'Vmmid (L/70 kg) 90.8 (67)'

    # Fixed allometric exponents, centred at 70 kg (Methods 'Pharmacometric
    # Modeling': 0.75 for clearances, 1 for volumes).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of (WT/70) on CL (unitless)") # Methods: 'allometric scaling (0.75 exponent for clearances ...)'
    cov_wt_vc <- fixed(1); label("Allometric exponent of (WT/70) on V (unitless)") # Methods: '... and 1 for volumes'

    # Sigmoidal PMA maturation applied to both clearances, PAGE^Hill /
    # (PMA50^Hill + PAGE^Hill), fixed to the Anderson et al. midazolam values
    # (reference [17]).
    pma_tm50 <- fixed(73.6); label("Postmenstrual age at 50% of mature clearance (week)") # Table 2 'PMA_50mid 73.6 FIX'
    pma_hill <- fixed(3); label("Hill coefficient of the PMA maturation function (unitless)") # Table 2 'Hillmid 3 FIX'

    # IIV -- Table 2 reports the between-subject SD on the (approximately log)
    # scale as a percentage, i.e. omega x 100, so omega^2 = (IIV% / 100)^2 (see
    # the vignette Assumptions and deviations for how the joint PKPD model's
    # fixed $OMEGA 6.06 printed as 246.6% identifies this convention). IIV is
    # on the midazolam formation clearance and the midazolam volume only.
    etalcl ~ 0.917^2  # Table 2 'IIV CLmmid (%) 91.7' -> omega^2 = 0.917^2 = 0.841
    etalvc ~ 1.334^2  # Table 2 'IIV Vmid (%) 133.4' -> omega^2 = 1.334^2 = 1.780

    # Residual error -- combined proportional + additive on both the parent and
    # the metabolite (Table 2), taken as SDs.
    propSd <- 0.469; label("Midazolam proportional residual error (fraction)") # Table 2 'Err propmid (%) 46.9 (39)'
    addSd <- 1.24; label("Midazolam additive residual error (ng/mL)") # Table 2 'Err addmid (ng/mL) 1.24 (69)'
    propSd_1ohm <- 0.574; label("1-OH midazolam proportional residual error (fraction)") # Table 2 'Err propmmid (%) 57.4 (31)'
    addSd_1ohm <- 0.023; label("1-OH midazolam additive residual error (ng/mL)") # Table 2 'Err addmmid (ng/mL) 0.023 (23)'
  })

  model({
    # Individual parameters. PAGE (postmenstrual age) is carried in weeks.
    maturation_cl <- PAGE^pma_hill / (pma_tm50^pma_hill + PAGE^pma_hill)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * maturation_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    cl_1ohm <- exp(lcl_1ohm) * (WT / 70)^cov_wt_cl * maturation_cl
    vc_1ohm <- exp(lvc_1ohm) * (WT / 70)^cov_wt_vc

    # Rate constants (Supplement S7: K12 = CLTM/V, K20 = CLOM/VM).
    k12 <- cl / vc
    k20 <- cl_1ohm / vc_1ohm

    d / dt(central) <- -k12 * central
    d / dt(central_1ohm) <- k12 * central - k20 * central_1ohm

    Cc <- central / vc
    Cc_1ohm <- central_1ohm / vc_1ohm
    Cc ~ prop(propSd) + add(addSd)
    Cc_1ohm ~ prop(propSd_1ohm) + add(addSd_1ohm)
  })
}
