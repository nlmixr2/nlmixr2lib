Sutter_2026_gadoquatrane_adult <- function() {
  description <- "Three-compartment population PK model for gadoquatrane (a tetrameric macrocyclic gadolinium-based MRI contrast agent) in adults pooled from eight phase I-III studies (Sutter 2026 final adult model). Linear elimination from the central compartment; lean-body-mass power scaling on CL, Q, Vc and Vp; eGFR, age and sex on CL; sex on Vc. Doses and concentrations are in micromoles of gadolinium (4 Gd per gadoquatrane molecule)."
  reference <- paste(
    "Sutter G, Vendel E, Vis P, Zisowsky J, Feldmueller M, Hofmann BM.",
    "Pharmacokinetics of Gadoquatrane in Patients of all Ages: Characterization",
    "within an Integrated Population Pharmacokinetic Modeling Framework.",
    "Clin Pharmacol Ther. 2026. doi:10.1002/cpt.70579. PMID:43099266. PMCID:PMC13811993.",
    sep = " "
  )
  vignette <- "Sutter_2026_gadoquatrane"
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  compartmentData <- list(
    central = list(analyte = "gadoquatrane", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "gadoquatrane", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "gadoquatrane", units = "umol", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    LBM = list(
      description = "Lean body mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL and Q (shared exponent cov_lbm_cl) and on Vc and Vp (shared exponent cov_lbm_vc), centred on the adult analysis-population median 51.0 kg (Sutter 2026 Table S8; Results text). The paper cites Hallynck et al. (Br J Clin Pharmacol 1981;11:523-526) for LBM, i.e. the James formulae: female 1.07 * WT - 148 * (WT / HT)^2, male 1.1 * WT - 128 * (WT / HT)^2 (WT kg, HT cm). Adult cohort median 51.0 kg, range 30.6-85.2, P5-P95 38.7-69.7 kg.",
      source_name = "LBM"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (CKD-EPI 2009), BSA-normalised",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL, (eGFR / 95.1)^0.815, centred on the adult median 95.1 mL/min/1.73 m^2 (Sutter 2026 Table S8). eGFR was calculated with the CKD-EPI equation of Levey 2009 (Supplement B Table S4). Observed range 29.0-148; no participant had severe renal impairment (eGFR < 30).",
      source_name = "eGFR"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL, (AGE / 55)^-0.120, centred on the adult median 55 years (Sutter 2026 Table S8). Reproduces the Results statement that CL was 114% of the typical 55-year-old's at 18 years and 94% at 89 years.",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "female (SEXF = 1)",
      notes = "The source codes sex as a binary covariate whose estimated factor theta applies to the value-1 group (males); females are the reference. Encoded here as cov_sex_cl^(1 - SEXF) and cov_sex_vc^(1 - SEXF), so CL is 14.1% and Vc 10.9% lower in males.",
      source_name = "SEX"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened as an alternative body-size descriptor to LBM on CL and V1 and not retained (Sutter 2026 Results; Supplement B Table S4). Needed only to compute LBM and the weight-based dose (0.04 mmol Gd/kg label dose)."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Screened on CL and V1 and not retained; needed only to compute LBM."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened on CL and V1 and not retained."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Screened on CL and V1 and not retained."
    ),
    DIS_HEALTHY = list(
      description = "Health status, 1 = healthy volunteer, 0 = patient",
      units = "(binary)",
      type = "binary",
      notes = "Screened on CL and V1 and not statistically significant (Sutter 2026 Results; Table S11)."
    ),
    RACE_ASIAN = list(
      description = "Ethnic subgroup indicator (Asian)",
      units = "(binary)",
      type = "binary",
      notes = "Ethnic subgroup screened on CL and V1 and not statistically significant (Sutter 2026 Results; Table S10)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 871L,
    n_studies = 8L,
    n_observations = 4037L,
    age_range = "18-89 years (P5-P95 26-77)",
    age_median = "55 years",
    weight_range = "35-170 kg (P5-P95 50-102)",
    weight_median = "72 kg",
    lbm_median = "51.0 kg (range 30.6-85.2)",
    height_median = "167 cm (range 138-198)",
    egfr_median = "95.1 mL/min/1.73 m^2 (range 29.0-148; 527 normal, 285 mild, 58 moderate renal impairment)",
    race_ethnicity = c(Caucasian = 580L, Asian = 251L, Other = 40L),
    disease_state = "Healthy volunteers (phase I) and patients referred for contrast-enhanced MRI of the CNS or other body regions (phase II/III); a phase I renal-impairment study contributed mild and moderate impairment",
    dose_range = "0.01-0.2 mmol Gd/kg (0.0025-0.05 mmol gadoquatrane/kg) as a single IV injection (a few phase I subjects received a 5-min infusion); label dose 0.04 mmol Gd/kg",
    regions = "Multinational (including Japanese and Chinese phase I studies)",
    notes = "Five phase I studies, one phase II and two phase III (QUANTI CNS, QUANTI OBR) studies; data truncated at 24 h post injection. Seventeen phase III observations with |CWRES| > 5 were excluded. The proportion of female participants is not reported. Demographics: Sutter 2026 Table S8 and Table S10."
  )

  ini({
    # Typical values for the reference subject: female, 55 years, LBM 51.0 kg,
    # eGFR 95.1 mL/min/1.73 m^2 (Sutter 2026 Results, final adult model).
    lcl <- log(6.24); label("Clearance for the reference subject (L/h)") # Table 1 adult: TVCL = 6.24 L/h
    lvc <- log(8.75); label("Central volume of distribution V1 for the reference subject (L)") # Table 1 adult: TVV1 = 8.75 L
    lq <- log(5.07); label("Intercompartmental clearance Q2 to the shallow peripheral compartment (L/h)") # Table 1 adult: TVQ2 = 5.07 L/h
    lvp <- log(4.83); label("Shallow peripheral volume V2 (L)") # Table 1 adult: TVV2 = 4.83 L
    lq2 <- log(0.215); label("Intercompartmental clearance Q3 to the deep peripheral compartment (L/h)") # Table 1 adult: TVQ3 = 0.215 L/h
    lvp2 <- log(1.10); label("Deep peripheral volume V3 (L)") # Table 1 adult: TVV3 = 1.10 L

    cov_lbm_cl <- 1.06; label("Power exponent of LBM on CL and Q2 (unitless)") # Table 1 adult: 'LBM on CL/Q2' = 1.06
    cov_lbm_vc <- 1.16; label("Power exponent of LBM on V1 and V2 (unitless)") # Table 1 adult: 'LBM on V1/V2' = 1.16
    cov_crcl_cl <- 0.815; label("Power exponent of eGFR on CL (unitless)") # Table 1 adult: 'eGFR on CL' = 0.815
    cov_age_cl <- -0.120; label("Power exponent of age on CL (unitless)") # Table 1 adult: 'AGE on CL' = -0.120
    cov_sex_cl <- 0.859; label("Multiplicative factor on CL for males relative to females (unitless)") # Table 1 adult: 'SEX on CL' = 0.859
    cov_sex_vc <- 0.891; label("Multiplicative factor on V1 for males relative to females (unitless)") # Table 1 adult: 'SEX on V1' = 0.891

    # Independent log-normal IIV; Table 1 prints omega^2 (variances).
    etalcl ~ 0.0490 # Table 1 adult: omega^2 CL = 0.0490 (CV 22.4%)
    etalvc ~ 0.0664 # Table 1 adult: omega^2 V1 = 0.0664 (CV 26.2%)
    etalq ~ 0.0576 # Table 1 adult: omega^2 Q2 = 0.0576 (CV 24.4%)

    # Concentrations were log-transformed (Supplement B); the 'proportional'
    # error is additive on the log scale, so the SD is sqrt(sigma^2).
    expSd <- sqrt(0.168); label("Residual error SD on the log scale (unitless)") # Table 1 adult: sigma^2 'Prop error' = 0.168 (CV 41.0%)
  })
  model({
    lbm_ratio <- LBM / 51.0
    cl <- exp(lcl + etalcl) *
      lbm_ratio^cov_lbm_cl *
      (CRCL / 95.1)^cov_crcl_cl *
      (AGE / 55)^cov_age_cl *
      cov_sex_cl^(1 - SEXF)
    vc <- exp(lvc + etalvc) * lbm_ratio^cov_lbm_vc * cov_sex_vc^(1 - SEXF)
    q <- exp(lq + etalq) * lbm_ratio^cov_lbm_cl
    vp <- exp(lvp) * lbm_ratio^cov_lbm_vc
    q2 <- exp(lq2)
    vp2 <- exp(lvp2)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # Dose in umol Gd and volumes in L give umol Gd/L, the assay unit.
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
