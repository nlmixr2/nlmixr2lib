Allegaert_2014_paracetamol <- function() {
  description <- "Three-compartment population PK model for intravenous paracetamol (acetaminophen) in adults, pooled from healthy volunteers, pregnant and postpartum women, and orthopaedic-surgery, abdominal-surgery, high-dependency and intensive-care patients (Allegaert 2014). Clearances (CL, Q2, Q3) scale allometrically (exponent 3/4) with total body weight (normal fat mass with Ffat fixed to 1) and volumes (V1, V2, V3) linearly with normal fat mass (Ffat = 0.778), standardised to a 70 kg, 1.76 m male; fat-free mass is predicted from weight, height and sex (Janmahasatian). CL is increased in pregnancy and reduced after abdominal surgery; V2 is reduced above 60 years of age and after orthopaedic surgery and increased in intensive care. Correlated between-subject variability on all six parameters, between-occasion variability on CL and V2 (up to three occasions), and a combined additive + proportional residual error specific to each of five assay centres with between-subject variability on the residual magnitude."
  reference <- "Allegaert K, Olkkola KT, Owens KH, Van de Velde M, de Maat MM, Anderson BJ. Covariates of intravenous paracetamol pharmacokinetics in adults. BMC Anesthesiol. 2014;14:77. doi:10.1186/1471-2253-14-77"
  vignette <- "Allegaert_2014_paracetamol"
  paper_specific_etas <- c("etaRUV")
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "central"

  covariateData <- list(
    WT = list(
      description = "Total body weight (TBW in the source)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the Janmahasatian fat-free-mass prediction and the normal fat mass. With FfatCL fixed to 1 the clearance size descriptor is WT itself (standard 70 kg); the volume size descriptor is NFM = FFM + 0.778 * (WT - FFM).",
      source_name = "TBW",
      no_reference = "Input to the normal fat mass NFM = FFM + Ffat * (WT - FFM); the reference belongs to the NFM size effect."
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Converted to metres inside model() for the Janmahasatian fat-free-mass equation (Allegaert 2014 Methods, 'Size', H in m). The standard individual is a 70 kg, 1.76 m male (FFM 56.1 kg).",
      source_name = "H",
      no_reference = "Input to the fat-free mass computed inside model(); the reference belongs to the NFM size effect."
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Selects the sex-specific WHSmax / WHS50 constants of the Janmahasatian fat-free-mass equation (men 42.92 / 30.93 kg/m^2, women 37.99 / 35.98 kg/m^2). Sex was tested on CL (FSEXCL) and not retained (Table 2), so it acts only through FFM.",
      source_name = "SEX"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as a step: V2 is multiplied by FageV2 = 0.838 when AGE > 60 years (Methods, 'Age': 'if patients were aged above 60 years, then a scaling factor (FAGE) was applied'). FAGECL was removed in the last model-building step (Table 2).",
      source_name = "AGE"
    ),
    PREG = list(
      description = "Pregnancy indicator, 1 = pregnant, 0 = not pregnant",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not pregnant)",
      notes = "1 for the women studied at caesarean delivery (Allegaert 2014 ref 11); 0 for the same women 10-15 weeks and about 1 year postpartum (postpartum clearance was not different, Results). Multiplies CL by FPREGCL = 1.14.",
      source_name = "FPREG"
    ),
    SURG_ABDOMINAL = list(
      description = "Major abdominal surgery indicator, 1 = after major abdominal surgery, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no abdominal surgery)",
      notes = "1 for the 20 patients given 1 g every 6 h after major abdominal surgery (Allegaert 2014 ref 13). Multiplies CL by FABDCL = 0.715.",
      source_name = "FABD"
    ),
    SURG_ORTHOPEDIC = list(
      description = "Orthopaedic surgery indicator, 1 = after orthopaedic surgery, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no orthopaedic surgery)",
      notes = "1 for the 40 patients given a single 1 g dose after orthopaedic surgery (Allegaert 2014 ref 10). Multiplies V2 by FORTHOV2 = 0.649.",
      source_name = "FORTHO"
    ),
    DIS_CRITILL = list(
      description = "Intensive-care indicator, 1 = intensive-care patient, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not in intensive care)",
      notes = "1 for the intensive-care patients of the medium (high-dependency) and intensive-care cohort (Allegaert 2014 ref 12). High-dependency (medium-care) patients are 0: the separate high-dependency factor FHDUCL was tested and dropped (Table 2). Multiplies V2 by FICV2 = 1.51.",
      source_name = "FIC"
    ),
    OCC = list(
      description = "Dosing occasion (1, 2 or 3)",
      units = "(count)",
      type = "count",
      reference_category = NULL,
      notes = "Selects the between-occasion eta on CL and V2. The paper does not print its occasion definition; up to three occasions are encoded, the largest number of PK visits any subject had (caesarean delivery, 10-15 weeks and about 1 year postpartum, ref 11). The two-interval repeated-dose studies use OCC 1 and 2. A record with OCC outside 1-3 carries no between-occasion variability; single-occasion simulations pass OCC = 1.",
      source_name = "OCC"
    ),
    STUDY_CENTRE1 = list(
      description = "Assay centre 1 indicator, 1 = sample assayed at centre 1, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (another centre)",
      notes = "Selects the centre 1 residual-error pair (additive 0.09 mg/L, proportional 0.09). Exactly one STUDY_CENTRE<n> must be 1 on every observation. The paper does not say which studies centre 1 assayed.",
      source_name = "study centre"
    ),
    STUDY_CENTRE2 = list(
      description = "Assay centre 2 indicator, 1 = sample assayed at centre 2, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (another centre)",
      notes = "Selects the centre 2 residual-error pair (additive 0.03 mg/L, proportional 0.06). The paper does not say which studies centre 2 assayed.",
      source_name = "study centre"
    ),
    STUDY_CENTRE3 = list(
      description = "Assay centre 3 indicator, 1 = sample assayed at centre 3, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (another centre)",
      notes = "Selects the centre 3 residual-error pair (additive 1.1 mg/L, proportional 0.04). Centre 3 is the elderly orthopaedic-surgery study (ref 10, LLOQ 0.25 ug/mL), the only centre whose study the Results identify.",
      source_name = "study centre"
    ),
    STUDY_CENTRE4 = list(
      description = "Assay centre 4 indicator, 1 = sample assayed at centre 4, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (another centre)",
      notes = "Selects the centre 4 residual-error pair (additive 0.07 mg/L, proportional 0.09). The paper does not say which studies centre 4 assayed.",
      source_name = "study centre"
    ),
    STUDY_CENTRE5 = list(
      description = "Assay centre 5 indicator, 1 = sample assayed at centre 5, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (another centre)",
      notes = "Selects the centre 5 residual-error pair (additive 0.02 mg/L, proportional 0.15). The paper does not say which studies centre 5 assayed.",
      source_name = "study centre"
    )
  )

  compartmentData <- list(
    central = list(analyte = "paracetamol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "paracetamol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "paracetamol", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 189L,
    n_studies = 7L,
    n_observations = 2755L,
    age_range = "19-88.5 years",
    age_mean = "46 years (SD 23)",
    weight_range = "49.2-120 kg",
    weight_mean = "73 kg (SD 13)",
    disease_state = "Healthy adult volunteers (men and women), women at caesarean delivery and 10-15 weeks and about 1 year postpartum, and patients after orthopaedic surgery, after major abdominal surgery, and in high-dependency or intensive care",
    dose_range = "Intravenous paracetamol: single 0.5, 1 or 2 g doses, or 2 g loading then 1 g every 6 h, or 1 g every 6 h for 48-72 h (0.5 g given as 1 g propacetamol in one volunteer study)",
    regions = "Belgium, Finland, France, the Netherlands, New Zealand",
    notes = "Pooled individual data from published cohorts (Allegaert 2014 Table 1, Methods 'Clinical observations'): healthy men (refs 8, 9), healthy men and women on contraceptives (ref 9), healthy women (ref 11), orthopaedic surgery (ref 10, n = 40, 19 men / 21 women), medium and intensive care (ref 12, n = 38, 27 men / 11 women), major abdominal surgery (ref 13, n = 20, 8 men / 12 women), caesarean delivery and postpartum (ref 11). Five assay centres. Regions inferred from the drug suppliers and study sites named in Methods."
  )

  ini({
    # Structural parameters for the standard individual (70 kg, 1.76 m male)
    lcl <- log(16.7); label("Clearance CL for a 70 kg standard individual (L/h)") # Table 3 CLstd = 16.7 L/h/70 kg
    lvc <- log(24.6); label("Central volume V1 for a 70 kg standard individual (L)") # Table 3 V1std = 24.6 L/70 kg
    lq <- log(67.3); label("Intercompartmental clearance Q2 for a 70 kg standard individual (L/h)") # Table 3 Q2std = 67.3 L/h/70 kg
    lvp <- log(23.1); label("First peripheral volume V2 for a 70 kg standard individual (L)") # Table 3 V2std = 23.1 L/70 kg
    lq2 <- log(2.04); label("Second intercompartmental clearance Q3 for a 70 kg standard individual (L/h)") # Table 3 Q3 = 2.04; abstract 'L/h/70 kg'
    lvp2 <- log(30.6); label("Second peripheral volume V3 for a 70 kg standard individual (L)") # Table 3 V3 = 30.6; abstract 'L/70 kg'

    # Size: normal fat mass (Methods, 'Size') with theory-based allometric exponents
    ffat_cl <- fixed(1); label("Fat-mass fraction Ffat in the normal fat mass for clearances; 1 = total body weight (unitless)") # Table 3 FfatCL = 1 FIX
    ffat_v <- 0.778; label("Fat-mass fraction Ffat in the normal fat mass for volumes (unitless)") # Table 3 FfatVOL = 0.778
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL, Q2 and Q3 (unitless)") # Methods 'Size': PWR 0.75 for clearance
    cov_wt_vc <- fixed(1); label("Allometric exponent on V1, V2 and V3 (unitless)") # Methods 'Size': PWR 1 for distribution volumes

    # Covariate factors (Methods, 'Other covariates'; Results equations for CL and V2)
    cov_preg_cl <- 1.14; label("Multiplicative factor on CL during pregnancy (unitless)") # Table 3 FPREGCL = 1.14
    cov_surg_abdominal_cl <- 0.715; label("Multiplicative factor on CL after major abdominal surgery (unitless)") # Table 3 FABDCL = 0.715
    cov_age_vp <- 0.838; label("Multiplicative factor on V2 when age is above 60 years (unitless)") # Table 3 FageV2 = 0.838
    cov_surg_orthopedic_vp <- 0.649; label("Multiplicative factor on V2 after orthopaedic surgery (unitless)") # Table 3 FORTHOV2 = 0.649
    cov_dis_critill_vp <- 1.51; label("Multiplicative factor on V2 in intensive care (unitless)") # Table 3 FICV2 = 1.51

    # Between-subject variability. Table 3 BSV values are SDs on the log scale
    # (Table 5 final BSVR^2 0.0605 = 0.246^2; Table 6 final BSVR^2 0.246 =
    # 0.496^2), so the variances are their squares. Block order follows Table 4
    # (CL, V2, V1, Q2, Q3, V3); SDs 0.246, 0.496, 0.555, 0.257, 0.713, 0.789.
    # The Table 4 correlation matrix as printed is not positive definite
    # (smallest eigenvalue -0.0042). The covariances below use the nearest
    # positive-definite correlation matrix, Matrix::nearPD(corr = TRUE,
    # keepDiag = TRUE, posd.tol = 1e-4); no correlation moves by more than
    # 0.0020 from its printed value (Q2-V3 -0.750 -> -0.7480, Q2-Q3 0.136 ->
    # 0.1342, Q3-V3 0.544 -> 0.5421, CL-Q3 0.956 -> 0.9553).
    etalcl + etalvp + etalvc + etalq + etalq2 + etalvp2 ~ c(
      0.060516,
      0.00729259, 0.246016,
      0.0361516, -0.201938, 0.308025,
      0.0161006, 0.100979, -0.0243324, 0.066049,
      0.167557, -0.047199, 0.171124, 0.0245957, 0.508369,
      0.0736897, -0.320274, 0.231842, -0.151681, 0.304966, 0.622521
    )

    # Between-occasion variability, one eta per occasion with a shared variance
    etaiov_cl_1 ~ 0.053361 # Table 3 BOV CL 0.231 (SD); 0.231^2, Table 5 BOV^2 0.0533
    etaiov_cl_2 ~ fixed(0.053361) # same variance as occasion 1
    etaiov_cl_3 ~ fixed(0.053361) # same variance as occasion 1
    etaiov_vp_1 ~ 0.002601 # Table 3 BOV V2 0.051 (SD) and Results text; 0.051^2
    etaiov_vp_2 ~ fixed(0.002601) # same variance as occasion 1
    etaiov_vp_3 ~ fixed(0.002601) # same variance as occasion 1

    # Between-subject variability of the residual magnitude (eta RUV)
    etaRUV ~ 0.053361 # Results: 'eta RUV,i of 0.231' (SD); 0.231^2

    # Residual error for each of the five assay centres (Results, paragraph after Table 2)
    addSd_Cc_centre1 <- 0.09; label("Additive residual SD, assay centre 1 (mg/L)") # Results additive 0.09 mg/L
    addSd_Cc_centre2 <- 0.03; label("Additive residual SD, assay centre 2 (mg/L)") # Results additive 0.03 mg/L
    addSd_Cc_centre3 <- 1.1; label("Additive residual SD, assay centre 3, orthopaedic study (mg/L)") # Results additive 1.1 mg/L
    addSd_Cc_centre4 <- 0.07; label("Additive residual SD, assay centre 4 (mg/L)") # Results additive 0.07 mg/L
    addSd_Cc_centre5 <- 0.02; label("Additive residual SD, assay centre 5 (mg/L)") # Results additive 0.02 mg/L
    propSd_Cc_centre1 <- 0.09; label("Proportional residual SD, assay centre 1 (fraction)") # Results proportional 0.09
    propSd_Cc_centre2 <- 0.06; label("Proportional residual SD, assay centre 2 (fraction)") # Results proportional 0.06
    propSd_Cc_centre3 <- 0.04; label("Proportional residual SD, assay centre 3, orthopaedic study (fraction)") # Results proportional 0.04
    propSd_Cc_centre4 <- 0.09; label("Proportional residual SD, assay centre 4 (fraction)") # Results proportional 0.09
    propSd_Cc_centre5 <- 0.15; label("Proportional residual SD, assay centre 5 (fraction)") # Results proportional 0.15
  })

  model({
    # Fat-free mass, Janmahasatian (Methods 'Size'); HT converted from cm to m
    ht_m <- HT / 100
    whs_max <- 42.92 * (1 - SEXF) + 37.99 * SEXF
    whs_50 <- 30.93 * (1 - SEXF) + 35.98 * SEXF
    ffm <- whs_max * ht_m^2 * WT / (whs_50 * ht_m^2 + WT)

    # Normal fat mass and its value for the standard 70 kg, 1.76 m male
    # (FFM 56.1 kg)
    nfm_cl <- ffm + ffat_cl * (WT - ffm)
    nfm_v <- ffm + ffat_v * (WT - ffm)
    nfm_std_cl <- 56.1 + ffat_cl * (70 - 56.1)
    nfm_std_v <- 56.1 + ffat_v * (70 - 56.1)
    fsize_cl <- (nfm_cl / nfm_std_cl)^cov_wt_cl
    fsize_v <- (nfm_v / nfm_std_v)^cov_wt_vc

    # Covariate factors: CL = FSIZECL * FPREGCL * FABDCL * CLstd and
    # V2 = FSIZEV2 * FAGEV2 * FORTHOV2 * FICV2 * V2std (Results)
    age_gt60 <- (AGE > 60)
    mult_cl <- cov_preg_cl^PREG * cov_surg_abdominal_cl^SURG_ABDOMINAL
    mult_vp <- cov_age_vp^age_gt60 * cov_surg_orthopedic_vp^SURG_ORTHOPEDIC * cov_dis_critill_vp^DIS_CRITILL

    # Between-occasion etas, selected by OCC
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2 + oc3 * etaiov_cl_3
    iov_vp <- oc1 * etaiov_vp_1 + oc2 * etaiov_vp_2 + oc3 * etaiov_vp_3

    cl <- exp(lcl + etalcl + iov_cl) * fsize_cl * mult_cl
    vc <- exp(lvc + etalvc) * fsize_v
    q <- exp(lq + etalq) * fsize_cl
    vp <- exp(lvp + etalvp + iov_vp) * fsize_v * mult_vp
    q2 <- exp(lq2 + etalq2) * fsize_cl
    vp2 <- exp(lvp2 + etalvp2) * fsize_v

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    Cc <- central / vc

    # Residual error: SD = sqrt((Cc * CVCP)^2 + SDCP^2) * exp(etaRUV), with
    # the centre-specific pair selected by STUDY_CENTRE1-5
    ruv_scale <- exp(etaRUV)
    addSd_i <- (STUDY_CENTRE1 * addSd_Cc_centre1 + STUDY_CENTRE2 * addSd_Cc_centre2 + STUDY_CENTRE3 * addSd_Cc_centre3 + STUDY_CENTRE4 * addSd_Cc_centre4 + STUDY_CENTRE5 * addSd_Cc_centre5) * ruv_scale
    propSd_i <- (STUDY_CENTRE1 * propSd_Cc_centre1 + STUDY_CENTRE2 * propSd_Cc_centre2 + STUDY_CENTRE3 * propSd_Cc_centre3 + STUDY_CENTRE4 * propSd_Cc_centre4 + STUDY_CENTRE5 * propSd_Cc_centre5) * ruv_scale
    Cc ~ add(addSd_i) + prop(propSd_i)
  })
}
