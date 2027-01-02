Cerou_2026_tusamitamab_tgi_pfs <- function() {
  description <- "Joint PK / tumour-size / PFS model of tusamitamab ravtansine (SAR408701, anti-CEACAM5 antibody-drug conjugate) in adults with non-squamous NSCLC (Cerou 2026, Phase I, N = 88). The Pouzin 2022 semi-mechanistic PK (DAR1-DAR8 two-compartment chains with sequential deconjugation, parameters fixed) gives the conjugated-ADC molar concentration, which drives log-kill shrinkage in a Claret tumour-growth-inhibition model with exponential growth and exponentially decaying drug effect (resistance). PFS follows a log-logistic proportional hazard linked to the instantaneous slope of tumour size, with normalized alkaline phosphatase, BMI and sex on the hazard and normalized bilirubin and BMI on the growth rate."
  reference <- paste(
    "Cerou M, Veyrat-Follet C, Fliscounakis-Huynh S, Pouzin C, Fagniez N,",
    "Mihaljevic F, Chadjaa M, Comets E, Thai HT. Novel Drug-Disease Modeling",
    "Framework for Oncology Benefit-Risk Evaluation: Application to",
    "Tusamitamab Ravtansine. CPT Pharmacometrics Syst Pharmacol.",
    "2026;15(2):e70190. doi:10.1002/psp4.70190.",
    "PK layer: Pouzin C, Gibiansky L, Fagniez N, Chadjaa M, Tod M, Nguyen L.",
    "Integrated multiple analytes and semi-mechanistic population",
    "pharmacokinetic model of tusamitamab ravtansine, a DM4 anti-CEACAM5",
    "antibody-drug conjugate. J Pharmacokinet Pharmacodyn. 2022;49(3):381-394.",
    "doi:10.1007/s10928-021-09799-0.",
    sep = " "
  )
  vignette <- "Cerou_2026_tusamitamab"
  units <- list(
    time = "day",
    dosing = "mg of ADC (enter the total dose on each of the eight DAR dose records; f() splits it)",
    concentration = "Cc in ug/mL of conjugated ADC; tumor_size in mm; sur = progression-free probability"
  )

  paper_specific_parameters <- c("lcladc", "lkdec1", "lkdec2", "lkdec3", "lkdec4", "lkdec5", "lkdec6", "lscale_haz")

  compartmentData <- list(
    dar8_central = list(
      analyte = "tusamitamab ravtansine DAR8 species (conjugated ADC)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    dar8_peripheral1 = list(
      analyte = "tusamitamab ravtansine DAR8 species (conjugated ADC)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    dar7_central = list(
      analyte = "tusamitamab ravtansine DAR7 species (conjugated ADC)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    dar7_peripheral1 = list(
      analyte = "tusamitamab ravtansine DAR7 species (conjugated ADC)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    dar6_central = list(
      analyte = "tusamitamab ravtansine DAR6 species (conjugated ADC)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    dar6_peripheral1 = list(
      analyte = "tusamitamab ravtansine DAR6 species (conjugated ADC)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    dar5_central = list(
      analyte = "tusamitamab ravtansine DAR5 species (conjugated ADC)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    dar5_peripheral1 = list(
      analyte = "tusamitamab ravtansine DAR5 species (conjugated ADC)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    dar4_central = list(
      analyte = "tusamitamab ravtansine DAR4 species (conjugated ADC)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    dar4_peripheral1 = list(
      analyte = "tusamitamab ravtansine DAR4 species (conjugated ADC)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    dar3_central = list(
      analyte = "tusamitamab ravtansine DAR3 species (conjugated ADC)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    dar3_peripheral1 = list(
      analyte = "tusamitamab ravtansine DAR3 species (conjugated ADC)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    dar2_central = list(
      analyte = "tusamitamab ravtansine DAR2 species (conjugated ADC)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    dar2_peripheral1 = list(
      analyte = "tusamitamab ravtansine DAR2 species (conjugated ADC)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    dar1_central = list(
      analyte = "tusamitamab ravtansine DAR1 species (conjugated ADC)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    dar1_peripheral1 = list(
      analyte = "tusamitamab ravtansine DAR1 species (conjugated ADC)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    tumor_size = list(
      analyte = "tumor (sum of RECIST 1.1 target-lesion longest diameters)",
      units = "mm",
      specimen = "not applicable",
      verified = TRUE
    ),
    cumhaz = list(
      analyte = "Cumulative hazard of progression or death",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    TBILIR = list(
      description = "Baseline total bilirubin divided by the laboratory upper limit of normal. Power covariate on the tumour growth rate, centred on 0.296.",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Cerou 2026 Table 3 efficacy model 'beta logtBILN = -0.516'; Table 3 footnote median BILN 0.296; Data S4 'logtBILN = log(BILN/0.296)'.",
      source_name = "BILN"
    ),
    BMI = list(
      description = "Baseline body mass index. Power covariate on the tumour growth rate and on the PFS hazard, centred on 22.747 kg/m^2.",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Cerou 2026 Table 3 efficacy model 'beta logtBMI' = -2.796 (growth rate) and -2.017 (PFS hazard); Table 3 footnote median BMI 22.747; Data S4 'logtBMI = log(BMI/22.747)'.",
      source_name = "BMI"
    ),
    ALPR = list(
      description = "Baseline serum alkaline phosphatase divided by the laboratory upper limit of normal. Power covariate on the PFS hazard, centred on 0.75.",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Cerou 2026 Table 3 efficacy model 'beta logtALKN = 0.974'; Table 3 footnote median ALKN 0.75; Data S4 'logtALKN = log(ALKN/0.75)'.",
      source_name = "ALKN"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male (reference). Covariate on the PFS hazard.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Cerou 2026 Table 3 'beta SEX (Female) = -0.742' (hazard ratio 0.48); Data S4 SEX category '1' is the non-reference level.",
      source_name = "SEX"
    )
  )

  population <- list(
    n_subjects = 88,
    n_studies = 1,
    age_range = "31-91 years (median 62.5; all 92 nsq NSCLC Phase I patients)",
    weight_range = "not reported; body mass index 14.6-34.5 kg/m^2 (median 22.75)",
    sex_female_pct = 48.9,
    race_ethnicity = "83.7% Caucasian, 16.3% Asian",
    disease_state = "Previously treated advanced non-squamous NSCLC with high (>= 50% of cells, n = 62) or moderate (n = 26) CEACAM5 expression and at least two tumour-size measurements.",
    dose_range = "100 mg/m^2 IV Q2W.",
    regions = "Multinational (TED13751 / NCT02187848 expansion cohorts).",
    notes = "Cerou 2026 Tables 1-2. Demographics are tabulated for the 92 nsq NSCLC expansion patients, of whom 88 entered the model. The model was used with Phase III (CARMEN-LC03) baseline characteristics to predict Phase III outcomes."
  )

  ini({
    # ----- PK layer: Pouzin 2022 (Cerou 2026 reference 16), carried from
    # modellib('Pouzin_2022_tusamitamab'). Not re-estimated in Cerou 2026: the
    # individual PK parameters entered the joint fit as regressors (Data S3).
    lvc <- fixed(log(3.37)); label("ADC central volume Vc, shared by all DAR species (L)") # carried from modellib('Pouzin_2022_tusamitamab'): Pouzin 2022 Table 4 Vc = 3.37 L
    lvp <- fixed(log(2.54)); label("ADC peripheral volume Vp, shared by all DAR species (L)") # carried from modellib('Pouzin_2022_tusamitamab'): Pouzin 2022 Table 4 Vp = 2.54 L
    lq <- fixed(log(0.543)); label("ADC intercompartmental clearance Q (L/day)") # carried from modellib('Pouzin_2022_tusamitamab'): Pouzin 2022 Table 4 Q = 0.543 L/day
    lcladc <- fixed(log(0.392)); label("Proteolytic clearance of conjugated ADC species CL_ADC (L/day)") # carried from modellib('Pouzin_2022_tusamitamab'): Pouzin 2022 Table 4 CL_ADC = 0.392 L/day
    lkdec1 <- fixed(log(0.0565)); label("Deconjugation rate DAR1 to DAR0 (1/day)") # carried from modellib('Pouzin_2022_tusamitamab'): Pouzin 2022 Table 4 kdec1 = 0.0565/day
    lkdec2 <- fixed(log(0.181)); label("Deconjugation rate DAR2 to DAR1 (1/day)") # carried from modellib('Pouzin_2022_tusamitamab'): Pouzin 2022 Table 4 kdec2 = 0.181/day
    lkdec3 <- fixed(log(0.340)); label("Deconjugation rate DAR3 to DAR2 (1/day)") # carried from modellib('Pouzin_2022_tusamitamab'): Pouzin 2022 Table 4 kdec3 = 0.340/day
    lkdec4 <- fixed(log(0.525)); label("Deconjugation rate DAR4 to DAR3 (1/day)") # carried from modellib('Pouzin_2022_tusamitamab'): Pouzin 2022 Table 4 kdec4 = 0.525/day
    lkdec5 <- fixed(log(0.751)); label("Deconjugation rate DAR5 to DAR4 (1/day)") # carried from modellib('Pouzin_2022_tusamitamab'): Pouzin 2022 Table 4 kdec5 = 0.751/day
    lkdec6 <- fixed(log(0.938)); label("Deconjugation rate DAR6 to DAR5, also used for DAR7 and DAR8 (1/day)") # carried from modellib('Pouzin_2022_tusamitamab'): Pouzin 2022 Table 4 kdec6 = 0.938/day; Data S3 'k_dec8 = k_dec7 = k_dec6'
    lfrdar1 <- fixed(log(0.085 / 0.009)); label("Log ratio of the administered DAR1 to DAR8 fraction (unitless)") # carried from modellib('Pouzin_2022_tusamitamab'): Pouzin 2022 Table 4 F_DAR1 8.5%, F_DAR8 0.9%
    lfrdar2 <- fixed(log(0.175 / 0.009)); label("Log ratio of the administered DAR2 to DAR8 fraction (unitless)") # carried from modellib('Pouzin_2022_tusamitamab'): Pouzin 2022 Table 4 F_DAR2 17.5%
    lfrdar3 <- fixed(log(0.218 / 0.009)); label("Log ratio of the administered DAR3 to DAR8 fraction (unitless)") # carried from modellib('Pouzin_2022_tusamitamab'): Pouzin 2022 Table 4 F_DAR3 21.8%
    lfrdar4 <- fixed(log(0.199 / 0.009)); label("Log ratio of the administered DAR4 to DAR8 fraction (unitless)") # carried from modellib('Pouzin_2022_tusamitamab'): Pouzin 2022 Table 4 F_DAR4 19.9%
    lfrdar5 <- fixed(log(0.142 / 0.009)); label("Log ratio of the administered DAR5 to DAR8 fraction (unitless)") # carried from modellib('Pouzin_2022_tusamitamab'): Pouzin 2022 Table 4 F_DAR5 14.2%
    lfrdar6 <- fixed(log(0.071 / 0.009)); label("Log ratio of the administered DAR6 to DAR8 fraction (unitless)") # carried from modellib('Pouzin_2022_tusamitamab'): Pouzin 2022 Table 4 F_DAR6 7.1%
    lfrdar7 <- fixed(log(0.028 / 0.009)); label("Log ratio of the administered DAR7 to DAR8 fraction (unitless)") # carried from modellib('Pouzin_2022_tusamitamab'): Pouzin 2022 Table 4 F_DAR7 2.8%
    lfrnab <- fixed(log(0.071 / 0.009)); label("Log ratio of the administered naked-antibody to DAR8 fraction (unitless)") # carried from modellib('Pouzin_2022_tusamitamab'): Pouzin 2022 Table 4 F_NAB 7.1%

    # ----- Tumour size (Claret TGI): Cerou 2026 Table 3, efficacy model -----
    lrbase <- log(64.064); label("Typical baseline tumour size TS0 (mm)") # Cerou 2026 Table 3: TS0 = 64.064 mm (RSE 8%)
    lkgrow <- log(0.002); label("Exponential tumour growth rate kge (1/day)") # Cerou 2026 Table 3: kge = 0.002 day-1 (RSE 15%)
    cov_tbilir_kgrow <- -0.516; label("Power exponent of normalized bilirubin on the growth rate (unitless)") # Cerou 2026 Table 3: beta logtBILN = -0.516 (RSE 50%)
    cov_bmi_kgrow <- -2.796; label("Power exponent of BMI on the growth rate (unitless)") # Cerou 2026 Table 3: beta logtBMI = -2.796 (RSE 26%)
    lkkill <- log(0.031); label("Log-kill rate constant per uM of conjugated ADC (1/uM/day)") # Cerou 2026 Table 3: kkill = 0.031 day-1 (RSE 20%)
    lkdecay_drug_effect <- log(0.024); label("Resistance rate damping the drug effect over time, lambda (1/day)") # Cerou 2026 Table 3: lambda = 0.024 day-1 (RSE 27%)

    # ----- PFS: Cerou 2026 Table 3, efficacy model -----
    lscale_haz <- log(117.270); label("Scale of the log-logistic baseline hazard of progression Te (day)") # Cerou 2026 Table 3: Te = 117.270 days (RSE 12%)
    lhaz_shape <- log(2.433); label("Shape of the log-logistic baseline hazard of progression s (unitless)") # Cerou 2026 Table 3: s = 2.433 (RSE 10%)
    cov_slope_haz <- 5.031; label("Log-hazard change per mm/day of instantaneous tumour-size slope (day/mm)") # Cerou 2026 Table 3: beta link_TS: slopeTS = 5.031 (RSE 15%)
    cov_alpr_haz <- 0.974; label("Power exponent of normalized alkaline phosphatase on the PFS hazard (unitless)") # Cerou 2026 Table 3: beta logtALKN = 0.974 (RSE 35%)
    cov_bmi_haz <- -2.017; label("Power exponent of BMI on the PFS hazard (unitless)") # Cerou 2026 Table 3: beta logtBMI = -2.017 (RSE 36%)
    cov_sexf_haz <- -0.742; label("Log hazard ratio of progression for female vs male (unitless)") # Cerou 2026 Table 3: beta SEX (Female) = -0.742 (RSE 29%)

    # ----- PK IIV (Pouzin 2022 Table 4 SDs squared), fixed -----
    etalvc ~ fixed(0.060025) # carried from modellib('Pouzin_2022_tusamitamab'): Vc omega 0.245
    etalvp ~ fixed(0.366025) # carried from modellib('Pouzin_2022_tusamitamab'): Vp omega 0.605
    etalq ~ fixed(0.279841) # carried from modellib('Pouzin_2022_tusamitamab'): Q omega 0.529
    etalcladc ~ fixed(0.219961) # carried from modellib('Pouzin_2022_tusamitamab'): CL_ADC omega 0.469
    etalkdec1 ~ fixed(0.040804) # carried from modellib('Pouzin_2022_tusamitamab'): shared kdec omega 0.202
    etalfrdar1 ~ fixed(0.008281) # carried from modellib('Pouzin_2022_tusamitamab'): FR_DAR1 omega 0.091
    etalfrdar2 ~ fixed(0.008281) # carried from modellib('Pouzin_2022_tusamitamab'): FR_DAR2 omega 0.091
    etalfrdar3 ~ fixed(0.004356) # carried from modellib('Pouzin_2022_tusamitamab'): FR_DAR3 omega 0.066
    etalfrdar4 ~ fixed(0.003481) # carried from modellib('Pouzin_2022_tusamitamab'): FR_DAR4 omega 0.059
    etalfrdar5 ~ fixed(0.010404) # carried from modellib('Pouzin_2022_tusamitamab'): FR_DAR5 omega 0.102
    etalfrdar6 ~ fixed(0.017424) # carried from modellib('Pouzin_2022_tusamitamab'): FR_DAR6 omega 0.132
    etalfrdar7 ~ fixed(0.073984) # carried from modellib('Pouzin_2022_tusamitamab'): FR_DAR7 omega 0.272
    etalfrnab ~ fixed(0.174724) # carried from modellib('Pouzin_2022_tusamitamab'): FR_NAB omega 0.418

    # ----- Tumour-size IIV (Cerou 2026 Table 3 SDs squared) -----
    etalrbase ~ 0.571536 # Cerou 2026 Table 3: omega TS0 = 0.756 (RSE 8%)
    etalkgrow ~ 0.829921 # Cerou 2026 Table 3: omega kge = 0.911 (RSE 12%)
    etalkkill ~ 0.815409 # Cerou 2026 Table 3: omega kkill = 0.903 (RSE 17%)
    etalkdecay_drug_effect ~ 1.705636 # Cerou 2026 Table 3: omega lambda = 1.306 (RSE 19%)

    # Data S4 'errorModel=combined1(a1, b1)': SD = a + b * TS.
    addSd <- 1.675; label("Additive residual error on tumour size (mm)") # Cerou 2026 Table 3: Additive = 1.675 mm (RSE 12%)
    propSd <- 0.035; label("Proportional residual error on tumour size (fraction)") # Cerou 2026 Table 3: Proportional = 3.5% (RSE 14%)
  })

  model({
    # ----- PK (Data S3 structure; DM4, MeDM4 and naked-antibody states omitted
    # because they do not enter the tumour or PFS equations) -----
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    q <- exp(lq + etalq)
    cladc <- exp(lcladc + etalcladc)
    kdec1 <- exp(lkdec1 + etalkdec1)
    kdec2 <- exp(lkdec2 + etalkdec1)
    kdec3 <- exp(lkdec3 + etalkdec1)
    kdec4 <- exp(lkdec4 + etalkdec1)
    kdec5 <- exp(lkdec5 + etalkdec1)
    kdec6 <- exp(lkdec6 + etalkdec1)
    kdec7 <- kdec6
    kdec8 <- kdec6

    frdar1 <- exp(lfrdar1 + etalfrdar1)
    frdar2 <- exp(lfrdar2 + etalfrdar2)
    frdar3 <- exp(lfrdar3 + etalfrdar3)
    frdar4 <- exp(lfrdar4 + etalfrdar4)
    frdar5 <- exp(lfrdar5 + etalfrdar5)
    frdar6 <- exp(lfrdar6 + etalfrdar6)
    frdar7 <- exp(lfrdar7 + etalfrdar7)
    frnab <- exp(lfrnab + etalfrnab)
    sumfr <- 1 + frdar1 + frdar2 + frdar3 + frdar4 + frdar5 + frdar6 + frdar7 + frnab

    keladc <- cladc / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(dar8_central) <- -keladc * dar8_central - kdec8 * dar8_central - k12 * dar8_central + k21 * dar8_peripheral1
    d/dt(dar8_peripheral1) <- k12 * dar8_central - k21 * dar8_peripheral1
    d/dt(dar7_central) <- kdec8 * dar8_central - keladc * dar7_central - kdec7 * dar7_central - k12 * dar7_central + k21 * dar7_peripheral1
    d/dt(dar7_peripheral1) <- k12 * dar7_central - k21 * dar7_peripheral1
    d/dt(dar6_central) <- kdec7 * dar7_central - keladc * dar6_central - kdec6 * dar6_central - k12 * dar6_central + k21 * dar6_peripheral1
    d/dt(dar6_peripheral1) <- k12 * dar6_central - k21 * dar6_peripheral1
    d/dt(dar5_central) <- kdec6 * dar6_central - keladc * dar5_central - kdec5 * dar5_central - k12 * dar5_central + k21 * dar5_peripheral1
    d/dt(dar5_peripheral1) <- k12 * dar5_central - k21 * dar5_peripheral1
    d/dt(dar4_central) <- kdec5 * dar5_central - keladc * dar4_central - kdec4 * dar4_central - k12 * dar4_central + k21 * dar4_peripheral1
    d/dt(dar4_peripheral1) <- k12 * dar4_central - k21 * dar4_peripheral1
    d/dt(dar3_central) <- kdec4 * dar4_central - keladc * dar3_central - kdec3 * dar3_central - k12 * dar3_central + k21 * dar3_peripheral1
    d/dt(dar3_peripheral1) <- k12 * dar3_central - k21 * dar3_peripheral1
    d/dt(dar2_central) <- kdec3 * dar3_central - keladc * dar2_central - kdec2 * dar2_central - k12 * dar2_central + k21 * dar2_peripheral1
    d/dt(dar2_peripheral1) <- k12 * dar2_central - k21 * dar2_peripheral1
    d/dt(dar1_central) <- kdec2 * dar2_central - keladc * dar1_central - kdec1 * dar1_central - k12 * dar1_central + k21 * dar1_peripheral1
    d/dt(dar1_peripheral1) <- k12 * dar1_central - k21 * dar1_peripheral1

    # Each administration is entered as eight dose records (one per DAR
    # chain) carrying the total mg; f() applies the Data S3 'iv(..., p = F_DARi)'
    # split. The naked-antibody share (frnab / sumfr) is not dosed.
    f(dar8_central) <- 1 / sumfr
    f(dar7_central) <- frdar7 / sumfr
    f(dar6_central) <- frdar6 / sumfr
    f(dar5_central) <- frdar5 / sumfr
    f(dar4_central) <- frdar4 / sumfr
    f(dar3_central) <- frdar3 / sumfr
    f(dar2_central) <- frdar2 / sumfr
    f(dar1_central) <- frdar1 / sumfr

    Cc <- (dar1_central + dar2_central + dar3_central + dar4_central +
      dar5_central + dar6_central + dar7_central + dar8_central) / vc
    cm_adc <- Cc / 150000 * 1000 # Data S3 'CM_ADC = C_ADC/MW_ADC*1000', MW_ADC = 150000 g/mol: ug/mL -> uM

    # ----- Tumour size: Claret model with log-kill drug effect (Data S3) -----
    kgrow <- exp(lkgrow + etalkgrow + cov_tbilir_kgrow * log(TBILIR / 0.296) + cov_bmi_kgrow * log(BMI / 22.747))
    kkill <- exp(lkkill + etalkkill)
    kdecay_drug_effect <- exp(lkdecay_drug_effect + etalkdecay_drug_effect)
    kill <- kkill * cm_adc * exp(-kdecay_drug_effect * t) # Data S3: K = kkill * EXPOSURE * exp(-lambda * (t - Tstart)), Tstart = 0 at the first dose

    tumor_size(0) <- exp(lrbase + etalrbase)
    if (tumor_size > 1e12) {
      dts <- 0
    } else {
      dts <- (kgrow - kill) * tumor_size
    }
    d/dt(tumor_size) <- dts

    # ----- PFS: log-logistic baseline hazard x E x exp(beta * dTS/dt) -----
    scale_haz <- exp(lscale_haz)
    haz_shape <- exp(lhaz_shape)
    haz0 <- (haz_shape / scale_haz) * (t / scale_haz)^(haz_shape - 1) / (1 + (t / scale_haz)^haz_shape)
    hazmult <- exp(cov_alpr_haz * log(ALPR / 0.75) + cov_bmi_haz * log(BMI / 22.747) + cov_sexf_haz * SEXF)
    # Numerical guards, not part of the source model: in fast-growing tumours
    # exp(5.031 * dTS/dt) overflows and the solver fails. Capping the link term
    # at exp(30) and freezing cumhaz once it exceeds 50 change sur only where
    # it is already below exp(-50), about 2e-22.
    slope_term <- cov_slope_haz * dts
    if (slope_term > 30) {
      slope_term <- 30
    }
    haz <- haz0 * hazmult * exp(slope_term)
    if (cumhaz > 50) {
      dcumhaz <- 0
    } else {
      dcumhaz <- haz
    }
    d/dt(cumhaz) <- dcumhaz
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)

    tumor_size ~ add(addSd) + prop(propSd) + combined1()
  })
}
