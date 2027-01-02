Han_2018_methionineMetabolismCycle <- function() {
  description <- "Preclinical (rat). Seven-compartment mechanistic methionine metabolism cycle (MMC) model in Zucker Diabetic Fatty (ZDF) rats vs non-diabetic controls; predicts plasma methionine and homocysteine after IV methionine."
  reference <- "Han N, Chae JW, Jeon J, Lee J, Back HM, Song B, Kwon KI, Kim SK, Yun HY. Prediction of Methionine and Homocysteine levels in Zucker diabetic fatty (ZDF) rats as a DIS_DIAB animal model after consumption of a Methionine-rich diet. Nutr Metab (Lond). 2018;15:14. doi:10.1186/s12986-018-0247-1"
  vignette <- "Han_2018_methionineMetabolismCycle"
  units <- list(time = "h", dosing = "mmol/kg", concentration = "mmol/L")
  dosing <- "met"

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  paper_specific_parameters <- c(
    "lk_hcyhep_cys",
    "lk_hcyhep_hcy",
    "lk_methep_sam",
    "lk_sah_hcyhep",
    "lk_met_methep",
    "lk_methep_met",
    "lk_hcyhep_methep",
    "lk_homocysteine_plasma_liver",
    "lk_sam_sah"
  )

  compartmentData <- list(
    met = list(analyte = "methionine", units = NA_character_, specimen = "plasma", verified = FALSE),
    methep = list(analyte = "methionine", units = NA_character_, specimen = "lymph", verified = FALSE),
    sam = list(analyte = "S-adenosylmethionine", units = NA_character_, specimen = "tissue", verified = FALSE),
    sah = list(analyte = "S-adenosylhomocysteine", units = NA_character_, specimen = "tissue", verified = FALSE),
    hcyhep = list(analyte = "homocysteine", units = NA_character_, specimen = "lymph", verified = FALSE),
    cys = list(analyte = "cysteine", units = NA_character_, specimen = "plasma", verified = FALSE),
    hcy = list(analyte = "homocysteine", units = NA_character_, specimen = "plasma", verified = FALSE)
  )

  covariateData <- list(
    DIS_DIAB = list(
      description = "Type-2 diabetes mellitus indicator: 1 = Zucker Diabetic Fatty (ZDF/Gmi fa/fa) rat as DIS_DIAB model; 0 = non-diabetic control (ZDF/Gmi fa/?).",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Time-fixed cohort indicator from Han 2018 Methods (Study design). Multiplicative-on-log-scale effects (Han 2018 Eqs 8-11) on K_SH, K_HM, K_HC, K_HP, K_PH; coefficients derived from the Table 1 control vs ZDF point estimates as theta = log(K_ZDF / K_control). K_CM, K_MC, K_MS, K_SS, K_EL, and Vc are common to both cohorts (Han 2018 Results, paragraph 1: 'predicted without consideration of disease status').",
      source_name = "ZDF"
    )
  )

  population <- list(
    species = "rat (Zucker Diabetic Fatty: ZDF/Gmi fa/fa diabetic + ZDF/Gmi fa/? control)",
    n_studies = 1,
    disease_state = "Two cohorts: ZDF/Gmi fa/fa rats as a Type-2-diabetes mellitus model and ZDF/Gmi fa/? non-diabetic littermate controls (Han 2018 Methods, Study design).",
    dose_range = "Single intravenous bolus 0.8 mmol/kg methionine (mixture of L-methionine 0.6 mmol/kg + L-methionine-d4 0.2 mmol/kg). Blood sampled at 0, 10, 30, 60, 120, 210, 300, and 420 minutes after administration.",
    regions = "Republic of Korea (Chungnam National University, Daejeon; Seoul National University).",
    notes = "NONMEM 7.3.0 with Perl-Speaks-NONMEM 4.3.0, FOCE-INTER estimation. The Han 2018 paper does not numerically specify the residual-error variances ('Residual variability was explained by a combined error model using both additive and proportional error (equation was not shown)'); the packaged model therefore omits residual error and is intended for typical-value + IIV simulation rather than refitting. The paper reports IIV (%) as 70.1 for K_HM and 45.4 for K_HP in Table 1, interpreted here as %CV with variance = log((CV/100)^2 + 1). Per-group subject counts are not given in the paper. Vc = 0.15 L/kg is reported as the methionine plasma volume; the same Vc is reused for the homocysteine plasma compartment in the absence of a separately-reported homocysteine volume (see vignette Assumptions)."
  )

  ini({
    # Methionine compartment-transfer and elimination rate constants (Han 2018 Table 1; common to both cohorts -- see Results paragraph 1)
    lk_met_methep <- log(0.13);          label("Rate constant: methionine plasma -> hepatic (1/h)")     # Han 2018 Table 1 (point estimate 0.13, RSE 16.8 %)
    lk_methep_met <- fixed(log(0.0629)); label("Rate constant: methionine hepatic -> plasma (1/h)")     # Han 2018 Table 1 (no RSE reported; fixed during estimation)
    lk_methep_sam <- log(0.605);         label("Rate constant: methionine hepatic -> SAM via MAT (1/h)")# Han 2018 Table 1 (point estimate 0.605, RSE 9.5 %)
    lk_sam_sah <- fixed(log(3220));   label("Rate constant: SAM -> SAH via methyltransferases (1/h)")# Han 2018 Table 1 (no RSE reported; fixed during estimation)
    lkel <- fixed(log(0.245));  label("Methionine elimination rate constant (1/h)")            # Han 2018 Table 1 (no RSE reported; fixed during estimation)
    lvc  <- fixed(log(0.15));   label("Apparent volume of distribution for plasma compartments (L/kg)")  # Han 2018 Table 1 (no RSE reported; fixed during estimation)

    # SAH -> homocysteine and homocysteine-fate rate constants (Han 2018 Table 1 control-rat point estimates)
    lk_sah_hcyhep <- log(11.6);          label("Rate constant: SAH -> homocysteine via SAHH (1/h)")      # Han 2018 Table 1 control (point estimate 11.6, RSE 20.5 %)
    lk_hcyhep_methep <- log(30.7);          label("Rate constant: homocysteine -> methionine via BHMT (1/h)")# Han 2018 Table 1 control (point estimate 30.7, RSE 31.1 %)
    lk_hcyhep_cys <- log(11.1);          label("Rate constant: homocysteine -> cysteine via CBS (1/h)") # Han 2018 Table 1 control (point estimate 11.1, RSE 4.8 %)
    lk_hcyhep_hcy <- log(142);           label("Rate constant: homocysteine hepatic -> plasma (1/h)")    # Han 2018 Table 1 control (point estimate 142, RSE 18.5 %)
    lk_homocysteine_plasma_liver <- log(5.13);          label("Rate constant: homocysteine plasma -> hepatic (1/h)")    # Han 2018 Table 1 control (point estimate 5.13, RSE 10.4 %)

    # DIS_DIAB (ZDF) covariate effects (multiplicative on log scale, Han 2018 Eqs 8-11).
    # Coefficient = log(K_ZDF / K_control); ZDF cohort recovers when DIS_DIAB = 1.
    # Han 2018 Eq 8 (K_HM) and Eq 9 (K_HP) combine the etas with the ZDF effect;
    # Eq 10 covers one of the remaining rate constants (printed as K_HC); the source's
    # Eq 11 is reproduced for the last cohort-different rate constant in Table 1.
    # The five coefficients below correspond, one-for-one, to the five Table 1 rate
    # constants whose point estimates differ between cohorts.
    cov_t2dm_k_sah_hcyhep <- fixed(log(13.5 / 11.6));  label("DIS_DIAB (ZDF) log-scale effect on K_SH (unitless)")  # log(13.5/11.6) = +0.1519; Han 2018 Table 1
    cov_t2dm_k_hcyhep_methep <- fixed(log(2.54 / 30.7));  label("DIS_DIAB (ZDF) log-scale effect on K_HM; Eq 8 (unitless)")  # log(2.54/30.7) = -2.4910; Han 2018 Table 1
    cov_t2dm_k_hcyhep_cys <- fixed(log(0.52 / 11.1));  label("DIS_DIAB (ZDF) log-scale effect on K_HC; Eq 10 (unitless)") # log(0.52/11.1) = -3.0606; Han 2018 Table 1
    cov_t2dm_k_hcyhep_hcy <- fixed(log(20.4 / 142));   label("DIS_DIAB (ZDF) log-scale effect on K_HP; Eq 9 (unitless)")  # log(20.4/142)  = -1.9405; Han 2018 Table 1
    cov_t2dm_k_homocysteine_plasma_liver <- fixed(log(0.032 / 5.13)); label("DIS_DIAB (ZDF) log-scale effect on K_PH (unitless)")         # log(0.032/5.13)= -5.0760; Han 2018 Table 1

    # Inter-individual variability (Han 2018 Table 1 reports IIV as %; interpreted as CV%).
    # variance = log((CV/100)^2 + 1) for a log-normal random effect on the underlying rate constant.
    etalk_hcyhep_methep ~ log((70.1/100)^2 + 1)  # Han 2018 Table 1 IIV 70.1 %
    etalk_hcyhep_hcy ~ log((45.4/100)^2 + 1)  # Han 2018 Table 1 IIV 45.4 %

    # Residual variability: Han 2018 ('Residual variability was explained by a combined
    # error model using both additive and proportional error (equation was not shown)')
    # does not give numeric values, so residual error is intentionally omitted; the model
    # is intended for typical-value + IIV simulation. See population$notes.
  })

  model({
    # Individual rate constants (1/h)
    k_met_methep <- exp(lk_met_methep)
    k_methep_met <- exp(lk_methep_met)
    k_methep_sam <- exp(lk_methep_sam)
    k_sam_sah <- exp(lk_sam_sah)
    kel <- exp(lkel)
    vc  <- exp(lvc)

    # Cohort-stratified rate constants (DIS_DIAB = 0 -> control; DIS_DIAB = 1 -> ZDF).
    k_sah_hcyhep <- exp(lk_sah_hcyhep           + cov_t2dm_k_sah_hcyhep * DIS_DIAB)
    k_hcyhep_methep <- exp(lk_hcyhep_methep + etalk_hcyhep_methep + cov_t2dm_k_hcyhep_methep * DIS_DIAB)
    k_hcyhep_cys <- exp(lk_hcyhep_cys           + cov_t2dm_k_hcyhep_cys * DIS_DIAB)
    k_hcyhep_hcy <- exp(lk_hcyhep_hcy + etalk_hcyhep_hcy + cov_t2dm_k_hcyhep_hcy * DIS_DIAB)
    k_homocysteine_plasma_liver <- exp(lk_homocysteine_plasma_liver           + cov_t2dm_k_homocysteine_plasma_liver * DIS_DIAB)

    # ODE system (Han 2018 Eqs 1-7). Compartment paper-mapping:
    #   met    = A(1) methionine systemic circulation (plasma; observed)
    #   methep = A(2) methionine hepatic / metabolically-active compartment
    #   sam    = A(3) S-adenosylmethionine
    #   sah    = A(4) S-adenosyl-L-homocysteine
    #   hcyhep = A(5) homocysteine hepatic / metabolically-active compartment
    #   cys    = A(6) cysteine (terminal sink)
    #   hcy    = A(7) homocysteine systemic circulation (plasma; observed)
    # Eq 6 source-side prints `dA(6)/dt = K_HC * A(4)`; corrected here to `K_HC * A(5)`
    # to match Fig 1 (homocysteine -> cysteine via CBS) and the mass-balance of Eq 5
    # (which already debits K_HC * A(5) from the homocysteine hepatic pool). The cysteine
    # compartment is a terminal sink with no observation and no feedback, so the
    # correction does not affect predictions for the observed methionine / homocysteine
    # compartments. Documented in the vignette Errata.
    d/dt(met)    <- -k_met_methep * met    + k_methep_met * methep
    d/dt(methep) <-  k_met_methep * met    - k_methep_met * methep - k_methep_sam * methep - kel * methep + k_hcyhep_methep * hcyhep
    d/dt(sam)    <-  k_methep_sam * methep - k_sam_sah * sam
    d/dt(sah)    <-  k_sam_sah * sam    - k_sah_hcyhep * sah
    d/dt(hcyhep) <-  k_sah_hcyhep * sah    - k_hcyhep_methep * hcyhep - k_hcyhep_cys * hcyhep - k_hcyhep_hcy * hcyhep + k_homocysteine_plasma_liver * hcy
    d/dt(cys)    <-  k_hcyhep_cys * hcyhep
    d/dt(hcy)    <-  k_hcyhep_hcy * hcyhep - k_homocysteine_plasma_liver * hcy

    # Observation variables (plasma concentrations in mmol/L = mM).
    Cmet <- met / vc
    Chcy <- hcy / vc
  })
}
