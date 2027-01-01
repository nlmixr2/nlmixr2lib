Hodgson_2025_covid19Vaccine_rbd <- function() {
  description <- "QSP. Mechanistic humoral-immunity model of ancestral-RBD-binding memory B cells, plasmablasts and surrogate-virus-neutralization (sVNT) antibody titre after the second dose of the COVID-19 vaccines BNT162b2 (tozinameran) or ChAdOx1 nCoV-19 in infection-naive adult health care workers (Hodgson 2025; ancestral receptor-binding-domain (RBD) fit). A first-order-decaying vaccine antigen drives memory-B-cell production and differentiation into short-lived plasmablasts or, through a germinal-centre delay, long-lived plasma cells; both secrete antibody on the log10 sVNT IC50 scale. The memory-B-cell production rate and the two antibody production rates are inverse-logit functions of vaccine product, the interval between the first and second doses (< 28 vs >= 28 days) and age group, with individual random effects. Time zero is the second dose, given as a unit bolus into antigen; each subject's pre-dose memory-B-cell, plasmablast and sVNT values are the initial conditions. Posterior medians from the authors' deposited Stan fit."
  reference <- paste(
    "Hodgson D, Liu Y, Carolan L, Mahanty S, Subbarao K, Sullivan SG, Fox A,",
    "Kucharski A. Memory B cell proliferation drives differences in neutralising",
    "responses between ChAdOx1 and BNT162b2 SARS-CoV-2 vaccines.",
    "Front Immunol. 2025;16:1487066. doi:10.3389/fimmu.2025.1487066.",
    "Parameter values: posterior medians of the authors' fitted Stan model",
    "(https://github.com/dchodge/covidbcell, commit de63fc5,",
    "outputs/stanfit/nih_vac_wu_rbd_i.RDS; model src/cauchy_rk45_waneLLPC_ind.stan).",
    sep = " "
  )
  vignette <- "Hodgson_2025_covid19Vaccine"
  units <- list(
    time = "day",
    dosing = "vaccine dose (unit antigen bolus)",
    concentration = "% of memory B cells (cells); sVNT IC50 titre (nab_activity)"
  )
  dosing <- "antigen"

  # Immune-response states of Hodgson 2025 Figure SM4 (as implemented in the
  # authors' Stan code); none has a canonical compartment name.
  paper_specific_compartments <- c(
    "antigen",
    "plasma_short",
    "germinal_center",
    "plasma_long",
    "antibody_plasma_short",
    "antibody_plasma_long"
  )
  paper_specific_parameters <- c(
    "mtt_antigen",
    "mtt_bcell_memory",
    "mtt_plasma_short",
    "mtt_germinal_center",
    "mtt_plasma_long",
    "mtt_antibody",
    "logitkprolif",
    "logitkdiff",
    "logitkab_plasma_short",
    "logitfkab_plasma_long",
    "kprolif_max",
    "kab_plasma_short_max",
    "fkab_plasma_long_max",
    "fplasma_short",
    "kprolif",
    "kdiff",
    "kab_plasma_short",
    "fkab_plasma_long",
    "kab_plasma_long"
  )
  paper_specific_parameter_pattern <- "^cov_(trt_tozinameran|sars_vaccine_dose_interval|age_le30|age_40to50|age_50to60|age_gt60)_logit"

  compartmentData <- list(
    antigen = list(
      analyte = "vaccine antigen (BNT162b2 or ChAdOx1 nCoV-19), relative to the dose",
      units = "vaccine dose units",
      specimen = "not applicable",
      verified = TRUE
    ),
    bcell_memory = list(
      analyte = "activated ancestral-RBD-binding memory B cells that are not plasmablasts (CD19+ IgD- RBD+ CD71+)",
      units = "% of memory B cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    plasma_short = list(
      analyte = "ancestral-RBD-binding plasmablasts (activated memory B cells that are CD20- CD38+)",
      units = "% of memory B cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    germinal_center = list(
      analyte = "activated RBD-binding B cells in the germinal centre (latent)",
      units = "% of memory B cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    plasma_long = list(
      analyte = "RBD-binding long-lived plasma cells (latent)",
      units = "% of memory B cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    antibody_plasma_short = list(
      analyte = "neutralising antibody secreted by plasmablasts (sVNT, ancestral RBD-ACE2 inhibition)",
      units = "log10 sVNT IC50 titre",
      specimen = "serum",
      verified = TRUE
    ),
    antibody_plasma_long = list(
      analyte = "neutralising antibody secreted by long-lived plasma cells (sVNT, ancestral RBD-ACE2 inhibition)",
      units = "log10 sVNT IC50 titre",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    TRT_TOZINAMERAN = list(
      description = "Vaccine product of the second dose: 1 = BNT162b2 (tozinameran), 0 = ChAdOx1 nCoV-19",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ChAdOx1 nCoV-19; every subject received one of the two vaccines)",
      notes = "Hierarchical vaccine-type effect nu on logit(a1), logit(a3) and logit(a4) (supplement Equations 3). Recoded here as an effect of BNT162b2 relative to ChAdOx1: cov_trt_tozinameran_<param> = (nu_BNT - nu_ChAdOx1) * sigma_nu, computed per posterior draw.",
      source_name = "vax_type (Covax2_brand: 'P' = BNT162b2, 'AZ' = ChAdOx1)"
    ),
    SARS_VACCINE_DOSE_INTERVAL = list(
      description = "Days from the first to the second dose of the primary COVID-19 vaccine series",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only as the dosing-schedule group of Hodgson 2025, '< 28 days' vs '28+ days'; the authors' code assigns '<28 days' when d1_d2int < 28, so the indicator is (SARS_VACCINE_DOSE_INTERVAL >= 28). Reference: < 28 days.",
      source_name = "d1_d2int (time since first dose)"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only as the five age groups of Hodgson 2025. The authors' code builds them with cut(age, breaks = c(0, 30, 40, 50, 60, 100)), which closes each interval on the right, so the groups are AGE <= 30, (30, 40], (40, 50], (50, 60] and > 60 years (labelled '<30', '30-39', '40-49', '50-59' and '60+' in the paper). Reference group: (30, 40] years, the largest calibration group.",
      source_name = "age_screening"
    ),
    SARS_BCELL_MEMORY_PCT_BL = list(
      description = "Antigen-specific memory B cells that are not plasmablasts, as a percentage of memory B cells, before the second dose",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Initial condition bcell_memory(0). For this model the antigen is the ancestral RBD: the authors compute it as WuRBDofBmem - WuRBDofBmem * pbOfWuRBD / 100 (RBD-binding share of memory B cells minus its plasmablast part). The authors replaced a missing baseline with the cohort mean.",
      source_name = "Bmem (pre-second-dose visit)"
    ),
    SARS_PLASMABLAST_PCT_BL = list(
      description = "Antigen-specific plasmablasts as a percentage of memory B cells, before the second dose",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Initial condition plasma_short(0). For this model the antigen is the ancestral RBD: WuRBDofBmem * pbOfWuRBD / 100 in the authors' code.",
      source_name = "pbBmem (pre-second-dose visit)"
    ),
    SARS_SURROGATE_NEUTRALIZING_TITER_BL = list(
      description = "Surrogate-virus-neutralization (sVNT) 50% inhibition titre against the ancestral RBD before the second dose",
      units = "(reciprocal dilution)",
      type = "continuous",
      reference_category = NULL,
      notes = "Initial condition antibody_plasma_short(0) = log10(SARS_SURROGATE_NEUTRALIZING_TITER_BL), antibody_plasma_long(0) = 0 (authors' code: IC50hs = log10(IC50hs)). Sera with no detectable inhibition at the lowest dilution were assigned 1 (Methods 'Surrogate virus neutralization test assay'), and the authors set a missing baseline to log10 titre 0, so the antibody-negative value is 1.",
      source_name = "IC50hs (sVNT_W_PV.IC50)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 41L,
    n_studies = 1L,
    age_range = "18-60 years at enrolment (age groups: <30 y 7.3%, 30-39 y 36.6%, 40-49 y 19.5%, 50-59 y 31.7%, 60+ y 4.9%)",
    disease_state = "Healthy SARS-CoV-2-infection-naive health care workers",
    dose_range = "Second dose of BNT162b2 (80.5%) or ChAdOx1 nCoV-19 (19.5%); interval from the first dose < 28 days in 63.4% and >= 28 days in 36.6%",
    regions = "Australia",
    notes = "Calibration cohort: the PBMC subset of the Australian health care worker cohort (NCT05110911) sampled before the second dose and about 7, 14 and 200 days after it (supplement section 1.1 and Table SM1). A separate validation cohort (n = 22, DISCOVER-HCP-BOOSTER, Melbourne) was predicted from its pre-dose values, not fitted."
  )

  ini({
    # Durations (days) of each process. The Stan model estimates the mean
    # duration of each state and uses its reciprocal as the first-order rate
    # (src/cauchy_rk45_waneLLPC_ind.stan, transformed parameters theta[6:11]).
    # Values are posterior medians from outputs/stanfit/nih_vac_wu_rbd_i.RDS; the
    # paper shows these posteriors only graphically (Supplementary Figure S11).
    mtt_antigen <- 5.94324
    label("Mean duration of vaccine antigen, 30 * deltaAg (day)") # deposit posterior median of 30 * deltaAg = 5.94324 (95% CrI 2.91-12.2); prior U(1, 30) days (Table SM4)
    mtt_bcell_memory <- fixed(1000)
    label("Mean lifetime of memory B cells, deltaB (day)") # Table SM4 'deltaB' = 1000 days (fixed); Stan transformed data deltaM = 1000
    mtt_plasma_short <- 4.14356
    label("Mean lifetime of plasmablasts, deltaP (day)") # deposit posterior median deltaP = 4.14356 (95% CrI 2.38-5.73); prior N(4, 1)
    mtt_germinal_center <- 17.945
    label("Mean time in the germinal centre before plasma-cell output, deltaG (day)") # deposit posterior median deltaG = 17.945 (95% CrI 13.9-22.0); prior N(18, 2)
    mtt_plasma_long <- 722.11
    label("Mean lifetime of long-lived plasma cells, deltaL (day)") # deposit posterior median deltaL = 722.11 (95% CrI 400-1111); prior N(730, 200)
    mtt_antibody <- 29.5695
    label("Mean lifetime of neutralising antibody, deltaA (day)") # deposit posterior median deltaA = 29.5695 (95% CrI 19.9-39.4); prior N(30, 5)

    # Upper bounds of the inverse-logit transforms (supplement Equations 3:
    # 'b1 = 2, b3 = 6 and b4 = 0.5'); a2 has bound 1.
    kprolif_max <- fixed(2)
    label("Upper bound of the memory-B-cell production rate a1, percent of memory B cells per day per vaccine unit (%/day)") # supplement section 3.4 'b1 = 2'
    kab_plasma_short_max <- fixed(6)
    label("Upper bound of the plasmablast antibody production rate a3, log10 sVNT titre per percent plasmablasts per day (1/(%*day))") # supplement section 3.4 'b3 = 6'
    fkab_plasma_long_max <- fixed(0.5)
    label("Upper bound of the plasma-cell to plasmablast antibody production ratio a4 (unitless)") # supplement section 3.4 'b4 = 0.5'

    # Logit-scale linear predictors at the reference cell: ChAdOx1, dose
    # interval < 28 days, age (30, 40] years. Each is the per-draw sum
    # beta + nu_ChAdOx1 * sigma_nu + tau_<28d * sigma_tau + alpha_30-39 * sigma_alpha
    # of Stan param_k + v_k[2] * sigmav_k + t_k[1] * sigmat_k + a_k[2] * sigmaa_k,
    # summarised by its posterior median.
    logitkprolif <- -2.65246
    label("Logit of a1 / 2 at the reference cell, memory-B-cell production per vaccine unit (unitless)") # deposit posterior median -2.65246 (95% CrI -3.47 to -2.07)
    logitkdiff <- 2.07737
    label("Logit of a2, memory-B-cell differentiation rate per vaccine unit; no covariates or IIV (unitless)") # deposit posterior median param2 = 2.07737 (a2 = 0.889; 95% CrI 0.546-0.991)
    logitkab_plasma_short <- -1.42005
    label("Logit of a3 / 6 at the reference cell, antibody production per plasmablast (unitless)") # deposit posterior median -1.42005 (95% CrI -2.09 to 0.200)
    logitfkab_plasma_long <- -1.70166
    label("Logit of a4 / 0.5 at the reference cell, plasma-cell to plasmablast antibody production ratio (unitless)") # deposit posterior median -1.70166 (95% CrI -3.25 to -0.397)
    fplasma_short <- 0.620445
    label("Fraction of differentiating memory B cells that become plasmablasts, p1 (fraction)") # deposit posterior median prop_asc = 0.620445 (95% CrI 0.523-0.713); prior Beta(60, 40)

    # Hierarchical covariate effects on the logit scale, as differences from
    # the reference level, posterior medians of the per-draw differences.
    cov_trt_tozinameran_logitkprolif <- 0.70457
    label("BNT162b2 vs ChAdOx1 effect on logit(a1) (unitless)") # deposit (v_1[1] - v_1[2]) * sigmav1 median 0.70457 (95% CrI 0.193-1.45)
    cov_sars_vaccine_dose_interval_logitkprolif <- 0.0227816
    label("Dose interval >= 28 vs < 28 days effect on logit(a1) (unitless)") # deposit (t_1[2] - t_1[1]) * sigmat1 median 0.0227816 (95% CrI -0.332 to 0.344)
    cov_age_le30_logitkprolif <- 0.0106167
    label("Age <= 30 vs (30, 40] years effect on logit(a1) (unitless)") # deposit (a_1[1] - a_1[2]) * sigmaa1 median 0.0106167
    cov_age_40to50_logitkprolif <- 0.00813833
    label("Age (40, 50] vs (30, 40] years effect on logit(a1) (unitless)") # deposit (a_1[3] - a_1[2]) * sigmaa1 median 0.00813833
    cov_age_50to60_logitkprolif <- -0.00190454
    label("Age (50, 60] vs (30, 40] years effect on logit(a1) (unitless)") # deposit (a_1[4] - a_1[2]) * sigmaa1 median -0.00190454
    cov_age_gt60_logitkprolif <- 0.000715968
    label("Age > 60 vs (30, 40] years effect on logit(a1) (unitless)") # deposit (a_1[5] - a_1[2]) * sigmaa1 median 0.000715968

    cov_trt_tozinameran_logitkab_plasma_short <- -0.0248896
    label("BNT162b2 vs ChAdOx1 effect on logit(a3) (unitless)") # deposit (v_3[1] - v_3[2]) * sigmav3 median -0.0248896 (95% CrI -0.973 to 0.456)
    cov_sars_vaccine_dose_interval_logitkab_plasma_short <- 0.205142
    label("Dose interval >= 28 vs < 28 days effect on logit(a3) (unitless)") # deposit (t_3[2] - t_3[1]) * sigmat3 median 0.205142 (95% CrI -0.0842 to 0.675)
    cov_age_le30_logitkab_plasma_short <- -0.0119763
    label("Age <= 30 vs (30, 40] years effect on logit(a3) (unitless)") # deposit (a_3[1] - a_3[2]) * sigmaa3 median -0.0119763
    cov_age_40to50_logitkab_plasma_short <- -0.0119006
    label("Age (40, 50] vs (30, 40] years effect on logit(a3) (unitless)") # deposit (a_3[3] - a_3[2]) * sigmaa3 median -0.0119006
    cov_age_50to60_logitkab_plasma_short <- -0.0365568
    label("Age (50, 60] vs (30, 40] years effect on logit(a3) (unitless)") # deposit (a_3[4] - a_3[2]) * sigmaa3 median -0.0365568
    cov_age_gt60_logitkab_plasma_short <- -0.00663576
    label("Age > 60 vs (30, 40] years effect on logit(a3) (unitless)") # deposit (a_3[5] - a_3[2]) * sigmaa3 median -0.00663576

    cov_trt_tozinameran_logitfkab_plasma_long <- 0.224381
    label("BNT162b2 vs ChAdOx1 effect on logit(a4) (unitless)") # deposit (v_4[1] - v_4[2]) * sigmav4 median 0.224381 (95% CrI -0.260 to 1.47)
    cov_sars_vaccine_dose_interval_logitfkab_plasma_long <- -0.021787
    label("Dose interval >= 28 vs < 28 days effect on logit(a4) (unitless)") # deposit (t_4[2] - t_4[1]) * sigmat4 median -0.021787 (95% CrI -0.716 to 0.455)
    cov_age_le30_logitfkab_plasma_long <- -0.209163
    label("Age <= 30 vs (30, 40] years effect on logit(a4) (unitless)") # deposit (a_4[1] - a_4[2]) * sigmaa4 median -0.209163
    cov_age_40to50_logitfkab_plasma_long <- -0.216844
    label("Age (40, 50] vs (30, 40] years effect on logit(a4) (unitless)") # deposit (a_4[3] - a_4[2]) * sigmaa4 median -0.216844
    cov_age_50to60_logitfkab_plasma_long <- -0.0826772
    label("Age (50, 60] vs (30, 40] years effect on logit(a4) (unitless)") # deposit (a_4[4] - a_4[2]) * sigmaa4 median -0.0826772
    cov_age_gt60_logitfkab_plasma_long <- -0.215701
    label("Age > 60 vs (30, 40] years effect on logit(a4) (unitless)") # deposit (a_4[5] - a_4[2]) * sigmaa4 median -0.215701

    # Individual-level effects rho ~ N(0, sigma_i) on the logit scale
    # (Table SM4); variance = (posterior median of sigma_i)^2.
    etalogitkprolif ~ 0.0027822 # deposit sigmai1 median 0.0527466 -> 0.0527466^2
    etalogitkab_plasma_short ~ 0.00177045 # deposit sigmai3 median 0.0420767 -> 0.0420767^2
    etalogitfkab_plasma_long ~ 0.0330207 # deposit sigmai4 median 0.181716 -> 0.181716^2

    # Normal observation error on each biomarker (supplement Equations 2).
    addSd_bcell_memory <- 0.234226
    label("Additive residual SD of memory B cells, sigma_B, percent of memory B cells (%)") # deposit posterior median sigma_M = 0.234226 (95% CrI 0.198-0.281)
    addSd_plasma_short <- 0.386122
    label("Additive residual SD of plasmablasts, sigma_P, percent of memory B cells (%)") # deposit posterior median sigma_P = 0.386122 (95% CrI 0.331-0.460)
    expSd_nab_activity <- 0.838012
    label("Log-normal residual SD of the sVNT titre, natural-log units: sigma_A on log10 * log(10) (unitless)") # deposit posterior median sigma_A = 0.363944 log10 units (95% CrI 0.270-0.471) -> 0.363944 * log(10)
  })

  model({
    # Age groups of the authors' cut(age, breaks = c(0, 30, 40, 50, 60, 100))
    age_le30 <- AGE <= 30
    age_40to50 <- AGE > 40 & AGE <= 50
    age_50to60 <- AGE > 50 & AGE <= 60
    age_gt60 <- AGE > 60
    dose_interval_ge28 <- SARS_VACCINE_DOSE_INTERVAL >= 28

    # Supplement Equations 3: a_k = expit(linear predictor) * b_k
    kprolif <- kprolif_max * expit(logitkprolif +
      cov_trt_tozinameran_logitkprolif * TRT_TOZINAMERAN +
      cov_sars_vaccine_dose_interval_logitkprolif * dose_interval_ge28 +
      cov_age_le30_logitkprolif * age_le30 + cov_age_40to50_logitkprolif * age_40to50 +
      cov_age_50to60_logitkprolif * age_50to60 + cov_age_gt60_logitkprolif * age_gt60 +
      etalogitkprolif)
    kdiff <- expit(logitkdiff)
    kab_plasma_short <- kab_plasma_short_max * expit(logitkab_plasma_short +
      cov_trt_tozinameran_logitkab_plasma_short * TRT_TOZINAMERAN +
      cov_sars_vaccine_dose_interval_logitkab_plasma_short * dose_interval_ge28 +
      cov_age_le30_logitkab_plasma_short * age_le30 + cov_age_40to50_logitkab_plasma_short * age_40to50 +
      cov_age_50to60_logitkab_plasma_short * age_50to60 + cov_age_gt60_logitkab_plasma_short * age_gt60 +
      etalogitkab_plasma_short)
    fkab_plasma_long <- fkab_plasma_long_max * expit(logitfkab_plasma_long +
      cov_trt_tozinameran_logitfkab_plasma_long * TRT_TOZINAMERAN +
      cov_sars_vaccine_dose_interval_logitfkab_plasma_long * dose_interval_ge28 +
      cov_age_le30_logitfkab_plasma_long * age_le30 + cov_age_40to50_logitfkab_plasma_long * age_40to50 +
      cov_age_50to60_logitfkab_plasma_long * age_50to60 + cov_age_gt60_logitfkab_plasma_long * age_gt60 +
      etalogitfkab_plasma_long)
    # The Stan ODE call passes theta[3] * theta[4] as the plasma-cell antibody
    # production rate, so a4 scales the plasmablast rate a3.
    kab_plasma_long <- kab_plasma_short * fkab_plasma_long

    # ODEs of src/cauchy_rk45_waneLLPC_ind.stan. The Stan code integrates the
    # antigen analytically as exp(-t / mtt_antigen) with V(0) = 1; here it is a
    # state dosed with a unit bolus at the second dose, which is identical.
    # Figure SM4's printed equations differ from the fitted code (dL/dt uses
    # a4 * P, dA/dt adds A * deltaA); the code is followed.
    d/dt(antigen) <- -antigen / mtt_antigen
    d/dt(bcell_memory) <- antigen * kprolif - antigen * kdiff * bcell_memory -
      bcell_memory / mtt_bcell_memory
    d/dt(plasma_short) <- antigen * kdiff * fplasma_short * bcell_memory -
      plasma_short / mtt_plasma_short
    d/dt(antibody_plasma_short) <- kab_plasma_short * plasma_short -
      antibody_plasma_short / mtt_antibody
    d/dt(germinal_center) <- antigen * kdiff * (1 - fplasma_short) * bcell_memory -
      germinal_center / mtt_germinal_center
    d/dt(plasma_long) <- germinal_center / mtt_germinal_center - plasma_long / mtt_plasma_long
    d/dt(antibody_plasma_long) <- kab_plasma_long * plasma_long -
      antibody_plasma_long / mtt_antibody

    # Pre-dose values as initial conditions (authors' create_datalist_stan)
    bcell_memory(0) <- SARS_BCELL_MEMORY_PCT_BL
    plasma_short(0) <- SARS_PLASMABLAST_PCT_BL
    antibody_plasma_short(0) <- log10(SARS_SURROGATE_NEUTRALIZING_TITER_BL)

    # The fitted sVNT is the sum of the two antibody states on the log10 IC50
    # scale; normal error on log10 is log-normal error on the titre.
    nab_activity <- 10^(antibody_plasma_short + antibody_plasma_long)

    bcell_memory ~ add(addSd_bcell_memory)
    plasma_short ~ add(addSd_plasma_short)
    nab_activity ~ lnorm(expSd_nab_activity)
  })
}
