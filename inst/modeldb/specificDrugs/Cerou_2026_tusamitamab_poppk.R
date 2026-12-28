Cerou_2026_tusamitamab_poppk <- function() {
  description <- "Two-compartment population PK model of conjugated tusamitamab ravtansine (SAR408701, anti-CEACAM5 antibody-drug conjugate) with linear elimination from the central compartment, fitted to pooled Phase I (TED13751) and Phase III (CARMEN-LC03) data in adults with advanced solid tumours, mostly non-squamous NSCLC (Cerou 2026 Appendix S1 Table S2). Clearance depends on albumin, normalized alkaline phosphatase, body surface area, normalized LDH, circulating CEA, baseline tumour size and drug product; central volume on body surface area, drug product and sex; peripheral volume on body surface area, baseline tumour size and CEACAM5 expression level."
  reference <- paste(
    "Cerou M, Veyrat-Follet C, Fliscounakis-Huynh S, Pouzin C, Fagniez N,",
    "Mihaljevic F, Chadjaa M, Comets E, Thai HT. Novel Drug-Disease Modeling",
    "Framework for Oncology Benefit-Risk Evaluation: Application to",
    "Tusamitamab Ravtansine. CPT Pharmacometrics Syst Pharmacol.",
    "2026;15(2):e70190. doi:10.1002/psp4.70190.",
    sep = " "
  )
  vignette <- "Cerou_2026_tusamitamab"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ug/mL"
  )

  compartmentData <- list(
    central = list(
      analyte = "tusamitamab ravtansine (conjugated antibody-drug conjugate)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "tusamitamab ravtansine (conjugated antibody-drug conjugate)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    ALB = list(
      description = "Baseline serum albumin. Power covariate on clearance.",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Cerou 2026 Table S2 '+betaALB = -0.817' on CL; footnote 'ALB: Albumin (g/L)'. The pooled-analysis median is not reported, so the model centres on 40 g/L (a standard adult value, not a published median); see the vignette's Assumptions and deviations.",
      source_name = "ALB"
    ),
    ALPR = list(
      description = "Baseline serum alkaline phosphatase divided by the laboratory upper limit of normal. Power covariate on clearance.",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Cerou 2026 Table S2 '+betaALKPN = 0.159' on CL. Centred on 0.863, the Phase I (N = 254) median in the Data S2 Monolix project ('logtALKN = log(ALKN/0.863)'); the pooled N = 447 median is not reported.",
      source_name = "ALKPN"
    ),
    BSA = list(
      description = "Baseline body surface area. Power covariate on clearance, central volume and peripheral volume.",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Cerou 2026 Table S2 '+betaBSA' = 1.18 (CL), 0.887 (Vc), 1.36 (Vp). Centred on 1.784 m^2, the Phase I median in Data S2 ('logtBSA = log(BSA/1.784)').",
      source_name = "BSA"
    ),
    LDHR = list(
      description = "Baseline serum lactate dehydrogenase divided by the laboratory upper limit of normal. Power covariate on clearance.",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Cerou 2026 Table S2 '+betaLDHN = 0.0777' on CL. Centred on 1.11, the Phase I median in Data S2 ('logtLDHN = log(LDHN/1.11)').",
      source_name = "LDHN"
    ),
    CARCINOEMBRYONIC_ANTIGEN = list(
      description = "Baseline circulating carcinoembryonic antigen. Enters clearance linearly on the log10 scale, as log10 of the concentration in pg/mL.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Cerou 2026 Table S2 '+betaLOGSHED = 0.238' on CL; footnote 'LOGSHED: LOG10 value of circulating CEA (pg/mL)'. The model forms LOGSHED = log10(CARCINOEMBRYONIC_ANTIGEN * 1000) from the concentration in ng/mL and centres it on 4.752 = log10(56530), the Phase I CEA median of 56.53 ng/mL in Data S2 ('logtCEA = log(CEA/56.53)').",
      source_name = "LOGSHED"
    ),
    TUM_SLD = list(
      description = "Baseline sum of the longest diameters of the target lesions. Power covariate on clearance and peripheral volume.",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = "Cerou 2026 Table S2 '+betaTMBD' = 0.105 (CL), 0.261 (Vp); footnote 'TMBD: sum of target lesions at baseline (mm)'. Centred on 84 mm, the Phase I median (Table 2; Data S2 'logtTSBASE = log(TSBASE/84)').",
      source_name = "TMBD"
    ),
    FORM_TUSAMITAMAB_P1F1 = list(
      description = "Drug product indicator, 1 = Phase I drug product P1F1, 0 = Phase III drug product P2F2 (reference).",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Cerou 2026 Table S2 '+betaDRUG_PRODUCT (ref = P2F2)' = 0.212 (CL), 0.191 (Vc); footnote 'DRUG_PRODUCT: drug formulation / P1F1 or P2F2'. Appendix S1 states the model accounts for the formulation change between the Phase I and Phase III trials.",
      source_name = "DRUG_PRODUCT"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male (reference). Covariate on central volume.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Cerou 2026 Table S2 '+betaSEX (ref = Male) = -0.0876' on Vc.",
      source_name = "SEX"
    ),
    TUMTP_NSCLC_NSQ_CEACAM5_MODERATE = list(
      description = "Tumour-type indicator, 1 = non-squamous NSCLC with moderate CEACAM5 expression, 0 = non-squamous NSCLC with high CEACAM5 expression (reference). Covariate on peripheral volume.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Cerou 2026 Table S2 '+betaTUMOR_TYPE (ref = NSQ-NSCLC-high) = -0.433' on Vp; footnote 'TUMOR_TYPE: NSQ-NSCLC-moderate/high'. High expression = CEACAM5 at intensity 2+/3+ in >= 50% of tumour cells, moderate = in >= 1% and < 50% of cells (Table 2 footnotes). How the Phase I colorectal, gastric and SCLC patients were coded is not reported.",
      source_name = "TUMOR_TYPE"
    )
  )

  population <- list(
    n_subjects = 447,
    n_studies = 2,
    age_range = "Phase I 31-91 years (median 62); Phase III tusamitamab arm 36-82 years (median 64)",
    weight_range = "not reported; body mass index Phase I 14.6-40.8 kg/m^2 (median 24.1)",
    sex_female_pct = "38.6% (Phase I) and 36.6% (Phase III tusamitamab arm)",
    race_ethnicity = "Phase I: 82.3% Caucasian, 17.7% Asian; Phase III tusamitamab arm: 59.3% Caucasian, 27.8% Asian",
    disease_state = "Advanced solid tumours expressing CEACAM5: Phase I non-squamous NSCLC (high or moderate CEACAM5), colorectal, gastric and small-cell lung cancer; Phase III previously treated metastatic non-squamous NSCLC with CEACAM5-positive tumours.",
    dose_range = "Phase I 5-190 mg/m^2 IV (Q2W, Q3W, or a 120-170 mg/m^2 loading dose then 100 mg/m^2 Q2W); Phase III 100 mg/m^2 IV Q2W.",
    regions = "Multinational (TED13751 / NCT02187848 and CARMEN-LC03 / NCT04154956).",
    notes = "Pooled Phase I (N = 254) and Phase III (tusamitamab arm) PK data, N = 447 (Cerou 2026 Appendix S1 Table S2). Demographics are reported separately for the two trials in Table 2; a pooled summary is not given. The Phase III Tusa arm used the P2F2 drug product, the Phase I trial the P1F1 product."
  )

  ini({
    lcl <- log(0.411); label("Clearance at reference covariates (L/day)") # Cerou 2026 Table S2: CL = 0.411 L/d (RSE 2%)
    lvc <- log(3.08); label("Central volume at reference covariates (L)") # Cerou 2026 Table S2: Vc = 3.08 L (RSE 2%)
    lq <- log(0.696); label("Intercompartmental clearance (L/day)") # Cerou 2026 Table S2: Q = 0.696 L/d (RSE 4%)
    lvp <- log(2.36); label("Peripheral volume at reference covariates (L)") # Cerou 2026 Table S2: Vp = 2.36 L (RSE 6%)

    cov_alb_cl <- -0.817; label("Power exponent of albumin on CL (unitless)") # Cerou 2026 Table S2: +betaALB = -0.817 (RSE 13%)
    cov_alpr_cl <- 0.159; label("Power exponent of normalized alkaline phosphatase on CL (unitless)") # Cerou 2026 Table S2: +betaALKPN = 0.159 (RSE 15%)
    cov_bsa_cl <- 1.18; label("Power exponent of body surface area on CL (unitless)") # Cerou 2026 Table S2: +betaBSA = 1.18 (RSE 10%)
    cov_ldhr_cl <- 0.0777; label("Power exponent of normalized LDH on CL (unitless)") # Cerou 2026 Table S2: +betaLDHN = 0.0777 (RSE 32%)
    cov_cea_cl <- 0.238; label("Log-scale CL change per unit log10 of circulating CEA in pg/mL (unitless)") # Cerou 2026 Table S2: +betaLOGSHED = 0.238 (RSE 26%)
    cov_tum_sld_cl <- 0.105; label("Power exponent of baseline sum of target-lesion diameters on CL (unitless)") # Cerou 2026 Table S2: +betaTMBD = 0.105 (RSE 19%)
    cov_form_p1f1_cl <- 0.212; label("Log-scale CL shift for the Phase I drug product P1F1 vs P2F2 (unitless)") # Cerou 2026 Table S2: +betaDRUG_PRODUCT (ref = P2F2) = 0.212 (RSE 13%)

    cov_bsa_vc <- 0.887; label("Power exponent of body surface area on Vc (unitless)") # Cerou 2026 Table S2: +betaBSA = 0.887 (RSE 12%)
    cov_form_p1f1_vc <- 0.191; label("Log-scale Vc shift for the Phase I drug product P1F1 vs P2F2 (unitless)") # Cerou 2026 Table S2: +betaDRUG_PRODUCT (ref = P2F2) = 0.191 (RSE 12%)
    cov_sexf_vc <- -0.0876; label("Log-scale Vc shift for female vs male (unitless)") # Cerou 2026 Table S2: +betaSEX (ref = Male) = -0.0876 (RSE 29%)

    cov_bsa_vp <- 1.36; label("Power exponent of body surface area on Vp (unitless)") # Cerou 2026 Table S2: +betaBSA = 1.36 (RSE 26%)
    cov_tum_sld_vp <- 0.261; label("Power exponent of baseline sum of target-lesion diameters on Vp (unitless)") # Cerou 2026 Table S2: +betaTMBD = 0.261 (RSE 25%)
    cov_tumtp_nsclc_nsq_ceacam5_moderate_vp <- -0.433; label("Log-scale Vp shift for moderate vs high CEACAM5 non-squamous NSCLC (unitless)") # Cerou 2026 Table S2: +betaTUMOR_TYPE (ref = NSQ-NSCLC-high) = -0.433 (RSE 19%)

    # IIV reported as CV%; omega^2 = log(1 + CV^2). Corr_CL_Vc = 0.510, so
    # cov = 0.510 * sqrt(0.072391 * 0.045600) = 0.029302.
    etalcl + etalvc ~ c(
      0.072391,
      0.029302, 0.045600
    ) # Cerou 2026 Table S2: CL CV 27.4%, Vc CV 21.6%, Corr_CL_Vc 0.510
    etalq ~ 0.176974 # Cerou 2026 Table S2: Q CV 44.0%
    etalvp ~ 0.405364 # Cerou 2026 Table S2: Vp CV 70.7%

    addSd <- 0.58; label("Additive residual error (ug/mL)") # Cerou 2026 Table S2: sigma add = 580 ng/mL (RSE 7%)
    propSd <- 0.11; label("Proportional residual error (fraction)") # Cerou 2026 Table S2: sigma prop = 11.0% (RSE 2%)
  })

  model({
    # Phase I medians from the Data S2 Monolix project; ALB centred on 40 g/L
    # (pooled medians unreported, see covariateData notes).
    logshed <- log10(CARCINOEMBRYONIC_ANTIGEN * 1000) # Table S2 LOGSHED = log10(CEA in pg/mL); supplied in ng/mL

    cl <- exp(lcl + etalcl +
      cov_alb_cl * log(ALB / 40) +
      cov_alpr_cl * log(ALPR / 0.863) +
      cov_bsa_cl * log(BSA / 1.784) +
      cov_ldhr_cl * log(LDHR / 1.11) +
      cov_cea_cl * (logshed - 4.752) +
      cov_tum_sld_cl * log(TUM_SLD / 84) +
      cov_form_p1f1_cl * FORM_TUSAMITAMAB_P1F1)
    vc <- exp(lvc + etalvc +
      cov_bsa_vc * log(BSA / 1.784) +
      cov_form_p1f1_vc * FORM_TUSAMITAMAB_P1F1 +
      cov_sexf_vc * SEXF)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp +
      cov_bsa_vp * log(BSA / 1.784) +
      cov_tum_sld_vp * log(TUM_SLD / 84) +
      cov_tumtp_nsclc_nsq_ceacam5_moderate_vp * TUMTP_NSCLC_NSQ_CEACAM5_MODERATE)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
