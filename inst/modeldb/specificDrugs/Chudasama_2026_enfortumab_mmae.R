Chudasama_2026_enfortumab_mmae <- function() {
  description <- paste(
    "Population pharmacokinetic model of enfortumab vedotin (conjugated",
    "antibody-drug conjugate, ADC) and unconjugated monomethyl auristatin E",
    "(MMAE) used to derive individual exposures for the exposure-response",
    "analysis of first-line enfortumab vedotin plus pembrolizumab in locally",
    "advanced or metastatic urothelial cancer (Chudasama 2026; EV-103 and",
    "EV-302, 1.25 mg/kg IV on days 1 and 8 of a 21-day cycle). The ADC layer",
    "is the linear three-compartment model of Zuo 2024 (final model, all",
    "covariates), adopted unchanged. The MMAE layer is the revised",
    "two-compartment model of Chudasama 2026 Supplementary Table S1: MMAE",
    "enters at DAR(t) * CLA/V1 * ADC amount with DAR(t) = 3.8 * exp(-BETA *",
    "TAD) (the Zuo 2024 formation link), multiplied by the empirical",
    "time-dependent decline exp(EMPIR(t)), EMPIR(t) = TMAX * t / (TC50 + t)",
    "with t the time since the first dose. MMAE covariates: body weight,",
    "creatinine clearance, albumin and ECOG performance status >= 1 on",
    "clearance; albumin and body weight (fixed linear) on central volume.",
    "Distinct from Chudasama_2026_enfortumab, which is the PK / tumour growth",
    "inhibition model of a different Chudasama 2026 paper (J Clin Pharmacol)",
    "and carries only the ADC layer."
  )
  reference <- paste(
    "Chudasama VL, Kastrissios H, Kadry H, Zhang D, Hamed S, Poondru S,",
    "Bhattacharya S, Wada R, Garg A, Chia YL.",
    "Exposure-Response Analysis of Enfortumab Vedotin",
    "Plus Pembrolizumab as First-Line Therapy for Locally Advanced or",
    "Metastatic Urothelial Cancer. Clin Pharmacol Ther. 2026.",
    "doi:10.1002/cpt.70466. PMID 42717277; PMCID PMC13558467.",
    "MMAE parameter values from Supplementary Table S1, which credits them to",
    "'Zhang et al, 2026, unpublished data' (final model run52.lst).",
    "ADC layer and MMAE formation link: Zuo P, Bonate P, Garg A, Matsangou M,",
    "Tang M. Population Pharmacokinetic Modeling and Exposure-Response",
    "Analysis for the Antibody-Drug Conjugate Enfortumab Vedotin in Locally",
    "Advanced or Metastatic Urothelial Carcinoma. Clin Pharmacol Ther.",
    "2024;116(5):1278-1288. doi:10.1002/cpt.3383 (Table 1, Figure 2 legend,",
    "Supplementary Figure S1). Molecular weights: Choules MP et al. J",
    "Pharmacokinet Pharmacodyn. 2024;51(5):417-428.",
    "doi:10.1007/s10928-023-09877-5 (Tables 1 and 2)."
  )
  vignette <- "Chudasama_2026_enfortumab_mmae"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/mL"
  )

  # Cc (ADC) is in ug/mL == mg/L. Cc_mmae is in ng/mL, the unit of
  # Chudasama 2026 Table 2 and Table S4: central_mmae is in mg of MMAE, so
  # 1000 * central_mmae / vc_mmae is ng/mL.
  compartmentData <- list(
    central = list(
      analyte = "enfortumab vedotin (conjugated antibody-drug conjugate)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "enfortumab vedotin (conjugated antibody-drug conjugate)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "enfortumab vedotin (conjugated antibody-drug conjugate)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    central_mmae = list(
      analyte = "unconjugated monomethyl auristatin E (MMAE)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_mmae = list(
      analyte = "unconjugated monomethyl auristatin E (MMAE)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight. ADC (Zuo 2024): power covariate on CLA, Q2, Q3 (one shared exponent) and V1, V2, V3 (a second shared exponent), reference 75 kg. MMAE (Chudasama 2026 Table S1): estimated power exponent on CLM and fixed linear scaling (exponent 1) on VM, reference 75 kg.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Zuo 2024 Figure 2 legend: reference 75 kg (pooled median). Chudasama 2026 Table S1 does not print the MMAE reference; 75 kg is used, matching the Zuo 2024 reference and the EV-302 median (75.0 kg; Chudasama 2026 Table 1, overall median 75.9 kg). Dose is 1.25 mg/kg; any 125 mg cap is applied to the dose, not inside the model.",
      source_name = "WT"
    ),
    AGE = list(
      description = "Age at baseline. Power covariate on ADC clearance CLA; reference 68 years.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Zuo 2024 Table 1 and Figure 2 legend (reference 68 years).",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male. Proportional-change covariate on ADC CLA, V1 and V3.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Zuo 2024 Table 1 'Sex (female)' effects, entered as (1 + theta * SEXF); reference population male (Figure 2 legend). Sex is not a covariate of the revised MMAE model (Chudasama 2026 Table S1).",
      source_name = "SEX"
    ),
    ALB = list(
      description = "Baseline serum albumin. ADC: power covariate on CLA, reference 39 g/L (Zuo 2024). MMAE: power covariate on CLM and VM, reference 40 g/L (Chudasama 2026 Table S1).",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Zuo 2024 Figure 2 legend prints the ADC reference as '39 g/mL', a unit typo for g/L. Chudasama 2026 Table S1 does not print the MMAE reference; 40 g/L is the median albumin of the EV-103/EV-302 analysis population (Chudasama 2026 Table 1).",
      source_name = "ALB"
    ),
    HGB = list(
      description = "Baseline hemoglobin. Power covariate on ADC V1; reference 112 g/L.",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Zuo 2024 Table 1 and Figure 2 legend (reference 112 g/L).",
      source_name = "HGB"
    ),
    TUMSZ = list(
      description = "Baseline sum of tumour diameters (SOD). Power covariate on ADC clearance CLA; reference 65 mm.",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = "Zuo 2024 Table 1 'SOD ~ CLA' and Figure 2 legend (reference 65 mm).",
      source_name = "SOD"
    ),
    CRCL = list(
      description = "Baseline creatinine clearance, raw mL/min (not BSA-normalised). Power covariate on MMAE clearance CLM; reference 60 mL/min.",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Chudasama 2026 Table S1 'CrCLCLM 0.228'. Neither the estimating equation nor the reference value is printed. The sponsor's renal-function groups (Chudasama 2026 Table 1: normal 11.4%, mild 38.9%, moderate 46.3%, severe 3.1%) are creatinine-clearance bands with the mild/moderate boundary at 60 mL/min, so 60 mL/min is the analysis-population median to within the band resolution; it is used as the reference. Supply Cockcroft-Gault creatinine clearance in mL/min.",
      source_name = "CrCL"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 indicator (1 = PS 1 or higher, 0 = PS 0). Proportional-change covariate on MMAE clearance CLM.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Chudasama 2026 Table S1 'ECOG PS on CLM -0.143' with the key-covariate text 'increased MMAE clearance with ... lower ECOG PS'. The coding is not printed; a negative coefficient on an ECOG >= 1 indicator, (1 + theta * ECOG_GE1), is the reading that gives lower clearance at worse performance status, and the PS 0 versus >= 1 split is the one the Zuo 2024 MMAE model used. ECOG PS 0 / 1 / 2 in 48% / 46% / 6% of the analysis population (Table 1).",
      source_name = "ECOG PS"
    ),
    FORM_ENFORTUMAB_PROCESSA = list(
      description = "1 = enfortumab vedotin drug product made by manufacturing process A, 0 = the other manufacturing process. Proportional-change covariate on ADC CLA.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Zuo 2024 Table 1 'Manufacturer process (A) ~ CLA'. The manufacturing-process effects of the Zuo 2024 MMAE model are not part of the revised MMAE model. Neither paper names the other process or reports which process supplied EV-103 / EV-302.",
      source_name = "Manufacturer process"
    ),
    ASSAY_LAB_INTERTEK = list(
      description = "1 = ADC concentrations quantified by the Intertek analytical laboratory, 0 = the other laboratory. Proportional-change covariate on ADC second peripheral volume V3.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Zuo 2024 Table 1 'Analytic laboratory (Intertek) ~ V3'. A bioanalytical-site effect, not a patient property: simulations of new patients set it to 0.",
      source_name = "Analytic laboratory"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 553L,
    n_studies = 2L,
    age_range = "37-91 years (median 69)",
    weight_range = "30.4-172 kg (median 75.9)",
    sex_female_pct = 23.1,
    race_ethnicity = c(White = 73.6, Not_White = 26.4),
    disease_state = "Locally advanced or metastatic urothelial cancer, first-line enfortumab vedotin plus pembrolizumab",
    dose_range = "Enfortumab vedotin 1.25 mg/kg IV on days 1 and 8 of a 21-day cycle (dose reductions to 1.0 and 0.75 mg/kg allowed), with pembrolizumab 200 mg IV on day 1",
    regions = "North America 39.6%, Europe 30.7%, rest of world 29.7%",
    renal_function = "Normal 11.4%, mild impairment 38.9%, moderate 46.3%, severe 3.1% (Table 1)",
    notes = "EV-103 (NCT03288545; dose escalation / cohort A and cohort K EV + P arm, n = 121) and EV-302 (NCT04223856; EV + P arm, n = 432); exposure-response analysis population, Chudasama 2026 Table 1. Baseline albumin median 40 g/L, hemoglobin 122 g/L, tumour size 51.2 mm; ECOG PS 0 / 1 / 2 in 48% / 46% / 6%. The MMAE model was fitted to EV-103 / EV-302 PK data (Table S1); the ADC model (Zuo 2024) was fitted to 748 patients from five 2L+ monotherapy studies and externally validated on EV-103 / EV-302."
  )

  paper_specific_parameters <- c("form_time_max", "lform_t50")

  ini({
    # ADC (enfortumab vedotin): Zuo 2024 Table 1, final model, adopted
    # unchanged by Chudasama 2026 (Table S1, EV ADC row). Clearances L/h,
    # volumes L.
    lcl <- log(0.110); label("ADC clearance CLA (L/h)") # Zuo 2024 Table 1 final: CLA = 0.110 L/h
    lvc <- log(3.63); label("ADC central volume V1 (L)") # Zuo 2024 Table 1 final: V1 = 3.63 L
    lq <- log(0.00446); label("ADC intercompartmental clearance to the first peripheral compartment Q2 (L/h)") # Zuo 2024 Table 1 final: Q2 = 0.00446 L/h
    lvp <- log(5.79); label("ADC first peripheral volume V2 (L)") # Zuo 2024 Table 1 final: V2 = 5.79 L
    lq2 <- log(0.0397); label("ADC intercompartmental clearance to the second peripheral compartment Q3 (L/h)") # Zuo 2024 Table 1 final: Q3 = 0.0397 L/h
    lvp2 <- log(3.42); label("ADC second peripheral volume V3 (L)") # Zuo 2024 Table 1 final: V3 = 3.42 L

    cov_wt_cl <- 0.572; label("Power exponent of body weight on CLA, Q2 and Q3 (unitless)") # Zuo 2024 Table 1 final: Weight ~ CLA, Q2, Q3 = 0.572
    cov_wt_vc <- 0.607; label("Power exponent of body weight on V1, V2 and V3 (unitless)") # Zuo 2024 Table 1 final: Weight ~ V1, V2, V3 = 0.607
    cov_age_cl <- -0.325; label("Power exponent of age on CLA (unitless)") # Zuo 2024 Table 1 final: Age ~ CLA = -0.325
    cov_alb_cl <- -0.507; label("Power exponent of albumin on CLA (unitless)") # Zuo 2024 Table 1 final: Albumin ~ CLA = -0.507
    cov_form_processa_cl <- -0.110; label("Proportional change in CLA for manufacturing process A (unitless)") # Zuo 2024 Table 1 final: Manufacturer process (A) ~ CLA = -0.110
    cov_sexf_cl <- -0.138; label("Proportional change in CLA for female sex (unitless)") # Zuo 2024 Table 1 final: Sex (female) ~ CLA = -0.138
    cov_tumsz_cl <- 0.0555; label("Power exponent of baseline tumour SOD on CLA (unitless)") # Zuo 2024 Table 1 final: SOD ~ CLA = 0.0555
    cov_hgb_vc <- -0.380; label("Power exponent of hemoglobin on V1 (unitless)") # Zuo 2024 Table 1 final: Hemoglobin ~ V1 = -0.380
    cov_sexf_vc <- -0.148; label("Proportional change in V1 for female sex (unitless)") # Zuo 2024 Table 1 final: Sex (female) ~ V1 = -0.148
    cov_assay_intertek_vp2 <- -0.355; label("Proportional change in V3 for the Intertek analytical laboratory (unitless)") # Zuo 2024 Table 1 final: Analytic laboratory (Intertek) ~ V3 = -0.355
    cov_sexf_vp2 <- -0.139; label("Proportional change in V3 for female sex (unitless)") # Zuo 2024 Table 1 final: Sex (female) ~ V3 = -0.139

    # Unconjugated MMAE: Chudasama 2026 Supplementary Table S1, final model
    # (run52.lst; credited to Zhang et al 2026, unpublished data).
    lcl_mmae <- log(2.24); label("MMAE clearance CLM (L/h)") # Table S1: CLM 2.24 L/hr
    lvc_mmae <- log(96.9); label("MMAE central volume VM (L)") # Table S1: VM 96.9 L
    lq_mmae <- log(6.78); label("MMAE intercompartmental clearance QM (L/h)") # Table S1: QM 6.78 L/hr
    lvp_mmae <- log(44.1); label("MMAE peripheral volume VMP (L)") # Table S1: VMP 44.1 L
    mdar <- fixed(3.8); label("Drug-to-antibody ratio at the time of dosing DAR0 (unitless)") # Table S1: DAR0 3.8 (fixed); Zuo 2024 Figure S1: DAR(t) = 3.8 * exp(-BETA * TAD)
    lkdecay_dar <- log(0.000432); label("Decline rate of the time-varying drug-to-antibody ratio BETA (1/h)") # Table S1: BETA 0.000432 (1/h)
    form_time_max <- -0.6; label("Asymptotic change in log MMAE formation rate TMAX (unitless)") # Table S1: TMAX -0.6
    lform_t50 <- log(309); label("Time since first dose to half of the maximal formation decline TC50 (h)") # Table S1: TC50 309 hr

    # Molecular weights convert ADC mass into MMAE mass; printed in neither
    # Chudasama 2026 nor Zuo 2024.
    mw <- fixed(146664.1); label("Enfortumab vedotin molecular weight (Da)") # Choules 2024 Table 1: 146,664.1 Da
    mw_mmae <- fixed(717.98); label("MMAE molecular weight (Da)") # Choules 2024 Table 2: 717.98 Da

    cov_wt_cl_mmae <- 0.369; label("Power exponent of body weight on CLM (unitless)") # Table S1: WTCLM 0.369
    cov_crcl_cl_mmae <- 0.228; label("Power exponent of creatinine clearance on CLM (unitless)") # Table S1: CrCLCLM 0.228
    cov_alb_cl_mmae <- 1.16; label("Power exponent of albumin on CLM (unitless)") # Table S1: ALBCLM 1.16
    cov_ecog_cl_mmae <- -0.143; label("Proportional change in CLM for ECOG PS >= 1 (unitless)") # Table S1: ECOG PS on CLM -0.143
    cov_alb_vc_mmae <- 0.861; label("Power exponent of albumin on VM (unitless)") # Table S1: ALBVM 0.861
    cov_wt_vc_mmae <- fixed(1); label("Exponent of body weight on VM (unitless)") # Table S1: WTVM 1 (fixed)

    # ADC IIV: Zuo 2024 Table 1 reports CV%; omega^2 = log(1 + CV^2).
    etalcl ~ 0.040383 # Zuo 2024 Table 1 final: omega CLA 20.3 CV%
    etalvc ~ 0.044370 # Zuo 2024 Table 1 final: omega V1 21.3 CV%
    etalvp2 ~ 0.130919 # Zuo 2024 Table 1 final: omega V3 37.4 CV%
    # MMAE IIV: Chudasama 2026 Table S1 reports omega^2 directly.
    etalcl_mmae ~ 0.205 # Table S1: omega^2 CLM 0.205
    etalvc_mmae ~ 0.572 # Table S1: omega^2 VM 0.572
    etaform_time_max ~ 0.442 # Table S1: omega^2 TMAX 0.442 (additive eta on the signed TMAX)

    propSd <- 0.204; label("Proportional residual error on ADC concentration (fraction)") # Zuo 2024 Table 1 final: proportional error 20.4 CV%
    addSd <- 0.0459; label("Additive residual error on ADC concentration (ug/mL)") # Zuo 2024 Table 1 final: additive error 0.0459 ug/mL
    propSd_mmae <- 0.313; label("Proportional residual error on MMAE concentration (fraction)") # Table S1: proportional 0.313 (header says sigma^2; read as SD, see article)
    addSd_mmae <- 0.00907; label("Additive residual error on MMAE concentration (ng/mL)") # Table S1: additive 0.00907 (header says sigma^2; read as SD, see article)
  })

  model({
    # ADC covariates centred on the Zuo 2024 reference population (Figure 2
    # legend); categoric effects are proportional changes (1 + theta * x).
    cov_cl <- (WT / 75)^cov_wt_cl * (AGE / 68)^cov_age_cl * (ALB / 39)^cov_alb_cl *
      (1 + cov_form_processa_cl * FORM_ENFORTUMAB_PROCESSA) *
      (1 + cov_sexf_cl * SEXF) * (TUMSZ / 65)^cov_tumsz_cl
    cov_q <- (WT / 75)^cov_wt_cl
    cov_vc <- (WT / 75)^cov_wt_vc * (HGB / 112)^cov_hgb_vc * (1 + cov_sexf_vc * SEXF)
    cov_vp <- (WT / 75)^cov_wt_vc
    cov_vp2 <- (WT / 75)^cov_wt_vc * (1 + cov_assay_intertek_vp2 * ASSAY_LAB_INTERTEK) *
      (1 + cov_sexf_vp2 * SEXF)

    # MMAE covariates (Table S1). Power models on continuous covariates;
    # references (75 kg, 60 mL/min, 40 g/L) are not printed, see covariateData.
    cov_cl_mmae <- (WT / 75)^cov_wt_cl_mmae * (CRCL / 60)^cov_crcl_cl_mmae *
      (ALB / 40)^cov_alb_cl_mmae * (1 + cov_ecog_cl_mmae * ECOG_GE1)
    cov_vc_mmae <- (WT / 75)^cov_wt_vc_mmae * (ALB / 40)^cov_alb_vc_mmae

    cl <- exp(lcl + etalcl) * cov_cl
    vc <- exp(lvc + etalvc) * cov_vc
    q <- exp(lq) * cov_q
    vp <- exp(lvp) * cov_vp
    q2 <- exp(lq2) * cov_q
    vp2 <- exp(lvp2 + etalvp2) * cov_vp2

    cl_mmae <- exp(lcl_mmae + etalcl_mmae) * cov_cl_mmae
    vc_mmae <- exp(lvc_mmae + etalvc_mmae) * cov_vc_mmae
    q_mmae <- exp(lq_mmae)
    vp_mmae <- exp(lvp_mmae)
    kdecay_dar <- exp(lkdecay_dar)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2
    kel_mmae <- cl_mmae / vc_mmae
    k12_mmae <- q_mmae / vc_mmae
    k21_mmae <- q_mmae / vp_mmae

    # Zuo 2024 Figure S1: DAR(t) = 3.8 * exp(-BETA * TAD), TAD = time after
    # the previous dose, so the ratio resets at every dose. MMAE enters at
    # DAR * CLA / V1 * ADC amount (molar), converted from mg of ADC to mg of
    # MMAE with the molecular weights.
    tad_dar <- tad(central)
    if (is.na(tad_dar)) {
      tad_dar <- 0
    }
    dar <- mdar * exp(-kdecay_dar * tad_dar)

    # Table S1: EMPIR(t) = TMAX * t / (TC50 + t) applied to the formation
    # rate, with t the time since the first dose. Entered as exp(EMPIR),
    # TMAX carrying an additive eta (the EMPIR / TMAX / TC50 idiom of
    # Almquist_2022_anifrolumab), so the formation rate stays positive.
    form_time_max_i <- form_time_max + etaform_time_max
    form_t50 <- exp(lform_t50)
    empir <- form_time_max_i * t / (form_t50 + t)
    form_mmae <- dar * kel * central * mw_mmae / mw * exp(empir)

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2
    d/dt(central_mmae) <- form_mmae - kel_mmae * central_mmae -
      k12_mmae * central_mmae + k21_mmae * peripheral1_mmae
    d/dt(peripheral1_mmae) <- k12_mmae * central_mmae - k21_mmae * peripheral1_mmae

    Cc <- central / vc
    Cc_mmae <- 1000 * central_mmae / vc_mmae

    Cc ~ add(addSd) + prop(propSd)
    Cc_mmae ~ add(addSd_mmae) + prop(propSd_mmae)
  })
}
