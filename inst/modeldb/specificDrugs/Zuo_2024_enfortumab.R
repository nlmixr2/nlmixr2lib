Zuo_2024_enfortumab <- function() {
  description <- paste(
    "Population pharmacokinetic model of enfortumab vedotin (conjugated",
    "antibody-drug conjugate, ADC) and its released payload, unconjugated",
    "monomethyl auristatin E (MMAE), in adults with locally advanced or",
    "metastatic urothelial carcinoma and other solid tumours (Zuo 2024; 748",
    "patients pooled from AGS-22M6E-11-1, EV-101, EV-102, EV-201 and",
    "EV-301; 0.50-1.25 mg/kg IV on days 1, 8 and 15 of a 28-day cycle or",
    "every 3 weeks). The ADC is a linear three-compartment model with",
    "first-order (proteolytic) clearance CLA. Free MMAE is a two-compartment",
    "model with first-order elimination whose input is the ADC elimination",
    "flux CLA/V1 * ADC amount times a time-varying drug-to-antibody ratio",
    "DAR(t) = 3.8 * exp(-BETA * TAD), converted from ADC mass to MMAE mass",
    "with the two molecular weights. Covariates: body weight, age, albumin,",
    "sex, baseline tumour sum of diameters, hemoglobin, manufacturing process",
    "and analytical laboratory on the ADC; body weight (fixed allometry),",
    "albumin, hemoglobin, bilirubin, ECOG performance status 0, sex,",
    "tumour sum of diameters and manufacturing process on MMAE. The authors",
    "fitted the two analytes sequentially and integrated them into this",
    "combined model for simulation."
  )
  reference <- paste(
    "Zuo P, Bonate P, Garg A, Matsangou M, Tang M. Population",
    "Pharmacokinetic Modeling and Exposure-Response Analysis for the",
    "Antibody-Drug Conjugate Enfortumab Vedotin in Locally Advanced or",
    "Metastatic Urothelial Carcinoma. Clin Pharmacol Ther.",
    "2024;116(5):1278-1288. doi:10.1002/cpt.3383. PMID 39039635.",
    "Parameter values from Tables 1 and 2; model structure and the DAR(t)",
    "equation from Supplementary Figure S1; covariate reference values from",
    "the Figure 2 legend. The ADC and MMAE molecular weights are not printed",
    "in Zuo 2024 and are taken from Choules MP et al. J Pharmacokinet",
    "Pharmacodyn. 2024;51(5):417-428. doi:10.1007/s10928-023-09877-5",
    "(Tables 1 and 2), a paper by the same sponsor and authors."
  )
  vignette <- "Zuo_2024_enfortumab"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/mL"
  )

  # Cc (ADC) is in ug/mL == mg/L, the unit of Zuo 2024 Table 1. Cc_mmae is
  # reported in ng/mL, the unit of Zuo 2024 Table 2 and Figures 1 to 3:
  # central_mmae is in mg of MMAE, so 1000 * central_mmae / vc_mmae is ng/mL.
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
      description = "Baseline body weight. Power covariate on ADC CLA, Q2, Q3 (one shared exponent) and V1, V2, V3 (a second shared exponent), and fixed allometry on MMAE (0.75 on CLM and QM, 1 on VM and VMP); reference 75 kg.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Zuo 2024 Methods: continuous covariates were standardized to their median. Reference 75 kg is the median body weight (Results, Table S4; Figure 2 legend). The clinical dose is 1.25 mg/kg capped at 125 mg (body weight > 100 kg); the cap is applied to the dose, not inside the model.",
      source_name = "WT"
    ),
    AGE = list(
      description = "Age at baseline. Power covariate on ADC clearance CLA; reference 68 years.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Reference 68 years is the median age (Table S4; Figure 2 legend).",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male. Proportional-change covariate on ADC CLA, V1 and V3 and on MMAE VMP.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Zuo 2024 Tables 1 and 2 'Sex (female)' effects; the Figure 2 reference population is male. Categoric covariates enter as a proportional change, (1 + theta * SEXF): Results text 'enfortumab vedotin clearance (14%) ... lower for female patients' for theta = -0.138 and 'peripheral volume ... 56% higher among female patients' for theta = 0.563. 27% of the analysis population was female (Table S4).",
      source_name = "SEX"
    ),
    ALB = list(
      description = "Baseline serum albumin. Power covariate on ADC CLA and on MMAE CLM, VM and VMP; reference 39 g/L.",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Zuo 2024 Figure 2 legend prints the reference as '39 g/mL', a unit typo for g/L; the Figure 2 axis labels read 'Albumin 30 g/L (5th percentile)' and 'Albumin 44 g/L'.",
      source_name = "ALB"
    ),
    HGB = list(
      description = "Baseline hemoglobin. Power covariate on ADC V1 and on MMAE CLM and VMP; reference 112 g/L.",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Reference 112 g/L from the Zuo 2024 Figure 2 legend; 5th and 99th percentiles 89 and 139 g/L (Figure 2 axis labels).",
      source_name = "HGB"
    ),
    TBILI = list(
      description = "Baseline total bilirubin. Power covariate on MMAE clearance CLM; reference 0.4 mg/dL.",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Zuo 2024 reports bilirubin in mg/dL (Figure 2 legend reference 0.4 mg/dL). The canonical column is in umol/L; model() converts with TBILI / 17.1 before applying the mg/dL reference, so the published exponent is unchanged.",
      source_name = "BILI"
    ),
    TUMSZ = list(
      description = "Baseline sum of tumour diameters (SOD). Power covariate on ADC CLA and on MMAE VM; reference 65 mm.",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = "Zuo 2024 'SOD, baseline sum of diameters for tumor in different organs'. Reference 65 mm from the Figure 2 legend; 5th and 99th percentiles 16 and 178 mm (Figure 2 axis labels).",
      source_name = "SOD"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 indicator (1 = PS 1 or higher, 0 = PS 0). The paper's effects are on ECOG PS 0, entered as (1 + theta * (1 - ECOG_GE1)).",
      units = "(binary)",
      type = "binary",
      reference_category = 1,
      notes = "Zuo 2024 Table 2 'ECOG PS 0 ~ CLM' and 'ECOG PS 0 ~ VMP'; the Figure 2 reference population is 'an ECOG PS of >= 1' and the Results text says 'Patients with an ECOG PS of 0 had 22% higher clearance and 32% higher volume of distribution in the peripheral compartment vs. patients with an ECOG PS of 1 or higher'. The canonical indicator is the complement of the paper's PS-0 flag, so model() uses (1 - ECOG_GE1) and the published coefficients keep their sign. PS 0 / 1 / 2 in 37% / 62% / 1% of patients (Table S4).",
      source_name = "ECOG PS"
    ),
    FORM_ENFORTUMAB_PROCESSA = list(
      description = "1 = enfortumab vedotin drug product made by manufacturing process A, 0 = the other manufacturing process. Proportional-change covariate on ADC CLA and on MMAE CLM, VM and VMP.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Zuo 2024 Tables 1 and 2 'Manufacturer process (A)'. The Figure 2 forest plot shows process A as the alternative to the reference, so 0 (the other process) simulates the reference material. Zuo 2024 does not name the other process.",
      source_name = "Manufacturer process"
    ),
    ASSAY_LAB_INTERTEK = list(
      description = "1 = enfortumab vedotin concentrations quantified by the Intertek analytical laboratory, 0 = the other laboratory. Proportional-change covariate on ADC second peripheral volume V3.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Zuo 2024 Table 1 'Analytic laboratory (Intertek) ~ V3'. A bioanalytical-site effect, not a patient property: simulations of new patients set it to 0. The lab effect was introduced in the base model (Table S2, run 20h).",
      source_name = "Analytic laboratory"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 748L,
    n_studies = 5L,
    age_range = "24-90 years (median 68)",
    weight_range = "37-158 kg (median 75)",
    sex_female_pct = 27,
    race_ethnicity = c(White = 69, Asian = 21, Black = 1, Other_or_unknown = 9),
    disease_state = "Locally advanced or metastatic urothelial carcinoma (93%) and other Nectin-4-expressing solid tumours (7%)",
    dose_range = "Enfortumab vedotin 0.50-1.25 mg/kg IV (30-minute infusion) on days 1, 8 and 15 of a 28-day cycle (739 patients; 679 at 1.25 mg/kg) or 0.6-1.2 mg/kg every 3 weeks (9 patients)",
    regions = "Global (North America, Europe, Asia including Japan)",
    renal_function = "Normal 17%, mild impairment 36%, moderate 42%, severe 3% (Table S4)",
    hepatic_function = "Normal 89%, mild impairment 9%, moderate < 1% (Table S4)",
    notes = "Pooled AGS-22M6E-11-1 (NCT01409135), EV-101 (NCT02091999), EV-102 (NCT03070990), EV-201 (NCT03219333) and EV-301 (NCT03474107; enfortumab vedotin arm only) (Table S1). 10,355 ADC and 10,779 MMAE concentrations. ECOG PS 0 / 1 / 2 in 37% / 62% / 1%; liver metastases 32% (Table S4)."
  )

  ini({
    # ADC (enfortumab vedotin), Zuo 2024 Table 1, final model. Clearances in
    # L/h, volumes in L.
    lcl <- log(0.110); label("ADC clearance CLA (L/h)") # Table 1 final: CLA = 0.110 L/h (RSE 1.3%)
    lvc <- log(3.63); label("ADC central volume V1 (L)") # Table 1 final: V1 = 3.63 L (RSE 1.1%)
    lq <- log(0.00446); label("ADC intercompartmental clearance to the first peripheral compartment Q2 (L/h)") # Table 1 final: Q2 = 0.00446 L/h (RSE 7.0%)
    lvp <- log(5.79); label("ADC first peripheral volume V2 (L)") # Table 1 final: V2 = 5.79 L (RSE 12%)
    lq2 <- log(0.0397); label("ADC intercompartmental clearance to the second peripheral compartment Q3 (L/h)") # Table 1 final: Q3 = 0.0397 L/h (RSE 2.6%)
    lvp2 <- log(3.42); label("ADC second peripheral volume V3 (L)") # Table 1 final: V3 = 3.42 L (RSE 2.9%)

    cov_wt_cl <- 0.572; label("Power exponent of body weight on CLA, Q2 and Q3 (unitless)") # Table 1 final: Weight ~ CLA, Q2, Q3 = 0.572 (RSE 9.0%)
    cov_wt_vc <- 0.607; label("Power exponent of body weight on V1, V2 and V3 (unitless)") # Table 1 final: Weight ~ V1, V2, V3 = 0.607 (RSE 8.0%)
    cov_age_cl <- -0.325; label("Power exponent of age on CLA (unitless)") # Table 1 final: Age ~ CLA = -0.325 (RSE 17%)
    cov_alb_cl <- -0.507; label("Power exponent of albumin on CLA (unitless)") # Table 1 final: Albumin ~ CLA = -0.507 (RSE 16%)
    cov_form_processa_cl <- -0.110; label("Proportional change in CLA for manufacturing process A (unitless)") # Table 1 final: Manufacturer process (A) ~ CLA = -0.110 (RSE 14%)
    cov_sexf_cl <- -0.138; label("Proportional change in CLA for female sex (unitless)") # Table 1 final: Sex (female) ~ CLA = -0.138 (RSE 14%)
    cov_tumsz_cl <- 0.0555; label("Power exponent of baseline tumour SOD on CLA (unitless)") # Table 1 final: SOD ~ CLA = 0.0555 (RSE 22%)
    cov_hgb_vc <- -0.380; label("Power exponent of hemoglobin on V1 (unitless)") # Table 1 final: Hemoglobin ~ V1 = -0.380 (RSE 17%)
    cov_sexf_vc <- -0.148; label("Proportional change in V1 for female sex (unitless)") # Table 1 final: Sex (female) ~ V1 = -0.148 (RSE 14%)
    cov_assay_intertek_vp2 <- -0.355; label("Proportional change in V3 for the Intertek analytical laboratory (unitless)") # Table 1 final: Analytic laboratory (Intertek) ~ V3 = -0.355 (RSE 7.8%)
    cov_sexf_vp2 <- -0.139; label("Proportional change in V3 for female sex (unitless)") # Table 1 final: Sex (female) ~ V3 = -0.139 (RSE 28%)

    # Free MMAE, Zuo 2024 Table 2, final model.
    lcl_mmae <- log(2.1); label("MMAE clearance CLM (L/h)") # Table 2 final: CLM = 2.1 L/h (RSE 3.2%)
    lvc_mmae <- log(125); label("MMAE central volume VM (L)") # Table 2 final: VM = 125 L (RSE 3.4%)
    lq_mmae <- log(14.5); label("MMAE intercompartmental clearance QM (L/h)") # Table 2 final: QM = 14.5 L/h (RSE 0.9%)
    lvp_mmae <- log(58.5); label("MMAE peripheral volume VMP (L)") # Table 2 final: VMP = 58.5 L (RSE 4.3%)
    mdar <- fixed(3.8); label("Drug-to-antibody ratio at the time of dosing DAR0 (unitless)") # Table 2: DAR0 = 3.8 fixed; Figure S1: DAR(t) = 3.8 * exp(-BETA * TAD)
    lkdecay_dar <- log(0.00115); label("Decline rate of the time-varying drug-to-antibody ratio BETA (1/h)") # Table 2 final: BETA = 0.00115 1/h (RSE 6.7%)

    # Molecular weights convert the ADC mass eliminated into MMAE mass. Not
    # printed in Zuo 2024; values from Choules 2024 (same sponsor and
    # authors), see the reference field and the vignette.
    mw <- fixed(146664.1); label("Enfortumab vedotin molecular weight (Da)") # Choules 2024 Table 1: 146,664.1 Da (not in Zuo 2024)
    mw_mmae <- fixed(717.98); label("MMAE molecular weight (Da)") # Choules 2024 Table 2: 717.98 Da (not in Zuo 2024)

    cov_wt_cl_mmae <- fixed(0.75); label("Allometric exponent of body weight on CLM and QM (unitless)") # Table 2: Weight ~ CLM, QM = 0.75 fixed
    cov_wt_vc_mmae <- fixed(1); label("Allometric exponent of body weight on VM and VMP (unitless)") # Table 2: Weight ~ VM, VMP = 1 fixed
    cov_alb_cl_mmae <- 1.42; label("Power exponent of albumin on CLM (unitless)") # Table 2 final: Albumin ~ CLM = 1.42 (RSE 13%)
    cov_ecog0_cl_mmae <- 0.218; label("Proportional change in CLM for ECOG PS 0 (unitless)") # Table 2 final: ECOG PS 0 ~ CLM = 0.218 (RSE 20%)
    cov_hgb_cl_mmae <- 1.14; label("Power exponent of hemoglobin on CLM (unitless)") # Table 2 final: Hemoglobin ~ CLM = 1.14 (RSE 14%)
    cov_form_processa_cl_mmae <- 0.231; label("Proportional change in CLM for manufacturing process A (unitless)") # Table 2 final: Manufacturer process (A) ~ CLM = 0.231 (RSE 20%)
    cov_tbili_cl_mmae <- -0.233; label("Power exponent of total bilirubin on CLM (unitless)") # Table 2 final: Bilirubin ~ CLM = -0.233 (RSE 17%)
    cov_alb_vc_mmae <- 1.26; label("Power exponent of albumin on VM (unitless)") # Table 2 final: Albumin ~ VM = 1.26 (RSE 17%)
    cov_form_processa_vc_mmae <- -0.255; label("Proportional change in VM for manufacturing process A (unitless)") # Table 2 final: Manufacturer process (A) ~ VM = -0.255 (RSE 14%)
    cov_tumsz_vc_mmae <- -0.161; label("Power exponent of baseline tumour SOD on VM (unitless)") # Table 2 final: SOD ~ VM = -0.161 (RSE 22%)
    cov_alb_vp_mmae <- 1.38; label("Power exponent of albumin on VMP (unitless)") # Table 2 final: Albumin ~ VMP = 1.38 (RSE 24%)
    cov_ecog0_vp_mmae <- 0.321; label("Proportional change in VMP for ECOG PS 0 (unitless)") # Table 2 final: ECOG PS 0 ~ VMP = 0.321 (RSE 26%)
    cov_hgb_vp_mmae <- 1.61; label("Power exponent of hemoglobin on VMP (unitless)") # Table 2 final: Hemoglobin ~ VMP = 1.61 (RSE 19%)
    cov_form_processa_vp_mmae <- 1.04; label("Proportional change in VMP for manufacturing process A (unitless)") # Table 2 final: Manufacturer process (A) ~ VMP = 1.04 (RSE 10%)
    cov_sexf_vp_mmae <- 0.563; label("Proportional change in VMP for female sex (unitless)") # Table 2 final: Sex (female) ~ VMP = 0.563 (RSE 15%)

    # IIV is reported as CV%; omega^2 = log(1 + CV^2). No covariances are
    # reported.
    etalcl ~ 0.040383 # Table 1 final: omega CLA 20.3 CV% (shrinkage 6.5%)
    etalvc ~ 0.044370 # Table 1 final: omega V1 21.3 CV% (shrinkage 12%)
    etalvp2 ~ 0.130919 # Table 1 final: omega V3 37.4 CV% (shrinkage 19%)
    etalcl_mmae ~ 0.172571 # Table 2 final: omega CLM 43.4 CV% (shrinkage 5.0%)
    etalvc_mmae ~ 0.264285 # Table 2 final: omega VM 55.0 CV% (shrinkage 10%)
    etalvp_mmae ~ 0.332453 # Table 2 final: omega VMP 62.8 CV% (shrinkage 31%)

    propSd <- 0.204; label("Proportional residual error on ADC concentration (fraction)") # Table 1 final: proportional error 20.4 CV% (RSE 2.3%)
    addSd <- 0.0459; label("Additive residual error on ADC concentration (ug/mL)") # Table 1 final: additive error 0.0459 ug/mL (RSE 9.1%)
    propSd_mmae <- 0.322; label("Proportional residual error on free MMAE concentration (fraction)") # Table 2 final: proportional error 32.2 CV% (RSE 1.8%)
  })

  model({
    # Covariates are centred on the analysis-population medians (Figure 2
    # legend). Categoric effects are proportional changes (1 + theta * x).
    tbili_mgdl <- TBILI / 17.1 # SI umol/L -> mg/dL, the unit of the published reference
    ecog0 <- 1 - ECOG_GE1

    cov_cl <- (WT / 75)^cov_wt_cl * (AGE / 68)^cov_age_cl * (ALB / 39)^cov_alb_cl *
      (1 + cov_form_processa_cl * FORM_ENFORTUMAB_PROCESSA) *
      (1 + cov_sexf_cl * SEXF) * (TUMSZ / 65)^cov_tumsz_cl
    cov_q <- (WT / 75)^cov_wt_cl
    cov_vc <- (WT / 75)^cov_wt_vc * (HGB / 112)^cov_hgb_vc * (1 + cov_sexf_vc * SEXF)
    cov_vp <- (WT / 75)^cov_wt_vc
    cov_vp2 <- (WT / 75)^cov_wt_vc * (1 + cov_assay_intertek_vp2 * ASSAY_LAB_INTERTEK) *
      (1 + cov_sexf_vp2 * SEXF)

    cov_cl_mmae <- (WT / 75)^cov_wt_cl_mmae * (ALB / 39)^cov_alb_cl_mmae *
      (1 + cov_ecog0_cl_mmae * ecog0) * (HGB / 112)^cov_hgb_cl_mmae *
      (1 + cov_form_processa_cl_mmae * FORM_ENFORTUMAB_PROCESSA) *
      (tbili_mgdl / 0.4)^cov_tbili_cl_mmae
    cov_q_mmae <- (WT / 75)^cov_wt_cl_mmae
    cov_vc_mmae <- (WT / 75)^cov_wt_vc_mmae * (ALB / 39)^cov_alb_vc_mmae *
      (1 + cov_form_processa_vc_mmae * FORM_ENFORTUMAB_PROCESSA) *
      (TUMSZ / 65)^cov_tumsz_vc_mmae
    cov_vp_mmae <- (WT / 75)^cov_wt_vc_mmae * (ALB / 39)^cov_alb_vp_mmae *
      (1 + cov_ecog0_vp_mmae * ecog0) * (HGB / 112)^cov_hgb_vp_mmae *
      (1 + cov_form_processa_vp_mmae * FORM_ENFORTUMAB_PROCESSA) *
      (1 + cov_sexf_vp_mmae * SEXF)

    cl <- exp(lcl + etalcl) * cov_cl
    vc <- exp(lvc + etalvc) * cov_vc
    q <- exp(lq) * cov_q
    vp <- exp(lvp) * cov_vp
    q2 <- exp(lq2) * cov_q
    vp2 <- exp(lvp2 + etalvp2) * cov_vp2

    cl_mmae <- exp(lcl_mmae + etalcl_mmae) * cov_cl_mmae
    vc_mmae <- exp(lvc_mmae + etalvc_mmae) * cov_vc_mmae
    q_mmae <- exp(lq_mmae) * cov_q_mmae
    vp_mmae <- exp(lvp_mmae + etalvp_mmae) * cov_vp_mmae
    kdecay_dar <- exp(lkdecay_dar)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2
    kel_mmae <- cl_mmae / vc_mmae
    k12_mmae <- q_mmae / vc_mmae
    k21_mmae <- q_mmae / vp_mmae

    # Supplementary Figure S1: DAR(t) = 3.8 * exp(-BETA * TAD), TAD = time
    # after the previous enfortumab vedotin dose, so the ratio resets at
    # every dose. MMAE enters at DAR * CLA / V1 * ADC amount (molar), here
    # converted from mg of ADC to mg of MMAE with the molecular weights.
    tad_dar <- tad(central)
    if (is.na(tad_dar)) {
      tad_dar <- 0
    }
    dar <- mdar * exp(-kdecay_dar * tad_dar)
    form_mmae <- dar * kel * central * mw_mmae / mw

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
    Cc_mmae ~ prop(propSd_mmae)
  })
}
