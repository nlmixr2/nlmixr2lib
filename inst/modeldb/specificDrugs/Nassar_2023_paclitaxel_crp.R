Nassar_2023_paclitaxel_crp <- function() {
  description <- paste(
    "Coupled tumor dynamics - C-reactive protein (CRP) turnover model for",
    "paclitaxel/platinum-treated advanced non-small-cell lung cancer",
    "(CEPAC-TDM phase III biomarker substudy, 257 patients). Tumor size",
    "follows the paclitaxel AUCcycle-driven linear-growth / first-order-decay",
    "model of Ojara 2023 with an exponentially declining drug effect; CRP",
    "follows a turnover model whose zero-order production is a basal rate",
    "plus kin * slope * TS(t) / TS(0), with kin depending on baseline IL-6,",
    "disease stage and smoking status, and a fixed first-order loss (CRP",
    "half-life 19 h). CRP starts at steady state. AUC_PTX must be supplied",
    "as a time-varying step covariate (0 once treatment has ended) and t = 0",
    "must be the first paclitaxel dose."
  )
  reference <- paste(
    "Nassar YM, Ojara FW, Perez-Pitarch A, Geiger K, Huisinga W, Hartung N,",
    "Michelet R, Holdenrieder S, Joerger M, Kloft C. C-Reactive Protein as an",
    "Early Predictor of Efficacy in Advanced Non-Small-Cell Lung Cancer",
    "Patients: A Tumor Dynamics-Biomarker Modeling Framework. Cancers (Basel).",
    "2023;15(22):5429. doi:10.3390/cancers15225429"
  )
  vignette <- "Nassar_2023_paclitaxel_crp_nsclc"
  units <- list(
    time = "h",
    dosing = "none (paclitaxel exposure enters as the AUC_PTX covariate)",
    concentration = "mg/L (CRP); tumor size in mm"
  )

  covariateData <- list(
    TUMSZ = list(
      description = "Observed baseline tumor size: sum of the longest diameters of up to five RECIST 1.1 target lesions at baseline. Sets the initial condition of the tumor_size state and is the denominator of the tumor-size ratio TS(t) / TS(0) that drives CRP production.",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = "Per-subject, time-fixed. The paper reports tumor size in cm (median 8.25 cm, 5th / 95th percentiles 2.20 / 17.8 cm, Results); multiply by 10 to obtain mm. The model uses only the ratio TS(t) / TS(0), so the unit cancels in the CRP equation; it matters only for the tumor_size state. In the paper the individual baseline came from the tumor size model of Ojara 2023 (with its uncertainty); the observed baseline is used here.",
      source_name = "BLTS"
    ),
    AUC_PTX = list(
      description = "Paclitaxel AUCcycle: area under the total plasma paclitaxel concentration-time curve from the start to the end of a 21-day cycle, from the single paclitaxel dose given on day 1 of that cycle (3-h intravenous infusion). Drives the first-order tumor decay rate kkill * exp(-res * t) * AUC_PTX.",
      units = "umol*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying step covariate: constant within each cycle, updated at each cycle start, and 0 once the last cycle (at most six) has ended. Use last-observation-carried-forward interpolation. As in Ojara 2023, it comes from the individual paclitaxel PK model (PK-guided arm) or from multiple imputation (BSA-guided arm). Ojara 2023 reports a median of 18.4 umol*h/L (range 3.82-33.3) across cycles.",
      source_name = "AUCcycle"
    ),
    IL6 = list(
      description = "Baseline serum interleukin-6 concentration (pre-treatment).",
      units = "pg/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Per-subject, baseline only. Enters CRP production linearly, kin * (1 + 0.315 * (IL6 - 2.57)), centered at the cohort median 2.57 pg/mL (Supplementary Section S1e; 5th / 95th percentiles 0.438 / 14.9 pg/mL, Results). The linear factor stays positive for any IL6 >= 0.",
      source_name = "IL6"
    ),
    TNM_STAGE_IIIB = list(
      description = "Disease stage indicator: 1 = stage IIIB non-small-cell lung cancer, 0 = stage IV.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (stage IV)",
      notes = "Per-subject, baseline. AJCC/UICC TNM stage group; the paper does not state the TNM edition. Fractional-change effect on kin: (1 - 0.392) for stage IIIB. 41 of 258 patients (15.9%) were stage IIIB, 217 (84.1%) stage IV (Table S2).",
      source_name = "disease stage"
    ),
    SMOKE_CURRENT = list(
      description = "Current-smoker indicator: 1 = current smoker at baseline, 0 = former or never smoker.",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = "Paired with SMOKE_NEVER. The paper's reference is the never smoker; former smokers are those with SMOKE_CURRENT = 0 and SMOKE_NEVER = 0, formed inside model() as (1 - SMOKE_CURRENT - SMOKE_NEVER). Current smokers: 98 of 258 (38.0%, Table S2).",
      source_name = "smoking status"
    ),
    SMOKE_NEVER = list(
      description = "Never-smoker indicator: 1 = never smoker at baseline, 0 = former or current smoker.",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = "Paired with SMOKE_CURRENT; the never smoker is the paper's reference category for kin. Never smokers: 28 of 258 (10.9%); former smokers 132 (51.2%) (Table S2).",
      source_name = "smoking status"
    )
  )

  covariatesDataExcluded <- list(
    BMI = list(
      description = "Body mass index.",
      units = "kg/m^2",
      type = "continuous",
      notes = "Tested on kin in the stepwise covariate search (Table S1); not retained."
    ),
    ALT = list(
      description = "Alanine aminotransferase activity.",
      units = "U/L",
      type = "continuous",
      notes = "Tested on kin (Table S1); not retained."
    ),
    AST = list(
      description = "Aspartate aminotransferase activity.",
      units = "U/L",
      type = "continuous",
      notes = "Tested on kin (Table S1); not retained."
    ),
    LMET = list(
      description = "Liver lesions at baseline.",
      units = "(binary)",
      type = "binary",
      notes = "Tested on kin (Table S1); not retained in the CRP model. It is a predictor in the overall survival model Nassar_2023_paclitaxel_os."
    )
  )

  compartmentData <- list(
    tumor_size = list(
      analyte = "tumor (sum of target-lesion diameters)",
      units = "mm",
      specimen = "not applicable",
      verified = TRUE
    ),
    crp = list(
      analyte = "C-reactive protein",
      units = "mg/L",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 257L,
    n_studies = 1L,
    age_range = "41-78 years (median 64.0) (Table S2, 258 patients)",
    weight_range = "42.0-135 kg (median 74.0); BSA 1.34-2.49 m^2 (median 1.86) (Table S2)",
    sex_female_pct = 35.3,
    race_ethnicity = "Not reported.",
    disease_state = "Newly diagnosed advanced non-small-cell lung cancer (stage IIIB 15.9%, IV 84.1%; adenocarcinoma 64.0%, squamous 23.3%; ECOG 0/1/2 52.3/40.7/7.0%), first-line paclitaxel plus carboplatin or cisplatin every 3 weeks for up to six cycles.",
    dose_range = "Paclitaxel 3-h IV infusion q3w: 200 mg/m^2 (BSA-guided arm, 126 of the 258) or PK- and neutropenia-guided doses (PK-guided arm, 132); with carboplatin (target AUC 6 mg*min/mL) or cisplatin (80 mg/m^2).",
    regions = "Switzerland and Germany (CEPAC-TDM, EUDRACT 2010-023688-16).",
    notes = "Biomarker substudy of the 365-patient CEPAC-TDM study: 939 CRP measurements in 257 patients (median 13.4 mg/L, range 0.320-529), on day 1 of cycles 1-3, day 2 of cycles 1-2 and at end of treatment (Table S3). Demographics in Table S2 are for the 258 enrolled patients (one patient with only below-LLOQ CRP was excluded). The tumor size parameters were fixed from Ojara 2023 and entered sequentially (individual estimates with their uncertainty)."
  )

  ini({
    # Tumor size model (Supplementary Section S1a, Equation 1). The population
    # values are those of Ojara 2023 (Table S4 'population parameters'); the
    # coupled CRP fit held them fixed and used individual estimates.
    ltumor_lin_growth <- fixed(log(1.03e-3)); label("Linear net tumor growth rate kgrowth (mm/h)") # Table S4: kgrowth = 1.03e-4 cm/h (RSE 43.2%) = 1.03e-3 mm/h
    lkkill <- fixed(log(2.30e-5)); label("Paclitaxel AUCcycle-driven tumor decay rate constant at t = 0, beta (1/(umol*h/L)/h)") # Table S4: beta = 2.30e-5 (umol/L*h)^-1 h^-1 (RSE 12.8%); Results 2.30e-5
    lkdecay_drug_effect <- fixed(log(8.75e-4)); label("Rate constant of the exponential decline of the drug effect, lambda (1/h)") # Table S4: lambda = 8.75e-4 1/h (RSE 15.4%); Results 0.021 1/day

    # Population IIV of the tumor size parameters. Not estimated in this
    # paper (Table 2 footnote j: '100' CV% fixed is the device that scales each
    # individual estimate by its own uncertainty); carried from the upstream
    # Ojara 2023 model (Ojara_2023_paclitaxel_tgi, Table 1 there).
    etaltumor_lin_growth ~ fixed(1.3689) # Ojara 2023 Table 1 (via Ojara_2023_paclitaxel_tgi): IIV kgrowth CV 117% -> 1.17^2
    etalkkill ~ fixed(0.744769) # Ojara 2023 Table 1 (via Ojara_2023_paclitaxel_tgi): IIV beta CV 86.3% -> 0.863^2
    etalkdecay_drug_effect ~ fixed(0.290521) # Ojara 2023 Table 1 (via Ojara_2023_paclitaxel_tgi): IIV lambda CV 53.9% -> 0.539^2

    # CRP turnover model, coupled tumor dynamics-CRP column of Table 2.
    lkin <- log(0.390); label("CRP production rate constant kin for a never smoker, stage IV, baseline IL-6 2.57 pg/mL ((mg/L)/h)") # Table 2 coupled model: Kin = 0.390 (mg/L)/h (RSE 0.60%)
    lkin_basal <- fixed(log(0.0109)); label("Basal unperturbed CRP production rate constant kin,basal ((mg/L)/h)") # Table 2 coupled model: Kin,basal = 0.0109 fixed (footnote c: CRP LLOQ 0.3 mg/L * kout)
    lkout <- fixed(log(0.0365)); label("CRP first-order degradation rate constant kout (1/h)") # Table 2: Kout = 0.0365 1/h fixed (footnote d; ln2 / 19 h, Section S1c)
    lslope <- log(0.819); label("Slope linking the tumor size ratio TS(t)/TS(0) to CRP production (unitless)") # Table 2 coupled model: Slope = 0.819 (RSE 6.70%)

    cov_il6_kin <- 0.315; label("Linear effect of baseline IL-6 on kin, centered at 2.57 pg/mL (1/(pg/mL))") # Table 2 coupled model: Baseline IL-6 = 0.315 (RSE 8.20%); Section S1e Equation 5
    cov_stage3b_kin <- -0.392; label("Fractional change in kin for disease stage IIIB vs stage IV (unitless)") # Table 2 coupled model: stage IIIB = -0.392 (RSE 26%)
    cov_smokeformer_kin <- 0.645; label("Fractional change in kin for former vs never smokers (unitless)") # Table 2 coupled model: former smokers = 0.645 (RSE 12.1%)
    cov_smokecurrent_kin <- 1.26; label("Fractional change in kin for current vs never smokers (unitless)") # Table 2 coupled model: current smokers = 1.26 (RSE 19%)

    # Table 2 prints IIV as CV%; variance = (CV/100)^2 (the fixed '100' CV%
    # rows are the variance-1 device of the sequential method, which pins this
    # reading for the column; see the vignette).
    etalkin ~ 0.848241 # Table 2 coupled model: IIV Kin 92.1 CV% -> 0.921^2
    etalslope ~ 0.364816 # Table 2 coupled model: IIV Slope 60.4 CV% -> 0.604^2

    expSd <- 0.763; label("Additive residual error on log CRP, log-scale SD (unitless)") # Table 2 coupled model: sigma_exp = 0.763 (RSE 1.70%), footnote i additive on log scale
  })

  model({
    tumor_lin_growth <- exp(ltumor_lin_growth + etaltumor_lin_growth)
    kkill <- exp(lkkill + etalkkill)
    kdecay_drug_effect <- exp(lkdecay_drug_effect + etalkdecay_drug_effect)

    # Supplementary Equation 1: linear growth minus first-order decay; the
    # decay per unit AUCcycle declines exponentially from the first dose.
    tumor_size(0) <- TUMSZ
    d/dt(tumor_size) <- tumor_lin_growth - kkill * exp(-kdecay_drug_effect * t) * AUC_PTX * tumor_size

    # Supplementary Equation 5 without the baseline tumor size term, which the
    # coupled model removed in favour of the longitudinal tumor size ratio.
    smoke_former <- 1 - SMOKE_CURRENT - SMOKE_NEVER
    kin <- exp(lkin + etalkin) *
      (1 + cov_il6_kin * (IL6 - 2.57)) *
      (1 + cov_smokeformer_kin * smoke_former + cov_smokecurrent_kin * SMOKE_CURRENT) *
      (1 + cov_stage3b_kin * TNM_STAGE_IIIB)
    kin_basal <- exp(lkin_basal)
    kout <- exp(lkout)
    slope <- exp(lslope + etalslope)

    # Results 'Linking Tumor Dynamics': kin,TS = kin * slope * TS(t) / TS(0),
    # added to the basal production (Figure 3). Steady state at t = 0.
    ts_ratio <- tumor_size / TUMSZ
    crp(0) <- (kin_basal + kin * slope) / kout
    d/dt(crp) <- kin_basal + kin * slope * ts_ratio - kout * crp

    crp ~ lnorm(expSd)
  })
}
