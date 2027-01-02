Smart_2020_emactuzumab_cd163 <- function() {
  description <- paste(
    "Exposure-biomarker model for the percent change from baseline in",
    "CD163+ skin macrophages at cycle 2 day 1 of intravenous emactuzumab",
    "every 2 weeks in adults with advanced solid tumors or diffuse-type",
    "tenosynovial giant cell tumor: an inhibitory sigmoid Imax function of",
    "the pre-dose serum emactuzumab concentration (CTROUGH) at cycle 2",
    "day 1, with a baseline E0 and an additive residual error. No time",
    "course and no between-subject random effect: one paired biopsy",
    "comparison per patient (Smart 2020). Pair with the population PK model",
    "Smart_2020_emactuzumab to predict CTROUGH."
  )
  reference <- paste(
    "Smart K, Broske AM, Ruttinger D, Mueller C, Phipps A, Walz AC,",
    "Ries C, Baehner M, Cannarile M, Meneses-Lorente G. PK/PD Mediated Dose",
    "Optimization of Emactuzumab, a CSF1R Inhibitor, in Patients With",
    "Advanced Solid Tumors and Diffuse-Type Tenosynovial Giant Cell Tumor.",
    "Clin Pharmacol Ther. 2020;108(3):616-624. doi:10.1002/cpt.1964"
  )
  vignette <- "Smart_2020_emactuzumab"
  units <- list(
    time = "n/a (static landmark model; time is not used)",
    dosing = "n/a (exposure enters as the CTROUGH covariate)",
    concentration = "ug/mL (emactuzumab, CTROUGH)",
    skin_cd163_macrophagescfb = "% change from baseline in CD163+ skin macrophage count (negative = reduction)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Pre-dose serum emactuzumab concentration at cycle 2 day 1",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "(a) TOTAL serum emactuzumab. (b) Landmark: the pre-dose sample at",
        "cycle 2 day 1 (C2D1), i.e. the trough at the end of the first",
        "every-2-weeks cohort-dose interval, which in the dose-escalation",
        "part followed a 100 mg run-in dose given 1 week before the first",
        "cohort dose (Smart 2020 Methods 'PD assessments' and Results",
        "'CD163+/CSF1R+ skin macrophages'). (c) The fit used the MEASURED",
        "concentration (data column CT of the Supplement 4 control stream);",
        "to simulate, supply the C2D1 trough predicted by",
        "modellib('Smart_2020_emactuzumab'). 0 reproduces the baseline E0."
      ),
      source_name = "CT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = "not reported (patients with paired baseline and C2D1 skin biopsies)",
    n_studies = 1,
    age_range = "not reported in Smart 2020",
    weight_range = "not reported in Smart 2020",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in Smart 2020",
    disease_state = "Advanced solid tumors or diffuse-type tenosynovial giant cell tumor (study NCT01494688)",
    dose_range = "100-3,000 mg IV every 2 weeks after a 100 mg run-in dose, plus a 200 mg cohort and a 1,000 mg expansion cohort",
    regions = "multicenter (regions not reported in Smart 2020)",
    notes = paste(
      "Skin biopsies taken at baseline and pre-dose at C2D1, CD163+",
      "macrophages counted by immunohistochemistry per high-powered field",
      "(Smart 2020 Methods 'PD assessments'). The 200 mg cohort and the",
      "1,000 mg expansion cohort were included (Results 'CD163+/CSF1R+ skin",
      "macrophages'). Fitted in NONMEM with FOCE-I ($PRED, Supplement 4)."
    )
  )

  paper_specific_compartments <- c("skin_cd163_macrophagescfb")

  ini({
    # Supplement Table S2 (part A, CD163+) and the Smart 2020 Figure 2b inset
    # (same values); model form from the Supplement 4 control stream:
    # EFF = IMAX * CT**GAM / (CT**GAM + IC50**GAM), F = E0 - EFF,
    # Y = F + ERR(1). The three $OMEGA are '0 FIX', so there is no IIV.
    e0 <- -0.08; label("Percent change from baseline at zero exposure (%)") # Table S2 'E0' = -0.08 % (CI -0.331-0.163); THETA(1)
    limax <- log(95.1); label("Maximum percent reduction in CD163+ skin macrophages (%)") # Table S2 'IMAX' = 95.10 % (CI 68.5-122); THETA(2)
    lic50 <- log(2.18); label("CTROUGH at half-maximal reduction (ug/mL)") # Table S2 'IC50' = 2.18 ug/mL (CI 0.814-3.55); EXP(THETA(3)) in the control stream; Results text '2.18 ug/mL'
    lhill <- log(0.61); label("Hill coefficient of the Imax function (unitless)") # Table S2 'GAMMA' = 0.61 (CI -0.00946-1.23); THETA(4)

    # $SIGMA is a variance: Table S2 'Additive Error' = 183 (CI 105-260),
    # so the additive SD is sqrt(183) = 13.53 percentage points.
    addSd <- sqrt(183); label("Additive residual SD; % change from baseline (%)") # Table S2 'Additive Error' = 183 (SIGMA variance); SD = sqrt(183)
  })
  model({
    imax <- exp(limax)
    ic50 <- exp(lic50)
    hill <- exp(lhill)

    skin_cd163_macrophagescfb <- e0 - imax * CTROUGH^hill / (CTROUGH^hill + ic50^hill)
    skin_cd163_macrophagescfb ~ add(addSd)
  })
}
