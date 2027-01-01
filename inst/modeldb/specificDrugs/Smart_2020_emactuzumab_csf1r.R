Smart_2020_emactuzumab_csf1r <- function() {
  description <- paste(
    "Exposure-biomarker model for the percent change from baseline in",
    "CSF1R+ skin macrophages at cycle 2 day 1 of intravenous emactuzumab",
    "every 2 weeks in adults with advanced solid tumors or diffuse-type",
    "tenosynovial giant cell tumor: an inhibitory sigmoid Imax function of",
    "the pre-dose serum emactuzumab concentration (CTROUGH) at cycle 2",
    "day 1, with a baseline E0. No time course and no between-subject",
    "random effect: one paired biopsy comparison per patient. The residual",
    "error was not reported and is fixed to 0 (Smart 2020). Pair with the",
    "population PK model Smart_2020_emactuzumab to predict CTROUGH."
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
    skin_csf1r_macrophagescfb = "% change from baseline in CSF1R+ skin macrophage count (negative = reduction)"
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
        "concentration (data column CT of the Supplement 5 control stream);",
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
      "Skin biopsies taken at baseline and pre-dose at C2D1, CSF1R+",
      "macrophages counted by immunohistochemistry per high-powered field",
      "(Smart 2020 Methods 'PD assessments'). The 200 mg cohort and the",
      "1,000 mg expansion cohort were included (Results 'CD163+/CSF1R+ skin",
      "macrophages'). Fitted in NONMEM with FOCE-I ($PRED, Supplement 5)."
    )
  )

  paper_specific_compartments <- c("skin_csf1r_macrophagescfb")

  ini({
    # Smart 2020 Figure 2b, lower panel ('CSF1R+ macrophage') inset table.
    # Supplement Table S2 is titled for both CD163+ (A) and CSF1R+ (B) but
    # prints only the CD163+ estimates. Model form from the Supplement 5
    # control stream, identical to the CD163+ one:
    # EFF = IMAX * CT**GAM / (CT**GAM + IC50**GAM), F = E0 - EFF,
    # Y = F + ERR(1); the three $OMEGA are '0 FIX', so there is no IIV.
    e0 <- -0.19; label("Percent change from baseline at zero exposure (%)") # Figure 2b CSF1R+ inset 'E0' = -0.19 %; THETA(1)
    limax <- log(74.5); label("Maximum percent reduction in CSF1R+ skin macrophages (%)") # Figure 2b CSF1R+ inset 'IMAX' = 74.50 %; THETA(2)
    lic50 <- log(2.69); label("CTROUGH at half-maximal reduction (ug/mL)") # Figure 2b CSF1R+ inset 'IC50' = 2.69 ug/mL; EXP(THETA(3)) in the control stream
    lhill <- log(3.33); label("Hill coefficient of the Imax function (unitless)") # Figure 2b CSF1R+ inset 'GAMMA' = 3.33; THETA(4)

    # The CSF1R+ residual variance is not reported anywhere in the source
    # (Figure 2b prints E0, IMAX, IC50 and GAMMA only), so the additive SD
    # is fixed to 0 rather than borrowed from the CD163+ fit.
    addSd <- fixed(0); label("Additive residual SD; % change from baseline (%)") # not reported (Figure 2b inset and Table S2 omit it); fixed to 0
  })
  model({
    imax <- exp(limax)
    ic50 <- exp(lic50)
    hill <- exp(lhill)

    skin_csf1r_macrophagescfb <- e0 - imax * CTROUGH^hill / (CTROUGH^hill + ic50^hill)
    skin_csf1r_macrophagescfb ~ add(addSd)
  })
}
