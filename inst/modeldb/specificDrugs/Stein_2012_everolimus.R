Stein_2012_everolimus <- function() {
  description <- "Dose-driven tumour-size dynamics model for everolimus in adults with metastatic clear-cell renal cell carcinoma after progression on sunitinib and/or sorafenib (Stein 2012, phase 3 RECORD-1 trial, final model 2 with E5 != E10). The sum of longest diameters of target lesions y (cm) follows dy/dt = r - E_dose * y: a zero-order placebo growth rate r and a first-order everolimus shrinkage rate E_dose that depends only on the current daily dose (E10 at 10 mg/day, E5 at 5 mg/day, 0 on placebo or during dose interruption). The current daily dose is supplied as the time-varying DOSE data column; there is no PK model. The initial condition is the observed baseline SLD of each patient, which also scales r (power 0.4) and both drug effects (shared power -0.7) relative to the 14.4 cm median. Random effects are additive and normally distributed on r, E10 and E5; residual error is additive (cm)."
  reference <- paste(
    "Stein A, Wang W, Carter AA, Chiparus O, Hollaender N, Kim H, Motzer RJ, Sarr C.",
    "Dynamic tumor modeling of the dose-response relationship for everolimus",
    "in metastatic renal cell carcinoma using data from the phase 3 RECORD-1 trial.",
    "BMC Cancer. 2012;12:311.",
    "doi:10.1186/1471-2407-12-311.",
    sep = " "
  )
  vignette <- "Stein_2012_everolimus"
  units <- list(
    time = "day",
    dosing = "n/a (no drug-dosing events; the current everolimus daily dose enters as the DOSE covariate, mg/day)",
    concentration = "cm (sum of longest diameters of target lesions, RECIST; not a drug concentration)"
  )

  compartmentData <- list(
    tumor_size = list(
      analyte = "tumour size (sum of longest diameters of target lesions)",
      units = "cm",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    DOSE = list(
      description = "Current everolimus daily dose in force at the record (mg/day): 10, 5 or 0.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying (use case (b) of the DOSE register entry). Selects the drug effect of Stein 2012 Equation 1: E10 when DOSE = 10, E5 when DOSE = 5 and 0 when DOSE = 0 (placebo, or a dose interruption). Values other than 0, 5 and 10 were not studied and are given no drug effect by the model. The paper's framework allows the dose to change daily; carry the value in force on each record (rxode2 default locf interpolation).",
      source_name = "dose"
    ),
    TUM_SLD = list(
      description = "Observed baseline sum of longest diameters of target lesions (RECIST), local-investigator assessment.",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per subject. Supplied in mm (canonical unit) and divided by 10 inside model() because Stein 2012 works in cm. Used as the initial condition of tumor_size (Methods: 'The initial tumor size (y0) was set to the observed baseline tumor assessment of each patient') and in the power covariate terms (y0 / 14.4 cm)^theta1 on r and (y0 / 14.4 cm)^theta2 on E10 and E5, where 14.4 cm is the median baseline SLD.",
      source_name = "y0"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 407L,
    n_observations = 1569L,
    n_studies = 1L,
    age_range = "not reported in Stein 2012 (RECORD-1 enrolled adults)",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported",
    disease_state = "Metastatic clear-cell renal cell carcinoma that progressed on, or was intolerant of, sunitinib and/or sorafenib (prior cytokines and/or VEGF inhibitors permitted).",
    dose_range = "Everolimus 10 mg orally once daily (n = 277 randomised) or placebo (n = 139), 2:1, plus best supportive care; dose reduction to 5 mg daily and/or interruption allowed for toxicity. 98 patients received at least one 5-mg dose; 111 placebo patients crossed over to open-label everolimus on progression.",
    regions = "Multinational phase 3 trial RECORD-1 (NCT00410124).",
    notes = "407 of 416 evaluable patients (272 everolimus arm, 135 placebo arm) had at least one baseline local-investigator tumour assessment and were analysed (Stein 2012 Table 1); 1569 SLD measurements, CT/MRI at screening and every 8 weeks, data cut-off 28 February 2008. Median baseline SLD 14.4 cm. Covariates screened by forward inclusion / backward exclusion and not retained (no estimates reported): hemoglobin, baseline Karnofsky performance score, corrected serum calcium (the next most predictive, excluded because it did not reduce the inter-subject variability of r and E10), number of other organs involved, prior sunitinib or interferon therapy, neutrophil count and alkaline phosphatase."
  )

  ini({
    # Typical values (Stein 2012 Table 2, final model 2 [E5 != E10]; the
    # Results text gives the same values). The source reports them in
    # 10^-3 units; they are stored here in natural units.
    slope_placebo <- 0.0460
    label("Placebo (drug-free) zero-order tumour growth rate r at the median baseline SLD (cm/day)") # Table 2: Placebo growth rate, r = 46.0 +/- 5.7 (10^-3 cm/day)
    kkill_10mg <- 0.0039
    label("First-order tumour shrinkage rate E10 at everolimus 10 mg/day, median baseline SLD (1/day)") # Table 2: Drug effect of 10 mg, E10 = 3.9 +/- 0.5 (10^-3/day)
    kkill_5mg <- 0.0023
    label("First-order tumour shrinkage rate E5 at everolimus 5 mg/day, median baseline SLD (1/day)") # Table 2: Drug effect of 5 mg, E5 = 2.3 +/- 0.5 (10^-3/day)
    cov_tumsld_slope_placebo <- 0.4
    label("Power exponent of baseline SLD / 14.4 cm on the placebo growth rate, theta1 (unitless)") # Table 2: theta1 = 0.4 +/- 0.2
    cov_tumsld_kkill <- -0.7
    label("Power exponent of baseline SLD / 14.4 cm on E10 and E5, theta2 (unitless)") # Table 2: theta2 = -0.7 +/- 0.2

    # Inter-subject variability: additive, normally distributed (Equation 1,
    # 'N(0, eta)'; Methods: 'The model parameters (ri, E10,i, E5,i) were
    # assumed to be normally distributed'). Table 2 footnote: eta is the
    # standard deviation, in the same 10^-3 units as the typical value; the
    # variances below are the squared SDs in natural units.
    etaslope_placebo ~ 1.225e-05 # Table 2: eta r = 3.5 +/- 2.1 (10^-3 cm/day) -> (0.0035)^2
    etakkill_10mg ~ 9e-08 # Table 2: eta E10 = 0.3 +/- 0.2 (10^-3/day) -> (0.0003)^2
    etakkill_5mg ~ 4e-08 # Table 2: eta E5 = 0.2 +/- 0.2 (10^-3/day) -> (0.0002)^2

    # Residual error: additive on y(t) (Methods: 'An additive error epsilon
    # was then added to y(t)').
    addSd <- 1.1
    label("Additive residual error SD on SLD (cm)") # Table 2: Residual error, sigma_epsilon = 1.1 cm
  })

  model({
    # Baseline SLD in cm (TUM_SLD is supplied in mm); 14.4 cm = median
    # baseline SLD (text after Equation 1).
    sld0 <- TUM_SLD / 10
    sld_ratio <- sld0 / 14.4

    # Individual parameters, Equation 1: power covariate on the typical value
    # plus an additive normal random effect.
    slope_placebo_i <- slope_placebo * sld_ratio^cov_tumsld_slope_placebo + etaslope_placebo
    kkill_10mg_i <- kkill_10mg * sld_ratio^cov_tumsld_kkill + etakkill_10mg
    kkill_5mg_i <- kkill_5mg * sld_ratio^cov_tumsld_kkill + etakkill_5mg

    # Dose-selected drug effect, Equations 1 and 2 (model 2): E10 at 10 mg,
    # E5 at 5 mg, 0 at 0 mg.
    kkill <- kkill_10mg_i * (DOSE == 10) + kkill_5mg_i * (DOSE == 5)

    d/dt(tumor_size) <- slope_placebo_i - kkill * tumor_size
    tumor_size(0) <- sld0

    tumor_size ~ add(addSd)
  })
}
