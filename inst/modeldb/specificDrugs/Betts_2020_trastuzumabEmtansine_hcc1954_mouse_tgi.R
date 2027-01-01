Betts_2020_trastuzumabEmtansine_hcc1954_mouse_tgi <- function() {
  description <- paste(
    "Preclinical (mouse; HCC-1954 cell-line-derived breast xenograft).",
    "Tumor growth inhibition (TGI) model for trastuzumab emtansine (T-DM1; in the mouse studies a Pfizer-synthesized trastuzumab-maytansinoid conjugate structurally similar to T-DM1)",
    "(Betts 2020; Table 3 column 'HCC-1954 CLX'). PD-only: the plasma ADC",
    "concentration Cc (ug/mL) is an input. Unperturbed growth switches from",
    "exponential (kg,Ex) to linear (kg) growth (switch constant psi = 20) and",
    "is limited logistically by a maximum volume Vmax; a sigmoid Emax kill",
    "rate (kk,max, kc50, Hill n) moves proliferating cells through three",
    "transduction compartments of mean residence tau each (modified Simeoni",
    "model, Equations 1-6). The measured initial tumor volume (TUM_VOL)",
    "initialises the proliferating compartment. Log-normal between-animal",
    "variability on kg,Ex and kg; combined additive and proportional residual error on total tumor",
    "volume (Monolix).",
    "The concentration input is the free plasma ADC concentration; in mice the authors took T-DM1 PK from Jumbe 2010 (doi:10.1007/s10928-010-9156-2), which is not in this package, and for the clinical translation it comes from Betts_2020_trastuzumabEmtansine_human_tmdd."
  )
  reference <- paste(
    "Betts A, Clark T, Jasper P, Tolsma J, van der Graaf PH, Graziani EI,",
    "Rosfjord E, Sung M, Ma D, Barletta F. Use of translational modeling and",
    "simulation for quantitative comparison of PF-06804103, a new generation",
    "HER2 ADC, with Trastuzumab-DM1. J Pharmacokinet Pharmacodyn.",
    "2020;47(5):513-526. doi:10.1007/s10928-020-09702-3. Parameters from",
    "Table 3 (HCC-1954 CLX column); equations 1-6. Growth model modified from",
    "Simeoni M, et al. Cancer Res. 2004;64(3):1094-1101.",
    "doi:10.1158/0008-5472.CAN-03-2524.",
    sep = " "
  )
  vignette <- "Betts_2020_her2_adc_translation"
  units <- list(
    time = "day",
    dosing = "none (PD-only; the ADC plasma concentration Cc is an input)",
    concentration = "ug/mL (input Cc); tumor volume in mm^3"
  )
  dosing <- character(0)

  # Cc (free plasma ADC concentration, ug/mL) is supplied by an upstream PK
  # model or by the data, one value per record.
  depends <- "Cc"

  covariateData <- list(
    TUM_VOL = list(
      description = "Measured tumor volume at the start of treatment (initial condition of the proliferating compartment)",
      units = "mm^3",
      type = "continuous",
      reference_category = NULL,
      notes = "Methods: 'The measured initial tumor volume in each animal was used for the initial conditions (v0)'. Mice were randomized at about 150-300 mm^3. Volume = width^2 x length / 2.",
      source_name = "v0"
    )
  )

  compartmentData <- list(
    cycling_cells = list(
      analyte = "proliferating tumor cells (V1)",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells1 = list(
      analyte = "drug-damaged tumor cells, transduction stage 1 (V2)",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells2 = list(
      analyte = "drug-damaged tumor cells, transduction stage 2 (V3)",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells3 = list(
      analyte = "drug-damaged tumor cells, transduction stage 3 (V4)",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (female athymic nude, HCC-1954 CLX xenograft)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    sex_female_pct = 100,
    disease_state = "subcutaneous HCC-1954 cell-line-derived breast tumor xenograft",
    dose_range = "0, 0.3, 1, 3 mg/kg T-DM1 IV every 4 days for 4 doses",
    regions = "preclinical (Pfizer)",
    notes = paste(
      "Female athymic nude mice (Jackson Laboratory) implanted subcutaneously in the flank; randomized at about 150-300 mm3; vehicle or T-DM1 IV on day 0 for four doses 4 days apart (Q4d x 4); tumors measured at least weekly with calipers, volume = width^2 x length / 2. Number of animals per group not reported. TSC (tumor static concentration) derived by the authors: 4.7 [4.0, 5.6] ug/mL [80% CI]."
    )
  )

  ini({
    ltumor_exp_growth <- log(0.0918); label("Exponential tumor growth rate kg,Ex (1/day)") # Table 3, HCC-1954 CLX: kg,Ex = 0.0918 1/day (CV 8%)
    ltumor_lin_growth <- log(40.7); label("Linear tumor growth rate kg (mm^3/day)") # Table 3, HCC-1954 CLX: kg = 40.7 mm3/day (CV 6%)
    # Vmax came from the unperturbed-growth fit and was then held fixed (Methods).
    ltsmax <- fixed(log(3180)); label("Maximum tumor volume Vmax (mm^3)") # Table 3, HCC-1954 CLX: Vmax = 3180 mm3 (CV 27% in the growth-only fit)
    lmtt_damaged_cells <- log(1); label("Transduction time tau (day)") # Table 3, HCC-1954 CLX: tau = 1 day (CV 8%)
    lkkill <- log(0.319); label("Maximum kill rate kk,max (1/day)") # Table 3, HCC-1954 CLX: kk,max = 0.319 1/day (CV 7%)
    lkc50 <- log(8.63); label("ADC plasma concentration at half-maximal kill rate kc50 (ug/mL)") # Table 3, HCC-1954 CLX: kc50 = 8.63 ug/mL (CV 10%)
    lhill <- fixed(log(1.5)); label("Hill coefficient n of the kill-rate function (unitless)") # Table 3, HCC-1954 CLX: n = 1.5 (-), fixed
    pow_growth_switch <- fixed(20); label("Switch sharpness between exponential and linear growth psi (unitless)") # Table 3, HCC-1954 CLX: psi = 20 (-); Methods: fixed to 20 in all cases

    # Monolix omega is the SD of the log-normal random effect; the variance is
    # its square. Both were fixed from the unperturbed-growth fit (Methods).
    etaltumor_exp_growth ~ fixed(0.137641) # Table 3, HCC-1954 CLX: 'Omega kg,Ex' = 0.371 (SD; CV -%)
    etaltumor_lin_growth ~ fixed(0.075076) # Table 3, HCC-1954 CLX: 'Omega kg' = 0.274 (SD; CV -%)

    addSd_tumor_vol <- 14.4; label("Additive residual error on tumor volume (mm^3)") # Table 3, HCC-1954 CLX: additive error = 14.4 (CV 10%)
    propSd_tumor_vol <- 0.0754; label("Proportional residual error on tumor volume (fraction)") # Table 3, HCC-1954 CLX: proportional error = 0.0754 (CV 8%)
  })
  model({
    tumorExpGrowth <- exp(ltumor_exp_growth + etaltumor_exp_growth)
    tumorLinGrowth <- exp(ltumor_lin_growth + etaltumor_lin_growth)
    tsmax <- exp(ltsmax)
    mtt_damaged_cells <- exp(lmtt_damaged_cells)
    kmax <- exp(lkkill)
    kc50 <- exp(lkc50)
    hill <- exp(lhill)

    # Equation 6: total tumor volume TV.
    tumor_vol <- cycling_cells + damaged_cells1 + damaged_cells2 + damaged_cells3

    # Equation 1: sigmoid kill rate driven by the plasma ADC concentration.
    kkill <- kmax * Cc^hill / (kc50^hill + Cc^hill)

    # Equations 2-5. As printed, the logistic limit and the exponential-to-
    # linear switch both use the total volume TV.
    growth <- tumorExpGrowth * (1 - tumor_vol / tsmax) * cycling_cells /
      (1 + (tumorExpGrowth / tumorLinGrowth * tumor_vol)^pow_growth_switch)^(1 / pow_growth_switch)
    d/dt(cycling_cells) <- growth - kkill * cycling_cells
    d/dt(damaged_cells1) <- kkill * cycling_cells - damaged_cells1 / mtt_damaged_cells
    d/dt(damaged_cells2) <- (damaged_cells1 - damaged_cells2) / mtt_damaged_cells
    d/dt(damaged_cells3) <- (damaged_cells2 - damaged_cells3) / mtt_damaged_cells

    # Initial conditions: V1(0) = v0, V2(0) = V3(0) = V4(0) = 0.
    cycling_cells(0) <- TUM_VOL

    # Monolix combined error read as combined1, SD = a + b * f (see the vignette).
    tumor_vol ~ add(addSd_tumor_vol) + prop(propSd_tumor_vol) + combined1()
  })
}
