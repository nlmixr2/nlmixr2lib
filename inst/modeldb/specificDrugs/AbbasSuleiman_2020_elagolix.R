AbbasSuleiman_2020_elagolix <- function() {
  description <- paste(
    "Exposure-safety indirect-response model of lumbar spine bone mineral",
    "density (BMD) during and after oral elagolix (a GnRH receptor",
    "antagonist) in premenopausal women with endometriosis-associated pain",
    "(Abbas Suleiman 2020; Elaris EM-I to EM-IV). The monthly average",
    "elagolix plasma concentration (a time-varying input from an upstream",
    "population PK model, not simulated here) stimulates the first-order",
    "bone-resorption rate through an Emax function; zero-order bone",
    "formation equals resorption at baseline; a fixed zero-order placebo",
    "drift describes the slow BMD gain seen on placebo. Baseline BMD",
    "depends on the DXA scanner manufacturer (Hologic or GE Lunar), BMI,",
    "African American race and baseline serum CTX; BMI also acts on the",
    "turnover rate constant. Proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "Abbas Suleiman A, Nader A, Winzenborg I, Beck D, Polepally AR, Ng J,",
    "Noertersheuser P, Mostafa NM. Exposure-Safety Analyses Identify",
    "Predictors of Change in Bone Mineral Density and Support Elagolix",
    "Labeling for Endometriosis-Associated Pain. CPT Pharmacometrics Syst",
    "Pharmacol. 2020;9(11):639-648. doi:10.1002/psp4.12560.",
    "Parameter estimates are from Table 3; the structure, covariate",
    "reference values and the unrounded fixed placebo drift are from the",
    "NONMEM control stream in the Supporting Information (Model Code).",
    sep = " "
  )
  vignette <- "AbbasSuleiman_2020_elagolix"
  units <- list(
    time = "day",
    dosing = paste(
      "(this model has no dosing events; elagolix exposure enters through",
      "the time-varying covariate CAV, the monthly average plasma",
      "concentration in ng/mL. See covariateData.)",
      sep = " "
    ),
    concentration = "BMD_LS is lumbar spine BMD in g/cm^2; CAV is in ng/mL"
  )

  covariateData <- list(
    CAV = list(
      description = paste(
        "Monthly average elagolix plasma concentration (Cavg), carried as a",
        "time-varying exposure metric. The control stream reads the",
        "model-predicted monthly mean daily AUC (MAUC, ng*h/mL) from the",
        "upstream Winzenborg 2018 population PK model and computes",
        "MCAVG = MAUC / 24. Enters uncentred through the Emax stimulation of",
        "bone resorption, EMAX * CAV / (EC50 + CAV).",
        sep = " "
      ),
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Set to 0 off treatment (placebo, follow-up). Typical values quoted",
        "in the paper's Discussion: median Cavg about 47 ng/mL at 150 mg QD",
        "and 120 (5th-95th percentile 38-262) ng/mL at 200 mg BID.",
        sep = " "
      ),
      source_name = "MCAVG (= MAUC/24)"
    ),
    BMI = list(
      description = paste(
        "Baseline body mass index. Power effects on baseline BMD,",
        "(BMI/26.4)^0.10, and on the bone turnover rate constant Kin (= Kout),",
        "(BMI/26.4)^-0.67.",
        sep = " "
      ),
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reference 26.4 kg/m^2 is the analysis-population median, taken from",
        "the control stream (the paper text says only 'median value').",
        "Table 2: mean 27.6 (SD 6.5), range 16.2-55.6 kg/m^2.",
        sep = " "
      ),
      source_name = "BMI"
    ),
    RACE_BLACK = list(
      description = paste(
        "1 = African American, 0 = non-African American. Multiplicative",
        "fractional effect (1 + 0.05) on baseline BMD.",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 = non-African American (all other races pooled)",
      notes = "8.7% African American in the analysis population (Table 2).",
      source_name = "RACE (RACE.EQ.2 = African American)"
    ),
    C_TELOPEPTIDE_TYPE1_COLLAGEN_BL = list(
      description = paste(
        "Baseline serum type I collagen C-telopeptide (CTX), a bone-resorption",
        "marker. Power effect (BLCTX/293)^-0.020 on baseline BMD.",
        sep = " "
      ),
      units = "pg/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reference 293 pg/mL is the analysis-population median, taken from",
        "the control stream. Table 2: mean 320.5 (SD 153.4), range",
        "35.0-1057.0 pg/mL.",
        sep = " "
      ),
      source_name = "BLCTX"
    ),
    ASSAY_DXA_LUNAR = list(
      description = paste(
        "1 = lumbar spine BMD measured on a GE Lunar DXA scanner, 0 = on a",
        "Hologic scanner. Selects which typical baseline BMD applies",
        "(1.24 g/cm^2 for GE Lunar, 1.06 g/cm^2 for Hologic).",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 = Hologic",
      notes = paste(
        "Time-fixed per subject: the analysis excluded scans taken on a",
        "different scanner type from the one used at screening (64 of 5531",
        "observations). The paper does not report the split of subjects",
        "between scanner types.",
        sep = " "
      ),
      source_name = "LSP_MANU (LSP_MANU.EQ.2 = GE Lunar)"
    )
  )

  compartmentData <- list(
    BMD_LS = list(
      analyte = "lumbar spine bone mineral density",
      units = "g/cm^2",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1684L,
    n_studies = 4L,
    n_observations = 5467L,
    age_range = "18-49 years (mean 32.3, SD 6.5)",
    weight_range = "40-148 kg (mean 74.4, SD 18.0)",
    bmi_range = "16.2-55.6 kg/m^2 (mean 27.6, SD 6.5)",
    sex_female_pct = 100,
    race_ethnicity = c(African_American = 8.7, non_African_American = 91.3),
    disease_state = "Premenopausal women with moderate-to-severe endometriosis-associated pain",
    dose_range = paste(
      "Elagolix 150 mg QD or 200 mg BID orally, or placebo, for 6 months in",
      "the pivotal studies; 6 further months on elagolix in the extensions;",
      "follow-up off treatment for up to 12 months"
    ),
    studies = paste(
      "Elaris EM-I (NCT01620528), Elaris EM-II (NCT01931670) and their",
      "extensions Elaris EM-III (NCT01760954) and EM-IV (NCT02143713)"
    ),
    baseline_bmd = "Lumbar spine BMD at screening mean 1.2 (SD 0.2) g/cm^2, range 0.8-1.7; Z-score mean 0.4 (SD 1.0)",
    notes = paste(
      "Demographics from Table 2 (subjects with at least one elagolix",
      "monthly average concentration and one BMD observation). Placebo",
      "parameters were fitted first to the EM-I/EM-II placebo arms and",
      "then fixed while the drug effect was fitted to the active arms of",
      "all four studies."
    )
  )

  ini({
    lrbase_hologic <- log(1.06)
    label("Typical baseline lumbar spine BMD, Hologic scanner (g/cm^2)") # Table 3 BLBMD (Hologic) = 1.06 (0.36 %RSE); control stream THETA(1)
    lrbase_lunar <- log(1.24)
    label("Typical baseline lumbar spine BMD, GE Lunar scanner (g/cm^2)") # Table 3 BLBMD (GE Lunar) = 1.24 (0.30 %RSE); control stream THETA(2)
    lslope_placebo <- fixed(log(2.41e-5))
    label("Zero-order placebo drift in relative BMD, PLAC_EFF (1/day)") # control stream THETA(3) = 2.41E-05 FIX; Table 3 prints it rounded as 0.00002 (fix)
    lkin <- log(0.0015)
    label("Bone formation rate constant Kin, equal to the resorption rate constant Kout (1/day)") # Table 3 Kin (and Kout) = 0.0015 1/day (5.84 %RSE); control stream THETA(4)
    lemax <- log(0.30)
    label("Maximum stimulation of bone resorption by elagolix, Emax (fraction)") # Table 3 Emax = 0.30 (14.5 %RSE); control stream THETA(5)
    lec50 <- log(240)
    label("Monthly average elagolix concentration at half-maximal stimulation, EC50 (ng/mL)") # Table 3 EC50 = 240 ng/mL (20.9 %RSE); control stream THETA(6)
    cov_bmi_rbase <- 0.10
    label("Power exponent of (BMI/26.4) on baseline BMD (unitless)") # Table 3 BMI effect on BLBMD = 0.10 (10.3 %RSE); control stream THETA(7)
    cov_race_black_rbase <- 0.05
    label("Fractional change in baseline BMD for African American race (unitless)") # Table 3 Race effect on BLBMD = 0.05 (16.6 %RSE); control stream THETA(8), (1 + RACE_EFF)
    cov_bmi_kin <- -0.67
    label("Power exponent of (BMI/26.4) on Kin and Kout (unitless)") # Table 3 BMI effect on Kin = -0.67 (23.2 %RSE); control stream THETA(9)
    cov_c_telopeptide_type1_collagen_bl_rbase <- -0.020
    label("Power exponent of (C_TELOPEPTIDE_TYPE1_COLLAGEN_BL/293) on baseline BMD (unitless)") # Table 3 BLCTX effect on BLBMD = -0.020 (23.6 %RSE); control stream THETA(10)

    etalrbase ~ 0.00816 # Table 3 IIV on BLBMD = 0.00816 (9.1 %CV); control stream OMEGA(1)
    etalslope_placebo ~ fixed(0.93) # Table 3 IIV on PLAC_EFF = 0.93 (fix); control stream OMEGA(2) 9.30E-01 FIX
    etalec50 ~ 0.77 # Table 3 IIV on EC50 = 0.77 (107 %CV); control stream OMEGA(3)

    propSd <- 0.01789
    label("Proportional residual error on BMD (fraction)") # Table 3 sigma^2 = 0.00032, %CV = 1.789 = 100 * sqrt(0.00032)
  })

  model({
    # Baseline BMD (control stream $PK): scanner-specific typical value with
    # power effects of BMI and baseline CTX and a fractional race effect.
    rbase <- exp(lrbase_hologic * (1 - ASSAY_DXA_LUNAR) + lrbase_lunar * ASSAY_DXA_LUNAR + etalrbase) *
      (1 + cov_race_black_rbase * RACE_BLACK) *
      (BMI / 26.4)^cov_bmi_rbase *
      (C_TELOPEPTIDE_TYPE1_COLLAGEN_BL / 293)^cov_c_telopeptide_type1_collagen_bl_rbase

    slope_placebo <- exp(lslope_placebo + etalslope_placebo)
    kin <- exp(lkin) * (BMI / 26.4)^cov_bmi_kin
    kout <- kin
    emax <- exp(lemax)
    ec50 <- exp(lec50 + etalec50)
    stim <- emax * CAV / (ec50 + CAV)

    # Eq 7 / control stream $DES for the relative BMD R(t) (R(0) = 1):
    #   dR/dt = Kin - Kout * (1 + Emax*Cavg/(EC50 + Cavg)) * R + PLAC_EFF.
    # The state here is BMD_LS = rbase * R (g/cm^2), so every zero-order
    # term is multiplied by rbase; the solution is identical.
    BMD_LS(0) <- rbase
    d/dt(BMD_LS) <- rbase * (kin + slope_placebo) - kout * (1 + stim) * BMD_LS

    bmd_pcfb <- 100 * (BMD_LS / rbase - 1)
    BMD_LS ~ prop(propSd)
  })
}
