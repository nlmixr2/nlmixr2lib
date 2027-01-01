Khosravan_2016_sunitinib_su12662 <- function() {
  description <- "Two-compartment population PK model with first-order input (no lag time) for the active sunitinib metabolite SU12662 (N-desethyl sunitinib), fitted separately from the parent drug to SU12662 plasma concentrations after oral sunitinib in adults with advanced renal cell carcinoma (RCC) or gastrointestinal stromal tumor (GIST). An assumed 21% conversion of the sunitinib dose to SU12662 enters as a fixed fraction of the dose (following Houk et al. 2009); age, Asian race, female sex and GIST tumor type are covariates on apparent clearance and body weight, female sex and GIST tumor type on apparent central volume (Khosravan 2016)."
  reference <- paste(
    "Khosravan R, Motzer RJ, Fumagalli E, Rini BI.",
    "Population Pharmacokinetic/Pharmacodynamic Modeling of Sunitinib by Dosing",
    "Schedule in Patients with Advanced Renal Cell Carcinoma or Gastrointestinal",
    "Stromal Tumor.",
    "Clin Pharmacokinet. 2016;55(10):1251-1269.",
    "doi:10.1007/s40262-016-0404-5.",
    "The parent sunitinib model is modellib('Khosravan_2016_sunitinib').",
    sep = " "
  )
  vignette <- "Khosravan_2016_sunitinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear effect on SU12662 CL/F centered at 58 years: CL/F x (1 - 0.00743 x (AGE - 58)) (Eq. 3).",
      source_name = "AGE"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator (1 = Asian, 0 = non-Asian)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Asian)",
      notes = "Paper indicator RAC / RACE (1 = Asian, 0 = otherwise; ESM 1 Section 1.1). CL/F x (1 - 0.205 x RACE) (Eq. 3).",
      source_name = "RACE"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Paper indicator SEX (1 = female, 0 = male; ESM 1 Section 1.1). CL/F x (1 - 0.354 x SEX) (Eq. 3) and Vc/F x (1 - 0.272 x SEX) (Eq. 4).",
      source_name = "SEX"
    ),
    TUMTP_GIST = list(
      description = "Gastrointestinal stromal tumor (GIST) indicator (1 = GIST, 0 = RCC)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (RCC)",
      notes = "Paper indicator TUMR (1 = GIST, 0 = RCC; ESM 1 Section 1.1). CL/F x (1 + 0.324 x TUMR) (Eq. 3) and Vc/F x (1 + 0.635 x TUMR) (Eq. 4).",
      source_name = "TUMR"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Paper covariate BWT; reference 77.3 kg in Eq. 4. Linear effect on SU12662 Vc/F: (1 + 0.00892 x (BWT - 77.3)) (Eq. 4).",
      source_name = "BWT"
    )
  )

  covariatesDataExcluded <- list(
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 indicator (1 = ECOG PS >= 1, 0 = ECOG PS 0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG PS 0)",
      notes = "Screened on SU12662 CL/F (ESM 1 Section 1.1); not retained in the final model.",
      source_name = "BEC"
    ),
    CRCL = list(
      description = "Baseline creatinine clearance",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on SU12662 CL/F (ESM 1 Section 1.1); not retained in the final model.",
      source_name = "BCrCl"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "sunitinib (fraction converted to SU12662)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_su12662 = list(analyte = "SU12662", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_su12662 = list(analyte = "SU12662", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 647L,
    n_studies = 10L,
    age_range = "23-84 years (mean 57.6, SD 11.2, median 58)",
    weight_range = "39.1-154 kg (mean 77.4, SD 19.3, median 77.2; n = 641)",
    bsa_range = "1.24-2.6 m^2 (mean 1.87, SD 0.255, median 1.87; n = 629)",
    sex_female_pct = 34.2,
    race_ethnicity = c(White = 73.0, Black = 3.2, Asian = 15.9, Hispanic = 4.5, Unknown = 3.4),
    disease_state = "Adults with advanced renal cell carcinoma (RCC; 395 patients, 61.1%; 6 studies) or imatinib-resistant/intolerant gastrointestinal stromal tumor (GIST; 252 patients, 38.9%; 4 studies).",
    dose_range = "Sunitinib 25-75 mg orally once daily (RCC: Schedule 4/2 at 50 mg or CDD at 37.5 mg; GIST: Schedule 4/2 or 2/2 at 25-75 mg, Schedule 2/1 at 50 mg, or CDD at 37.5 mg). Schedules: 4/2 (63.4%), CDD (32.8%), 2/2 (3.1%), 2/1 (0.8%).",
    regions = "Multinational (pooled Pfizer phase I-III clinical studies).",
    ecog_ps = "0: 45.9% (297), 1: 33.4% (216), 2: 20.4% (132), unknown: 0.3% (2)",
    notes = "Baseline demographics from Khosravan 2016 Table 1 (working PK dataset, N = 647 patients with at least one measurable PK sample)."
  )

  ini({
    # Assumed 21% conversion of sunitinib dose to SU12662 following Houk et al. 2009 [31]
    # (ESM 1 Section 1.1: 'consistent with the approach previously followed by Houk et al [31]');
    # confirmed by reproducing Fig. 6c-d RCC and ESM 1 Section 2.1.1 GIST concentrations.
    lfdepot <- fixed(log(0.21)); label("Assumed fraction of the sunitinib dose converted to SU12662 (unitless)") # ESM 1 Section 1.1 following Houk et al. 2009 [31]; confirmed against Fig. 6c-d

    # Structural parameters: Khosravan 2016 Table 2, SU12662 final model (no lag time: tlag = NA)
    # (typical 58-year-old non-Asian male RCC patient weighing 77.3 kg)
    lka <- log(0.102); label("Apparent first-order input rate constant ka for SU12662 (1/h)") # Table 2 SU12662 'Ka, h-1' = 0.102 (0.0714-0.133)
    lcl_su12662 <- log(17.5); label("Apparent SU12662 clearance CL/F, typical value (L/h)") # Table 2 SU12662 'CL/F, L/h' = 17.5 (16.5-18.5); Eq. 3
    lvc_su12662 <- log(2120); label("Apparent SU12662 central volume Vc/F, typical value (L)") # Table 2 SU12662 'Vc/F, L' = 2120 (1925-2315); Eq. 4
    lvp_su12662 <- log(751); label("Apparent SU12662 peripheral volume Vp/F (L)") # Table 2 SU12662 'Vp/F, L' = 751 (708-794)
    lq_su12662 <- log(0.979); label("Apparent SU12662 intercompartmental clearance Q/F (L/h)") # Table 2 SU12662 'Q/F, L/h' = 0.979 (0.904-1.05)

    # Covariate effects: Table 2 and Eqs. 3-4
    cov_age_cl_su12662 <- -0.00743; label("Linear coefficient of (AGE - 58) on SU12662 CL/F (1/year)") # Table 2 SU12662 'AGE on CL/F' = -0.00743 (-0.0103 to -0.00457); Eq. 3
    cov_race_asian_cl_su12662 <- -0.205; label("Fractional change in SU12662 CL/F for Asian race (unitless)") # Table 2 SU12662 'RAC on CL/F' = -0.205 (-0.278 to -0.132); Eq. 3
    cov_sexf_cl_su12662 <- -0.354; label("Fractional change in SU12662 CL/F for females (unitless)") # Table 2 SU12662 'SEX on CL/F' = -0.354 (-0.402 to -0.306); Eq. 3
    cov_tumtp_gist_cl_su12662 <- 0.324; label("Fractional change in SU12662 CL/F for GIST vs RCC (unitless)") # Table 2 SU12662 'TUMR on CL/F' = 0.324 (0.223-0.425); Eq. 3
    cov_wt_vc_su12662 <- 0.00892; label("Linear coefficient of (WT - 77.3) on SU12662 Vc/F (1/kg)") # Table 2 SU12662 'BWT on Vc/F' = 0.00892 (0.00614-0.0117); Eq. 4
    cov_sexf_vc_su12662 <- -0.272; label("Fractional change in SU12662 Vc/F for females (unitless)") # Table 2 SU12662 'SEX on Vc/F' = -0.272 (-0.376 to -0.168); Eq. 4
    cov_tumtp_gist_vc_su12662 <- 0.635; label("Fractional change in SU12662 Vc/F for GIST vs RCC (unitless)") # Table 2 SU12662 'TUMR on Vc/F' = 0.635 (0.417-0.853); Eq. 4

    # IIV: Table 2 reports interpatient variability as %CV; omega^2 = log(1 + CV^2)
    etalcl_su12662 ~ 0.12378 # Table 2 SU12662 interpatient variability 'CL/F' = 36.3% (33.9-38.6%)
    etalvc_su12662 ~ 0.2019 # Table 2 SU12662 interpatient variability 'Vc/F' = 47.3% (43.4-50.9%)
    etalka ~ 0.95073 # Table 2 SU12662 interpatient variability 'Ka' = 126% (85.6-156%)

    # Residual error: Table 2 'Residual variability %CV'
    propSd_su12662 <- 0.369; label("Proportional residual error on SU12662 (fraction)") # Table 2 SU12662 residual variability = 36.9% (36.5-37.3%)
  })

  model({
    # Two-compartment PK with first-order input, no lag time (Eqs. 3-4)
    ka <- exp(lka + etalka)
    fdepot <- exp(lfdepot)
    cl_su12662 <- exp(lcl_su12662 + etalcl_su12662) *
      (1 + cov_age_cl_su12662 * (AGE - 58)) *
      (1 + cov_race_asian_cl_su12662 * RACE_ASIAN) *
      (1 + cov_sexf_cl_su12662 * SEXF) *
      (1 + cov_tumtp_gist_cl_su12662 * TUMTP_GIST)
    vc_su12662 <- exp(lvc_su12662 + etalvc_su12662) *
      (1 + cov_wt_vc_su12662 * (WT - 77.3)) *
      (1 + cov_sexf_vc_su12662 * SEXF) *
      (1 + cov_tumtp_gist_vc_su12662 * TUMTP_GIST)
    vp_su12662 <- exp(lvp_su12662)
    q_su12662 <- exp(lq_su12662)

    kel_su12662 <- cl_su12662 / vc_su12662
    k12_su12662 <- q_su12662 / vc_su12662
    k21_su12662 <- q_su12662 / vp_su12662

    d/dt(depot) <- -ka * depot
    d/dt(central_su12662) <- ka * depot - kel_su12662 * central_su12662 -
      k12_su12662 * central_su12662 + k21_su12662 * peripheral1_su12662
    d/dt(peripheral1_su12662) <- k12_su12662 * central_su12662 - k21_su12662 * peripheral1_su12662

    f(depot) <- fdepot

    # SU12662 plasma concentration (mg / L * 1000 = ng/mL)
    Cc_su12662 <- central_su12662 / vc_su12662 * 1000

    Cc_su12662 ~ prop(propSd_su12662)
  })
}
