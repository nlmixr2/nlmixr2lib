Thoueille_2024_cabotegravir <- function() {
  description <- "One-compartment population PK model for cabotegravir following once-daily oral tablets and long-acting intramuscular (i.m.) gluteal injections in real-world people with HIV in the Swiss HIV Cohort Study (Thoueille 2024). Oral and i.m. doses are absorbed by distinct first-order rate constants (ka_oral fixed to 1.12 1/h, ka_im = 0.00102 1/h for a male with median BMI 25.2 kg/m^2) into a shared central compartment with identical apparent volume (7.44 L) and apparent clearance (0.201 L/h at median body weight 78 kg); oral-to-i.m. relative bioavailability was not retained. Because ka_im is far smaller than kel = CL/V, long-acting i.m. cabotegravir exhibits flip-flop kinetics with an apparent half-life of 4.6 weeks. Female sex reduces ka_im by 40.5%, higher BMI reduces ka_im linearly (slope -0.999 centered at 25.2 kg/m^2), and body weight scales CL allometrically with exponent 0.460 (reference 78 kg). Between-subject variability is included on ka_im, V, and CL, with inter-occasion variability on CL across up to six i.m. injection occasions (i.m. phase only). Residual error switches by route: proportional (11.4% CV) after oral dosing and combined proportional (20.4% CV) plus additive (194 ng/mL) after i.m. injection."
  reference <- paste(
    "Thoueille P, Saldanha SA, Schaller F, Choong E, Veuve F, Munting A,",
    "Cavassini M, Braun D, Gunthard HF, Duran Ramirez JJ, Surial B, Furrer H,",
    "Rauch A, Ustero P, Calmy A, Stockle M, Di Benedetto C, Bernasconi E,",
    "Schmid P, Marzolini C, Girardin FR, Buclin T, Decosterd LA, Guidi M;",
    "and the Swiss HIV Cohort Study.",
    "Population pharmacokinetics of cabotegravir following oral administration",
    "and long-acting intramuscular injection in real-world people with HIV.",
    "Clin Pharmacol Ther. 2024;115(6):1450-1459. doi:10.1002/cpt.3240.",
    sep = " "
  )
  vignette <- "Thoueille_2024_cabotegravir"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot_oral", "depot_im")

  # Residual-error SDs are route-specific (Thoueille 2024 Table 2: proportional
  # error after oral administration, mixed proportional + additive error after
  # intramuscular injection), so none carries the bare canonical name.
  paper_specific_residual_sds <- c("propSd_Cc_oral", "propSd_Cc_im", "addSd_Cc_im")

  covariateData <- list(
    SEXF = list(
      description = "Sex at birth indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Linear multiplicative effect on long-acting intramuscular absorption rate constant ka_im: (1 + cov_sexf_ka_im * SEXF) with cov_sexf_ka_im = -0.405 (40.5% slower ka_im in females; Thoueille 2024 Results and Table 2). Cohort: 48 females (20%) and 190 males (80%) (Table 1).",
      source_name = "Female"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear fractional effect on long-acting intramuscular absorption rate constant ka_im: (1 + cov_bmi_ka_im * (BMI - 25.2) / 25.2) with cov_bmi_ka_im = -0.999. The centering reference 25.2 kg/m^2 is explicitly stated in Thoueille 2024 Results and Table 2 footnote ('BMI_M = 25.2 kg/m^2, median body mass index value in the study population'), whereas Table 1 reports a last-recorded-value median of 25.4 kg/m^2 (range 18.2-43.3 kg/m^2). Because the covariate form is linear with slope -0.999 / 25.2, the multiplier becomes non-positive above BMI = 50.43 kg/m^2 (well above the observed cohort maximum of 43.3 kg/m^2).",
      source_name = "BMI"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric power scaling on apparent clearance CL: (WT / 78)^cov_wt_cl with cov_wt_cl = 0.460 and reference body weight BW_M = 78 kg (cohort median 78 kg, range 50-126 kg; Thoueille 2024 Table 1, Results, and Table 2).",
      source_name = "BW"
    ),
    OCC = list(
      description = "Integer intramuscular injection-occasion index (1 to 6) for inter-occasion variability on clearance",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a -- decomposed inside model() into six mutually exclusive binary indicators (OCC == 1 .. 6) multiplied against etaiov_cl_1 .. etaiov_cl_6 and active only during the intramuscular phase (ROUTE_ORAL == 0)",
      notes = "Thoueille 2024 Methods ('Base and covariate models'): 'Interoccasion variability (IOV) was considered for i.m. administration only ... Specifically, an occasion variable was built with an incremental number within each subject for a maximum of six occasions, consistent with the duration of the follow-up period in the long-acting phase.' Values run 1 to 6 across i.m. injection intervals; oral records have ROUTE_ORAL = 1, which zeroes iov_cl regardless of OCC (set OCC = 0 or 1 on oral records). All six occasion slots share a single variance corresponding to CV = 27.1% (Table 2).",
      source_name = "occasion"
    ),
    ROUTE_ORAL = list(
      description = "1 = oral cabotegravir phase (30 mg tablet once daily), 0 = long-acting intramuscular injection phase",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (long-acting intramuscular gluteal injection)",
      notes = "Row-level indicator carried on both dose and observation records. Dose routing into depot_oral versus depot_im is determined by the dose record's cmt column, while ROUTE_ORAL selects (i) the route-specific residual error (proportional 11.4% CV when ROUTE_ORAL = 1; combined proportional 20.4% CV + additive 194 ng/mL when ROUTE_ORAL = 0) and (ii) gates inter-occasion variability on CL to the intramuscular phase only (active when ROUTE_ORAL = 0, per Methods).",
      source_name = "route (oral vs i.m.)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at last recorded value",
      units = "years",
      type = "continuous",
      notes = "Screened on base model parameters (Thoueille 2024 Methods) and not retained. Cohort median 46 years, range 20-79 years (Table 1)."
    ),
    HT = list(
      description = "Height at last recorded value",
      units = "cm",
      type = "continuous",
      notes = "Significant in univariate analysis on ka_im (dOFV = -18, P < 0.001; Thoueille 2024 Results) but dropped during multivariable backward deletion in favor of sex and BMI. Cohort median 176 cm, range 151-198 cm (Table 1)."
    ),
    RACE_BLACK = list(
      description = "Self-reported Black ethnicity indicator",
      units = "(binary)",
      type = "binary",
      notes = "Ethnicity was tested by assigning a separate CL per group and per regrouped ethnicities (Thoueille 2024 Methods) and was not retained. Cohort Table 1: White 133 (56%), Black 36 (15%), Hispanic American 19 (8%), Asian 11 (5%), Other/missing 39 (16%)."
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate, CKD-EPI (Levey 2009)",
      units = "mL/min/1.73m^2",
      type = "continuous",
      notes = "Screened as CKD-EPI eGFR categories (Thoueille 2024 Methods) and not retained. Cohort Table 1: G1 (>= 90) 158 (66%), G2 (60-89) 76 (32%), G3 (30-59) 4 (2%)."
    ),
    DIS_CIRRHOSIS = list(
      description = "Liver cirrhosis classified by Child-Pugh score",
      units = "(binary)",
      type = "binary",
      notes = "Screened on base model parameters (Thoueille 2024 Methods) and not retained. Cohort Table 1: No 236 (99%), Child-Pugh Class A 2 (1%)."
    )
  )

  compartmentData <- list(
    depot_oral = list(analyte = "cabotegravir", units = "mg", specimen = "administration site", verified = TRUE),
    depot_im = list(analyte = "cabotegravir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cabotegravir", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 238L,
    n_studies = 1L,
    n_observations = "1038 cabotegravir plasma concentrations: 186 during the initial oral administration phase and 852 after intramuscular injection, including 28 people in a detailed PK substudy (pre-dose and 1, 2, 4, and 8 weeks post-dose). Median 4 samples per person (range 1-15); median follow-up 26 weeks (range 3-196); median time between injections 56 days (range 0-186) (Thoueille 2024 Results).",
    age_range = "20-79 years (median 46; Thoueille 2024 Table 1)",
    age_median = "46 years",
    weight_range = "50-126 kg (median 78; Thoueille 2024 Table 1)",
    weight_median = "78 kg",
    height_range = "151-198 cm (median 176; Thoueille 2024 Table 1)",
    bmi_range = "18.2-43.3 kg/m^2 (last-recorded median 25.4 in Table 1; modeling reference BMI_M = 25.2 in Results and Table 2). BMI < 25 in 104 (44%), 25-30 in 103 (43%), > 30 in 31 (13%).",
    sex_female_pct = 20.2,
    race_ethnicity = c(White = 56, Black = 15, `Hispanic American` = 8, Asian = 5, `Other/missing` = 16),
    disease_state = "Adults (> 18 years) with HIV-1 followed in routine clinical care within the Swiss HIV Cohort Study receiving long-acting cabotegravir plus rilpivirine. Plasma HIV RNA < 50 copies/mL in 233 (98%), 50 to < 200 in 4 (2%), >= 200 in 1 (< 1%); CD4 >= 500 cells/mm^3 in 186 (78%), 350 to < 500 in 23 (10%), < 350 in 29 (12%). Liver cirrhosis (Child-Pugh Class A) in 2 (1%).",
    renal_function = "CKD-EPI eGFR category G1 (>= 90 mL/min/1.73m^2) in 158 (66%), G2 (60-89) in 76 (32%), G3 (30-59) in 4 (2%)",
    dose_range = "Optional 1-month oral lead-in of cabotegravir 30 mg once daily, followed by a 600 mg i.m. loading dose and 600 mg i.m. every 2 months (or 400 mg i.m. every month in some regions), co-administered with rilpivirine.",
    regions = "Switzerland (Swiss HIV Cohort Study: Lausanne, Zurich, Bern, Geneva, Basel, Lugano, St. Gallen)",
    co_medication = "Rilpivirine co-administered in all patients; clinically relevant UGT1A1 inducers were not encountered in the included PWH (Thoueille 2024 Methods).",
    notes = "Real-world nationwide multicenter observational TDM study nested in the Swiss HIV Cohort Study (March 2022 to June 2023; LC-MS/MS LLOQ = 25 ng/mL, one BLQ sample handled as LLOQ/2). Analyzed in NONMEM 7.5.1 (ADVAN13). Baseline characteristics from Thoueille 2024 Table 1."
  )

  ini({
    # =====================================================================
    # All point estimates are from Thoueille 2024 Table 2 ('Final
    # population PK parameter estimates of cabotegravir with their
    # bootstrap evaluations', p. 6 / 1455). BSV and IOV are reported as
    # CV% calculated via sqrt(exp(omega^2) - 1) (Table 2 footnote a), so
    # each variance is encoded as log(1 + CV^2).
    # =====================================================================

    # --- Structural absorption and disposition ---------------------------
    lka_oral <- fixed(log(1.12)); label("First-order absorption rate constant for oral administration (1/h)") # Table 2 'k a-oral (h-1) 1.12 FIX'; Methods 'fixed to 1.12 h-1 based on preliminary model development, in accordance with the published value'
    lka_im   <- log(0.00102);     label("First-order absorption rate constant for long-acting intramuscular injection at male BMI 25.2 kg/m^2 (1/h)") # Table 2 'k a-LA (h-1) 0.00102 (RSE 3%)', bootstrap median 0.00102 [0.000939-0.00111]
    lvc      <- log(7.44);        label("Apparent volume of distribution (L)") # Table 2 'V (L) 7.44 (RSE 12%)', bootstrap median 7.43 [6.04-9.29]
    lcl      <- log(0.201);       label("Apparent clearance at body weight 78 kg (L/h)") # Table 2 'CL (L/h) 0.201 (RSE 2%)', bootstrap median 0.200 [0.192-0.209]

    # --- Covariate effects -----------------------------------------------
    cov_sexf_ka_im <- -0.405; label("Fractional change in intramuscular absorption rate constant for females (unitless)") # Table 2 'theta Female -0.405 (RSE 13%)', bootstrap median -0.405 [-0.541 to -0.254]
    cov_bmi_ka_im  <- -0.999; label("Linear fractional slope of BMI on intramuscular absorption rate constant, reference 25.2 kg/m^2 (unitless)") # Table 2 'theta BMI -0.999 (RSE 20%)', bootstrap median -0.999 [-1.410 to -0.455]
    cov_wt_cl      <-  0.460; label("Allometric power exponent of body weight on clearance, reference 78 kg (unitless)") # Table 2 'theta Bodyweight 0.460 (RSE 27%)', bootstrap median 0.460 [0.198-0.717]

    # --- Between-subject variability -------------------------------------
    # Table 2 footnote a: CV% = sqrt(exp(omega^2) - 1), so omega^2 = log(1 + CV^2).
    etalka_im ~ 0.132894 # Table 2 'omega ka-LA (CV%) 37.7 (RSE 10%)', bootstrap 36.9 [26.3-48.4]: log(1 + 0.377^2) = 0.132894; shrinkage 37%
    etalvc    ~ 0.765088 # Table 2 'omega V (CV%) 107.2 (RSE 14%)', bootstrap 106.0 [75.7-129.0]: log(1 + 1.072^2) = 0.765088
    etalcl    ~ 0.063478 # Table 2 'omega CL (CV%) 25.6 (RSE 7%)', bootstrap 25.2 [20.7-29.2]: log(1 + 0.256^2) = 0.063478

    # --- Inter-occasion variability on clearance (i.m. phase only) -------
    # Methods: up to 6 injection occasions sharing a single estimated
    # variance (omega_IOV = 27.1% CV -> log(1 + 0.271^2) = 0.070869).
    # Occasions 2-6 are fixed to the estimated occasion-1 variance.
    etaiov_cl_1 ~ 0.070869        # Table 2 'omega IOV (CV%) 27.1 (RSE 8%)', bootstrap 27.0 [21.6-31.8]: log(1 + 0.271^2) = 0.070869
    etaiov_cl_2 ~ fixed(0.070869) # shared IOV variance across i.m. occasion 2 (Methods 'maximum of six occasions')
    etaiov_cl_3 ~ fixed(0.070869) # shared IOV variance across i.m. occasion 3
    etaiov_cl_4 ~ fixed(0.070869) # shared IOV variance across i.m. occasion 4
    etaiov_cl_5 ~ fixed(0.070869) # shared IOV variance across i.m. occasion 5
    etaiov_cl_6 ~ fixed(0.070869) # shared IOV variance across i.m. occasion 6

    # --- Residual error (route-specific) ---------------------------------
    propSd_Cc_oral <- 0.114; label("Proportional residual standard deviation for oral observations (fraction)") # Table 2 'sigma prop-oral (CV%) 11.4 (RSE 23%)', bootstrap 11.4 [7.0-19.6]
    propSd_Cc_im   <- 0.204; label("Proportional residual standard deviation for intramuscular observations (fraction)") # Table 2 'sigma prop-LA (CV%) 20.4 (RSE 10%)', bootstrap 20.4 [17.4-23.7]
    addSd_Cc_im    <- 194;   label("Additive residual standard deviation for intramuscular observations (ng/mL)") # Table 2 'sigma add-LA (ng/mL) 194 (RSE 13%)', bootstrap 192 [149-232]
  })

  model({
    # 1. Occasion decomposition for inter-occasion variability on CL
    #    (active during intramuscular administration only, ROUTE_ORAL == 0,
    #    per Thoueille 2024 Methods 'Base and covariate models').
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    oc6 <- (OCC == 6)
    iov_cl <- (1 - ROUTE_ORAL) * (
      oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2 + oc3 * etaiov_cl_3 +
      oc4 * etaiov_cl_4 + oc5 * etaiov_cl_5 + oc6 * etaiov_cl_6
    )

    # 2. Individual PK parameters (Thoueille 2024 Results p. 4 and Table 2)
    ka_oral <- exp(lka_oral)
    ka_im <- exp(lka_im + etalka_im) *
      (1 + cov_sexf_ka_im * SEXF) *
      (1 + cov_bmi_ka_im * (BMI - 25.2) / 25.2)
    vc <- exp(lvc + etalvc)
    cl <- exp(lcl + etalcl + iov_cl) * (WT / 78)^cov_wt_cl

    # 3. Micro-constant
    kel <- cl / vc

    # 4. ODE system (Thoueille 2024 Figure 1)
    d/dt(depot_oral) <- -ka_oral * depot_oral
    d/dt(depot_im)   <- -ka_im * depot_im
    d/dt(central)    <- ka_oral * depot_oral + ka_im * depot_im - kel * central

    # 5. Observation and route-specific residual error.
    #    Dose is in mg and vc is in L, so central / vc is mg/L; multiplying
    #    by 1000 yields ng/mL. Oral observations carry proportional error
    #    only (ruvAdd = 0 when ROUTE_ORAL = 1); intramuscular observations
    #    carry combined proportional + additive error.
    Cc <- 1000 * central / vc
    ruvProp <- propSd_Cc_oral * ROUTE_ORAL + propSd_Cc_im * (1 - ROUTE_ORAL)
    ruvAdd  <- addSd_Cc_im * (1 - ROUTE_ORAL)
    Cc ~ add(ruvAdd) + prop(ruvProp)
  })
}
