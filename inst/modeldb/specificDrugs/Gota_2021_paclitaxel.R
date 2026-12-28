Gota_2021_paclitaxel <- function() {
  description <- "Three-compartment population PK model for intravenous paclitaxel (175 mg/m^2 3-h infusion) in women with early breast cancer, with Michaelis-Menten elimination, saturable distribution to the first peripheral compartment, linear distribution to the second, allometric body weight on the maximal elimination rate, and a two-subpopulation mixture on the central volume"
  reference <- paste(
    "Gota V, Kavathiya K, Doshi K, Gurjar M, Damodaran S, Patil A, Bonda A,",
    "Nookala M, Gupta S. Effect of body mass index on pharmacokinetics of",
    "paclitaxel in patients with early breast cancer. Cancer Med.",
    "2021;10(9):3068-3075. doi:10.1002/cam4.3865.",
    sep = " "
  )
  vignette <- "Gota_2021_paclitaxel"
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  # States follow Appendix S1 $MODEL: A(1) CENTRAL, A(2) PERI1 (saturable
  # uptake), A(3) PERI2 (linear). The A(4) AUC accumulator is not carried.
  compartmentData <- list(
    central = list(analyte = "paclitaxel", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "paclitaxel", units = "umol", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "paclitaxel", units = "umol", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of the maximal elimination rate only,",
        "VMEL = THETA(2) * (WT/70)^0.75 in the Appendix S1 control stream",
        "($PK). Reference weight 70 kg and exponent 0.75 are fixed constants",
        "in that code. Study mean 58.53 +/- 11.63 kg (Table 1).",
        sep = " "
      ),
      source_name = "WT"
    ),
    MIX_HIGH_VC = list(
      description = "Latent mixture-model class indicator: 1 = high-central-volume subpopulation (V1 = 23.9 L), 0 = typical subpopulation (V1 = 5.35 L)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (typical-V1 majority class, 82.7% of the source cohort)",
      notes = paste(
        "Not a measured covariate: the class is the NONMEM $MIX assignment",
        "(Appendix S1, NSPOP = 2; MIXNUM = 1 gives V1 = THETA(1), otherwise",
        "THETA(10)). MIX_HIGH_VC = as.integer(MIXNUM == 1). P(MIXNUM = 1) =",
        "THETA(11) = 0.173 (Table 2 'Population with V1 (% of total population)'",
        "= 17.3, RSE 44%; Results: '17.3% of the population having a V1 of",
        "23.9 L'). The authors found no relation of the class with weight, BMI",
        "or BSA. For population simulation draw MIX_HIGH_VC ~ Bernoulli(0.173)",
        "per subject; for a typical subject set MIX_HIGH_VC = 0.",
        sep = " "
      ),
      source_name = "MIXNUM"
    )
  )

  covariatesDataExcluded <- list(
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Study stratifier (normal 18.5-24.9 vs overweight/obese >= 25 kg/m^2); not tested in the population PK model (Results: 'no covariates were tested for significance in this model'). Its relation with exposure was assessed only by post hoc correlation with individual AUC.",
      source_name = "BMI"
    ),
    BSA = list(
      description = "Body surface area (Mosteller)",
      units = "m^2",
      type = "continuous",
      notes = "Used for dosing (175 mg/m^2) and in the post hoc AUC correlation only; not a covariate in the population PK model.",
      source_name = "BSA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 36,
    n_studies = 1,
    n_observations = 252,
    age_range = "33-69 years (median 45.5)",
    weight_range = "mean 58.53 +/- 11.63 kg (normal BMI 49.89 +/- 6.61; overweight/obese 67.17 +/- 8.75)",
    bmi_range = "18.6-24.6 kg/m^2 (normal, n = 18) and 25.6-32.5 kg/m^2 (overweight/obese, n = 18)",
    bsa_range = "mean 1.44 +/- 0.11 m^2 (normal) and 1.69 +/- 0.14 m^2 (overweight/obese)",
    sex_female_pct = 100,
    race_ethnicity = "Indian (single centre, Tata Memorial Centre, Mumbai)",
    disease_state = "early breast cancer (stage II-III) receiving adjuvant or neoadjuvant paclitaxel",
    dose_range = "175 mg/m^2 as a 3-h intravenous infusion every 3 weeks (mean dose 271.64 +/- 28.99 mg); first cycle sampled",
    regions = "India",
    notes = paste(
      "Prospective open-label PK study (CTRI/2015/09/006193) with two BMI",
      "cohorts matched for age, serum albumin and bilirubin by minimization.",
      "Seven sparse samples per subject from pre-dose to 18-24 h after the",
      "start of infusion (Methods; Table 1).",
      sep = " "
    )
  )

  ini({
    # Structural parameters: final estimates from Gota 2021 Table 2; structure
    # and parameterization from the Appendix S1 NONMEM control stream.
    lvc_mix1 <- log(23.9); label("Central volume V1, high-volume subpopulation (MIXNUM = 1) (L)") # Table 2 'V1: Population 1 (L)' = 23.9 (RSE 22%); THETA(1)
    lvc_mix2 <- log(5.35); label("Central volume V1, typical subpopulation (MIXNUM = 2) (L)") # Table 2 'V1: Population 2 (L)' = 5.35 (RSE 9%); THETA(10)
    lvmax_el <- log(26.7); label("Maximal elimination rate VMEL at 70 kg (umol/h)") # Table 2 'VM Elimination' = 26.7 (RSE 26%); THETA(2)
    lkm_el <- log(0.412); label("Concentration at half VMEL, KMEL (umol/L)") # Table 2 'KM Elimination (umol/L)' = 0.412 (RSE 54%); THETA(3)
    lvmax_tr <- log(569); label("Maximal transport rate VMT to peripheral1 (umol/h)") # Table 2 'VM Distribution' = 569 (RSE 67%); THETA(4)
    lkm_tr <- log(0.216); label("Concentration at half VMT, KMT (umol/L)") # Table 2 'KM Distribution (umol/L)' = 0.216 (RSE 24%); THETA(5)
    lk21 <- log(3.8); label("First-order rate constant peripheral1 to central, K21 (1/h)") # Table 2 'K21 (/h)' = 3.8 (RSE 70%); THETA(7)
    lq2 <- log(5.59); label("Intercompartmental clearance central to peripheral2, Q3 (L/h)") # Table 2 'Q3 (ml/h)' = 5.59 (RSE 12%); THETA(8); used with V1 in L in the code, so L/h
    lvp2 <- log(43.4); label("Volume of peripheral2, V3 (L)") # Table 2 'V3 (L)' = 43.4 (RSE 26%); THETA(6)

    cov_wt_vmax_el <- fixed(0.75); label("Allometric exponent of (WT/70) on VMEL (unitless)") # Appendix S1 $PK: VMELPOP=THETA(2)*(WT/70)**0.75

    # BSV reported as % (Table 2); converted with omega^2 = log(1 + CV^2).
    etalvmax_el ~ log(1 + 0.29^2) # Table 2 'VM Elimination' BSV 29%; ETA(1)
    etalvmax_tr ~ log(1 + 0.25^2) # Table 2 'VM Distribution' BSV 25%; ETA(2)
    etalk21 ~ log(1 + 0.295^2) # Table 2 'K21' BSV 29.5%; ETA(3)

    # Y = IPRED*(1 + EPS(1)*W) with SIGMA 1 FIX, so W = THETA(9) is the SD.
    propSd <- 0.29; label("Proportional residual error (fraction)") # Table 2 'Residual Error (%)' = 29 (RSE 6%); THETA(9)
  })
  model({
    # Mixture on V1 ($MIX, NSPOP = 2); MIX_HIGH_VC = 1 is NONMEM MIXNUM = 1.
    vc <- exp(lvc_mix1) * MIX_HIGH_VC + exp(lvc_mix2) * (1 - MIX_HIGH_VC)
    vmax_el <- exp(lvmax_el + etalvmax_el) * (WT / 70)^cov_wt_vmax_el
    km_el <- exp(lkm_el)
    vmax_tr <- exp(lvmax_tr + etalvmax_tr)
    km_tr <- exp(lkm_tr)
    k21 <- exp(lk21 + etalk21)
    q2 <- exp(lq2)
    vp2 <- exp(lvp2)

    k13 <- q2 / vc
    k31 <- q2 / vp2

    Cc <- central / vc

    d/dt(central) <- k21 * peripheral1 + k31 * peripheral2 - k13 * central -
      vmax_tr * Cc / (km_tr + Cc) - vmax_el * Cc / (km_el + Cc)
    d/dt(peripheral1) <- vmax_tr * Cc / (km_tr + Cc) - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    Cc ~ prop(propSd)
  })
}
