Polepally_2014_lamotrigine <- function() {
  description <- paste0(
    "Steady-state infusion population PK model for oral lamotrigine ",
    "characterizing apparent oral clearance (CL/F) changes before pregnancy, ",
    "during gestation, and postpartum in women with epilepsy and/or ",
    "psychiatric disorders (Polepally 2014; n = 60 women, 64 pregnancies, ",
    "600 plasma/serum concentrations). Because sparse observational data ",
    "did not allow estimation of volume of distribution, steady-state ",
    "concentrations are modeled algebraically as C_obs = (DOSE_LTG_MGD / 24) ",
    "/ (CL/F). Baseline preconception CL/F (2.16 L/h; BSV 40.6% CV) increases ",
    "linearly with gestational age (EGA) via a two-subpopulation NONMEM ",
    "$MIXTURE model: 77% of women (MIX_LOW_CL_SLOPE = 0, Population I) show ",
    "a steep slope of 0.118 L/h/week (reaching 6.88 L/h at 40 weeks, +219%), ",
    "whereas 23% (MIX_LOW_CL_SLOPE = 1, Population II) show a minimal slope ",
    "of 0.0115 L/h/week (reaching 2.62 L/h at 40 weeks, +21.3%), with shared ",
    "exponential BSV of 43.0% CV on the slope. Following delivery (TPP > 0), ",
    "the pregnancy-induced clearance elevation at delivery (DeltaCL_DEL = ",
    "slope_i * EGA_DELIVERY) decays monoexponentially toward baseline with ",
    "first-order rate constant cl_tpp_kdes = 1.27 1/week (half-life 0.55 ",
    "weeks). Residual unexplained variability is proportional (45.7% CV)."
  )
  reference <- paste(
    "Polepally AR, Pennell PB, Brundage RC, Stowe ZN, Newport DJ, Viguera AC,",
    "Ritchie JC, Birnbaum AK. Model-based lamotrigine clearance changes during",
    "pregnancy: clinical implication. Ann Clin Transl Neurol. 2014;1(2):99-106.",
    "doi:10.1002/acn3.29. PMID: 24883336. PMCID: PMC4038031.",
    sep = " "
  )
  vignette <- "Polepally_2014_lamotrigine"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    DOSE_LTG_MGD = list(
      description = "Total daily oral lamotrigine dose (summed over 24 h)",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Enters the steady-state infusion relation (Eq. 1): ",
        "C_obs = (DOSE_LTG_MGD / 24) / (CL/F), yielding concentration in ",
        "mg/L (= ug/mL) when CL/F is in L/h. Results: daily doses ranged ",
        "50-1400 mg/day across the perinatal period; 73% of subjects were ",
        "prescribed twice-daily dosing."
      ),
      source_name = "Dose Rate (total daily dose / 24 h)"
    ),
    EGA = list(
      description = "Maternal estimated gestational age during pregnancy",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Time-varying across pregnancy; drives the linear gestational ",
        "clearance increment slope_i * max(EGA, 0) while TPP == 0 (Table 3). ",
        "Preconception visits (EGA <= 0, TPP == 0) evaluate to baseline CLBL. ",
        "Set EGA = 0 on postpartum visits (TPP > 0), where gestational age at ",
        "delivery is supplied via EGA_DELIVERY. Table 2 strata: preconception ",
        "(GA < 0), TM1 (0 < GA <= 14), TM2 (14 < GA <= 28), TM3 ",
        "(28 < GA < delivery)."
      ),
      source_name = "GA"
    ),
    EGA_DELIVERY = list(
      description = "Maternal gestational age at delivery",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Time-fixed per pregnancy (delivery shown at 40 weeks in Figure 1 and ",
        "Discussion). Anchors DeltaCL_DEL = slope_i * EGA_DELIVERY ('CL/F ",
        "change from baseline to delivery', Table 3) in the postpartum ",
        "monoexponential decay branch when TPP > 0. Set to 0 for nonpregnant ",
        "subjects; unused while TPP == 0."
      ),
      source_name = "GA (at delivery)"
    ),
    TPP = list(
      description = "Time elapsed since delivery (postpartum weeks)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Time-varying after delivery. Set to 0 during preconception and ",
        "pregnancy; TPP > 0 activates the postpartum monoexponential decay ",
        "CL/F = DeltaCL_DEL * exp(-cl_tpp_kdes * TPP) + CLBL (Table 3). ",
        "Table 2 postpartum sampling window: delivery to 70 weeks postpartum."
      ),
      source_name = "PPW"
    ),
    MIX_LOW_CL_SLOPE = list(
      description = "Latent mixture-model subpopulation indicator for low gestational-age CL/F slope",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Population I majority subpopulation, 77%, steep slope 0.118 L/h/week)",
      notes = paste0(
        "Time-fixed per subject latent class from the NONMEM $MIXTURE block ",
        "(conserved across repeat pregnancies in the same woman). 1 = ",
        "Population II minority subpopulation with minimal gestational CL/F ",
        "slope (Table 4: mixing fraction = 0.23, 34.1% RSE, bootstrap median ",
        "0.25 [0.09, 0.617]; Slope2 = 0.0115 L/h/week); 0 = Population I ",
        "majority subpopulation (77%; Slope1 = 0.118 L/h/week). Baseline CLBL ",
        "and postpartum decay rate cl_tpp_kdes are shared across both classes. ",
        "For population simulations of pregnant women, draw ",
        "MIX_LOW_CL_SLOPE ~ Bernoulli(0.23)."
      ),
      source_name = "Population II / Mixing fraction (population II)"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Maternal body weight",
      units = "kg",
      type = "continuous",
      notes = paste0(
        "Tested as a body-size covariate on CL/F (chi-square, alpha = 0.05, ",
        "df = 1); not retained (P > 0.05; Methods, Results, Discussion). ",
        "Table 1 baseline mean +/- SD: 64.3 +/- 12.7 kg; Table 2 stage means: ",
        "PC 68.9, TM1 66.1, TM2 71.5, TM3 75.5, PP 69.9 kg."
      )
    ),
    BMI = list(
      description = "Maternal body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = paste0(
        "Tested as a body-size covariate on CL/F (chi-square, alpha = 0.05, ",
        "df = 1); not retained (P > 0.05; Methods, Results). Table 1 baseline ",
        "mean +/- SD: 23.9 +/- 4.9 kg/m^2; Table 2 stage means: PC 26.0, ",
        "TM1 24.5, TM2 27.1, TM3 28.1, PP 25.8 kg/m^2."
      )
    ),
    AGE = list(
      description = "Maternal age",
      units = "years",
      type = "continuous",
      notes = paste0(
        "Tested on CL/F (chi-square, alpha = 0.05, df = 1); not retained ",
        "(P > 0.05; Methods, Results, Discussion). Table 1 mean +/- SD: ",
        "31.1 +/- 5.5 years (range 17-42 years in Discussion)."
      )
    ),
    DIS_EPILEPSY = list(
      description = "Clinical indication indicator (epilepsy vs non-epilepsy psychiatric disorder)",
      units = "(binary)",
      type = "binary",
      notes = paste0(
        "Tested on CL/F (chi-square, alpha = 0.05, df = 1); not retained ",
        "(P > 0.05; Methods, Results, Discussion). Table 1: 42 epilepsy / ",
        "18 non-epilepsy subjects (43 epilepsy / 21 non-epilepsy pregnancies; ",
        "2 comorbid epilepsy and psychiatric illness)."
      )
    ),
    RACE_WHITE = list(
      description = "White race indicator",
      units = "(binary)",
      type = "binary",
      notes = "Race tested on CL/F (chi-square, alpha = 0.05, df = 1); not retained (P > 0.05). Table 1: 44/60 White."
    ),
    RACE_BLACK = list(
      description = "Black race indicator",
      units = "(binary)",
      type = "binary",
      notes = "Race tested on CL/F (chi-square, alpha = 0.05, df = 1); not retained (P > 0.05). Table 1: 10/60 Black."
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator",
      units = "(binary)",
      type = "binary",
      notes = "Race tested on CL/F (chi-square, alpha = 0.05, df = 1); not retained (P > 0.05). Table 1: 4/60 Asian."
    ),
    RACE_AMIND = list(
      description = "Native American race indicator",
      units = "(binary)",
      type = "binary",
      notes = "Race tested on CL/F (chi-square, alpha = 0.05, df = 1); not retained (P > 0.05). Table 1: 2/60 Native American."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 60L,
    n_studies = 1L,
    n_pregnancies = 64L,
    n_observations = paste0(
      "600 total plasma/serum lamotrigine concentrations ",
      "(35 preconception, 88 TM1, 139 TM2, 161 TM3, 177 postpartum; ",
      "4 observations excluded for missing dose)"
    ),
    age_range = "17-42 years (mean 31.1 +/- 5.5 years; inclusion >= 17 years)",
    weight_range = paste0(
      "baseline mean 64.3 +/- 12.7 kg ",
      "(PC 68.9 +/- 14.4, TM1 66.1 +/- 11.6, TM2 71.5 +/- 14.4, ",
      "TM3 75.5 +/- 13.2, PP 69.9 +/- 15.4 kg)"
    ),
    height_range = "mean 1.65 +/- 0.06 m",
    bmi_range = paste0(
      "baseline mean 23.9 +/- 4.9 kg/m^2 ",
      "(PC 26.0 +/- 5.0, TM1 24.5 +/- 4.5, TM2 27.1 +/- 6.0, ",
      "TM3 28.1 +/- 5.0, PP 25.8 +/- 5.7 kg/m^2)"
    ),
    sex_female_pct = 100,
    race_ethnicity = c(White = 73.3, Black = 16.7, Asian = 6.7, Native_American = 3.3),
    disease_state = paste0(
      "Women receiving lamotrigine for epilepsy (42 women, 43 pregnancies), ",
      "a psychiatric disorder (mostly bipolar; 18 non-epilepsy women, ",
      "19 psychiatric-only pregnancies), or both (2 comorbid pregnancies), ",
      "who were pregnant or planning pregnancy"
    ),
    dose_range = "50-1400 mg/day oral lamotrigine (73% twice-daily dosing); monotherapy or without interacting medications",
    ga_range = "Preconception (GA < 0 weeks) through delivery (~40 weeks) and up to 70 weeks postpartum",
    regions = "United States (Emory University Women's Epilepsy and Women's Mental Health Programs, Atlanta, GA)",
    assay = "Validated HPLC-UV total plasma/serum lamotrigine assay (Chromsystems, Munich, Germany); LLOQ 0.25 ug/mL, ULOQ 20 ug/mL, intra-/inter-assay CV < 12.5%",
    notes = paste0(
      "Polepally 2014 Tables 1 and 2. Ethnicity: 57 Non-Hispanic (95.0%), ",
      "3 Hispanic (5.0%). Four women contributed two pregnancies each and ",
      "were treated as independent subjects due to long intervals between ",
      "pregnancies; each repeat pregnancy fell into the same mixture ",
      "subpopulation both times."
    )
  )

  ini({
    # Structural PK parameters -- Polepally 2014 Table 3 and Table 4
    lcl <- log(2.16); label("Baseline preconception apparent oral clearance CLBL (L/h)") # Table 4 'CLBL (L/h)' = 2.16 (6.4% RSE; bootstrap median 2.14 [1.90, 2.47])
    cov_ega_cl_mix1 <- 0.118; label("Gestational-age slope of CL/F in Population I majority subpopulation (L/h/week)") # Table 4 'Slope1 (L/h per week)' = 0.118 (11.4% RSE; bootstrap median 0.117 [0.067, 0.155])
    cov_ega_cl_mix2 <- 0.0115; label("Gestational-age slope of CL/F in Population II minority subpopulation (L/h/week)") # Table 4 'Slope2 (L/h per week)' = 0.0115 (53.0% RSE; bootstrap median 0.0115 [0.0012, 0.0872])
    lcl_tpp_kdes <- log(1.27); label("First-order postpartum CL/F decay rate constant k (1/week)") # Table 4 'k (1/week)' = 1.27 (10.5% RSE; bootstrap median 1.29 [1.09, 4.54]; t1/2 = 0.55 weeks)

    # Inter-individual variability -- Polepally 2014 Table 4 and Supplement Eq. 1
    # Exponential IIV: theta_i = TVtheta * exp(eta_i); omega^2 = log(1 + CV^2)
    etalcl ~ log(1 + 0.406^2) # Table 4 'BSV in CLBL (% CV)' = 40.6 (bootstrap median 39.6); omega^2 = 0.1526
    etacov_ega_cl ~ log(1 + 0.430^2) # Table 4 'BSV in slope (% CV)' = 43.0 (bootstrap median 40.0); shared across subpopulations, omega^2 = 0.1697

    # Residual unexplained variability -- Polepally 2014 Table 4 and Supplement Eq. 2
    propSd <- 0.457; label("Proportional residual unexplained variability (fraction)") # Table 4 'RUV (% CV)' = 45.7 (bootstrap median 45.5); Supplement Eq. 2 proportional error model
  })

  model({
    # 1. Baseline preconception apparent oral clearance (L/h)
    cl_bl <- exp(lcl + etalcl)

    # 2. Subpopulation gestational-age CL/F slope (L/h/week) with shared exponential BSV
    #    Population I (77%, MIX_LOW_CL_SLOPE = 0): 0.118 L/h/week
    #    Population II (23%, MIX_LOW_CL_SLOPE = 1): 0.0115 L/h/week
    slope_pop <- ifelse(MIX_LOW_CL_SLOPE == 1, cov_ega_cl_mix2, cov_ega_cl_mix1)
    slope_i <- slope_pop * exp(etacov_ega_cl)

    # 3. Postpartum first-order CL/F decay rate constant (1/week)
    cl_tpp_kdes <- exp(lcl_tpp_kdes)

    # 4. Perinatal apparent oral clearance CL/F (L/h) -- Table 3
    #    Preconception (EGA <= 0, TPP == 0): CL/F = CLBL
    #    Pregnant (EGA > 0, TPP == 0):       CL/F = CLBL + Slope_i * EGA
    #    Postpartum (TPP > 0):               CL/F = CLBL + (Slope_i * EGA_DELIVERY) * exp(-k * TPP)
    cl_preg <- ifelse(
      TPP > 0,
      slope_i * EGA_DELIVERY * exp(-cl_tpp_kdes * TPP),
      slope_i * max(EGA, 0)
    )
    cl <- cl_bl + cl_preg

    # 5. Steady-state infusion concentration (Eq. 1):
    #    C_obs = (DOSE_LTG_MGD / 24) / (CL/F); (mg/h) / (L/h) = mg/L = ug/mL
    Cc <- (DOSE_LTG_MGD / 24) / cl
    Cc ~ prop(propSd)
  })
}
