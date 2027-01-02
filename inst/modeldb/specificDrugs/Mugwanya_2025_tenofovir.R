Mugwanya_2025_tenofovir <- function() {
  description <- paste(
    "One-compartment population PK model for intracellular tenofovir diphosphate",
    "(TFV-DP) in dried blood spots (DBS, 3-mm punch, 70:30 methanol:water",
    "extraction) after directly observed oral emtricitabine/tenofovir disoproxil",
    "fumarate (F/TDF 200/300 mg) PrEP at 2, 4 or 7 doses per week in Kenyan",
    "cisgender women without HIV (Mugwanya 2025). TFV-DP accumulates to a",
    "steady-state asymptote proportional to the weekly dose count (about 208",
    "fmol/punch per weekly dose) and declines with a first-order half-life of",
    "17.5 days. Each 300 mg TDF tablet is a bolus into the single DBS",
    "compartment; the asymptote is encoded as an apparent clearance",
    "(Css = dose rate / CL)."
  )
  reference <- paste(
    "Mugwanya KK, Saina M, Mugo NR, MaWhinney S, Morrow M, Schaafsma TT,",
    "Donnell D, Glidden DV, Ngure K, Brown CE, Rechkina EA, Chohan BH, Wu L,",
    "Hill E, Koome E, Akelo N, Mbaire S, Morrison SA, Kibatha M, Njeru I,",
    "Muriithi M, Coppinger C, Bushman L, Baeten JM, Anderson PL. Adherence",
    "thresholds for emtricitabine-tenofovir disoproxil fumarate preexposure",
    "prophylaxis against HIV acquisition in cisgender women: A randomized",
    "directly observed dosing study. PLoS Med. 2025;22(9):e1004732.",
    "doi:10.1371/journal.pmed.1004732"
  )
  vignette <- "Mugwanya_2025_tenofovir"
  units <- list(time = "day", dosing = "mg", concentration = "fmol/punch")

  # The single state carries TFV-DP in TDF-dose-equivalent amount (mg of TDF);
  # Cc = central / vc converts it to fmol of TFV-DP per 3-mm DBS punch.
  compartmentData <- list(
    central = list(analyte = "tenofovir diphosphate", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight at screening",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in a separate b-spline mixed-effects regression of log TFV-DP (S1 Table: -0.75% per kg, 95% CI -1.58% to 0.10%, p = 0.087); not retained and not part of the one-compartment model.",
      source_name = "Weight"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in the S1 Table regression (-1.92% per year, p = 0.20); not retained.",
      source_name = "Age"
    ),
    HCT = list(
      description = "Hematocrit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in the S1 Table regression (+0.98% per percentage point, p = 0.51); not retained.",
      source_name = "Hematocrit"
    ),
    CRCL = list(
      description = "Creatinine clearance (Cockcroft-Gault)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Cockcroft-Gault, raw mL/min (not BSA-normalised; the CGCL alias of CRCL). Screened in the S1 Table regression (+0.05% per mL/min, p = 0.50); not retained.",
      source_name = "Creatinine Clearance"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 53L,
    n_studies = 1L,
    age_range = "18-30 years (eligibility); median 22 (IQR 20-25) years",
    weight_range = "median 57 (IQR 53.0-65.5) kg",
    sex_female_pct = 100,
    race_ethnicity = "Black African (Kenya); not tabulated by race",
    disease_state = "Healthy cisgender women without HIV, not pregnant or breastfeeding, at low HIV risk; creatinine clearance >= 60 mL/min (median 132 mL/min)",
    dose_range = "One F/TDF 200/300 mg tablet (Truvada) 2 (Mon, Tue), 4 (Mon, Tue, Thu, Fri) or 7 days per week for 8 weeks, directly observed; washout sampling 1-8 weeks after the last dose",
    regions = "Kenya (KEMRI Thika)",
    notes = "54 women randomized 1:1:1 (18 per arm; NCT05057858); 53 contributed DBS data to the population PK analysis (Table 4 footnote). 49 were fully evaluable. Hematocrit median 41%."
  )

  ini({
    # Steady-state asymptote (Table 4, fitted median per arm, fmol/punch):
    # 1457 (7 doses/week), 832 (4), 416 (2) -- 208.1, 208.0 and 208.0 per
    # weekly dose, so the asymptote is proportional to the weekly dose count.
    # With Css = dose rate / CL (protocol S2 File, Statistical considerations),
    # one 300 mg TDF tablet per day giving 1457 fmol/punch implies
    # CL = 300 / 1457 = 0.2059 (mg/day)/(fmol/punch).
    lcl <- log(300 / 1457); label("Apparent clearance of DBS TFV-DP; TDF dose rate per unit steady-state DBS TFV-DP ((mg/day)/(fmol/punch))") # Table 4: asymptote 1457 fmol/punch at 7 doses/week of 300 mg TDF

    # Mean TFV-DP half-life in DBS 17.5 days (95% CI 16.7-18.4), Results and
    # Figure 5 annotation 'Half-Life=17.5 (16.7, 18.4)'; kel = log(2) / 17.5.
    lkel <- log(log(2) / 17.5); label("First-order elimination rate constant of TFV-DP from DBS (1/day)") # Results / Fig 5: half-life 17.5 days

    # Between-subject variability of the asymptote. Table 4 gives quartiles
    # 1106-1808 (7/wk), 631-1033 (4/wk), 316-516 (2/wk), computed from a normal
    # random effect (footnote: 'assumes normal distribution for parameter
    # estimates'). Half-IQR / (0.67449 * median) = 351 / (0.67449 * 1457) =
    # 0.357, identical in all three arms. Encoded log-normal on CL with the
    # same CV: omega^2 = log(1 + 0.357^2) = 0.1201.
    etalcl ~ 0.1201 # Table 4 quartiles: CV 35.7% of the asymptote

    # Residual error was estimated but not reported (Table 4 footnote: the
    # quartiles 'ignore within (residual)' variability).
    propSd <- fixed(0); label("Proportional residual error; not reported in the source (fraction)") # not reported
  })

  model({
    cl <- exp(lcl + etalcl)
    kel <- exp(lkel)
    vc <- cl / kel

    d/dt(central) <- -kel * central

    # TFV-DP in DBS (fmol/punch, 70:30 extraction)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
