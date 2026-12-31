Kitagawa_2021_camostat <- function() {
  description <- "Two-compartment population PK model for GBPA (4-(4-guanidinobenzoyloxy)phenylacetic acid), the active metabolite of oral camostat mesylate, in healthy Japanese adult men (Kitagawa 2021). Camostat is converted to GBPA so rapidly that the dose, expressed as its GBPA base equivalent, enters a first-order absorption depot with a lag time. Food effects: dosing after a meal lowers ka (x0.0807) and relative bioavailability (x0.527); dosing 30 min before a meal lowers relative bioavailability by the same factor (x0.527) only; dosing 1 h before a meal is not different from fasted. Inter-occasion variability on ka and bioavailability, no between-subject variability, and proportional residual error."
  reference <- paste(
    "Kitagawa J, Arai H, Iida H, Mukai J, Furukawa K, Ohtsu S, Nakade S,",
    "Hikima T, Haranaka M, Uemura N. A phase I study of high dose camostat",
    "mesylate in healthy adults provides a rationale to repurpose the TMPRSS2",
    "inhibitor for the treatment of COVID-19. Clin Transl Sci.",
    "2021;14(5):1967. doi:10.1111/cts.13052.",
    "Estimates are Table 2; the model structure and the coding of the",
    "food-effect levels follow the NONMEM control stream of Data S2.",
    sep = " "
  )
  vignette <- "Kitagawa_2021_camostat"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    FED = list(
      description = "Dose taken after a meal (1) vs fasted or before a meal (0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted, 30 min before a meal, or 1 h before a meal)",
      notes = "Per-dose-record. Kitagawa 2021 Data S2 FOOD = 1 ('after a meal'; cohort 1 daytime doses on days 1 and 3-9). Multiplies ka by 0.0807 and relative bioavailability by 0.527 (Table 2). Mutually exclusive with MEAL_DELAY_30MIN. The paper does not report meal composition or the meal-to-dose interval.",
      source_name = "FOOD"
    ),
    MEAL_DELAY_30MIN = list(
      description = "Dose taken about 30 min before the start of a meal (1) vs fasted, after a meal, or 1 h before a meal (0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted, after a meal, or 1 h before a meal)",
      notes = "Per-dose-record. Kitagawa 2021 Data S2 FOOD = 2 ('30 min before a meal'; cohort 2 morning, midday and evening doses on day 1). Multiplies relative bioavailability by 0.527, the same estimate as FED, and leaves ka unchanged (Table 2, ka effect 1.0 FIXED). Dosing 1 h before a meal (FOOD = 3; cohort 2 daytime doses on days 3-9) had both effects fixed to 1, so those records carry MEAL_DELAY_30MIN = 0 and FED = 0, like fasted doses.",
      source_name = "FOOD"
    ),
    OCC = list(
      description = "Occasion index for the inter-occasion variability on ka and bioavailability",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a -- selects the inter-occasion random-effect slot",
      notes = "The paper does not define an occasion. Data S2 carries an OCC column and three inter-occasion etas per parameter, matching the three intensive PK sampling days of the multiple-dose study (days 1, 3 and 9); each sampling day, with the doses given on it, is taken as one occasion (the single-dose study has one). Decomposed in model() into the three occasion indicators of Data S2 ($ABBR REPLACE ETA(OCC_KA) = ETA(9,10,11)); records with OCC outside 1-3 carry no inter-occasion deviation.",
      source_name = "OCC"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "camostat mesylate (as GBPA base equivalent)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(analyte = "GBPA", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "GBPA", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 2L,
    n_observations = 419L,
    age_range = "18-45 years (eligibility of the multiple-dose study); mean (SD) 27.2 (5.3) years",
    weight_range = "mean (SD) 63.59 (6.20) kg; BMI 18.0-25.0 kg/m^2 (eligibility)",
    sex_female_pct = 0,
    race_ethnicity = c(Japanese = 100),
    disease_state = "Healthy adult men",
    dose_range = "Camostat mesylate 600 mg four times daily (09:00, 13:00, 17:00, 21:00) on day 1 and days 3-9 (multiple-dose study, 14 subjects, two cohorts of 7), and single doses of 200 or 600 mg fasted (previous single-dose study, 5 per dose)",
    regions = "Japan",
    notes = "Pooled GBPA plasma concentrations: 372 from 14 subjects in the Kitagawa 2021 multiple-dose study and 47 from 10 subjects in an earlier single-dose study (Kitagawa 2021 reference 14). Demographics (Results, Study population) are for the 14 multiple-dose subjects only. Cohort 1: day-1 morning dose fasted, other daytime doses after a meal; cohort 2: day-1 daytime doses 30 min before a meal, days 3-9 daytime doses 1 h before a meal; night doses fasted in both. Estimated with NONMEM 7.4.1 FOCE-I."
  )

  ini({
    lka <- log(5.91); label("First-order absorption rate constant, fasted (1/h)") # Kitagawa 2021 Table 2: KA = 5.91 /h (RSE 49.2%)
    lcl <- log(680); label("Apparent clearance of GBPA (L/h)") # Kitagawa 2021 Table 2: CL = 680 L/h (RSE 9.78%)
    lvc <- log(904); label("Apparent central volume of distribution of GBPA (L)") # Kitagawa 2021 Table 2: V2/F = 904 L (RSE 8.83%)
    lq <- log(25.6); label("Apparent intercompartmental clearance (L/h)") # Kitagawa 2021 Table 2: Q = 25.6 L/h (RSE 15%)
    lvp <- log(151); label("Apparent peripheral volume of distribution (L)") # Kitagawa 2021 Table 2: V3/F = 151 L (RSE 19.9%)
    ltlag <- log(0.319); label("Absorption lag time (h)") # Kitagawa 2021 Table 2: Lag time = 0.319 h (RSE 2.39%)

    cov_fed_ka <- 0.0807; label("Multiplicative effect of dosing after a meal on ka (unitless)") # Kitagawa 2021 Table 2: food effect on KA, Fed = 0.0807 (RSE 42.9%); 30 min and 1 h before a meal 1.0 FIXED
    cov_fed_fdepot <- 0.527; label("Multiplicative effect of dosing after a meal or 30 min before a meal on relative bioavailability (unitless)") # Kitagawa 2021 Table 2: food effect on FA, Fed and 30 min before a meal = 0.527 (RSE 9.17%), one shared estimate; 1 h before a meal 1.0 FIXED

    # Inter-occasion variances are the Data S2 $OMEGA entries; Table 2 reports
    # them as sqrt(omega^2) labelled %CV (sqrt(1.10) = 105%, sqrt(0.128) = 35.8%).
    # Three occasion slots per parameter sharing one variance, as in Data S2
    # (ETA(9,10,11) on KA, ETA(12,13,14) on F1); slots 2 and 3 are fixed to the
    # slot-1 variance (NONMEM SAME). No between-subject variability was
    # retained (Data S2 BSV omegas 0 FIXED); the ALAG1 IOV slots are 0 FIXED.
    etaiov_ka_1 ~ 1.10 # Kitagawa 2021 Table 2: IOV on KA 105 %CV; Data S2 omega^2 1.10
    etaiov_ka_2 ~ fixed(1.10) # same variance as occasion 1
    etaiov_ka_3 ~ fixed(1.10) # same variance as occasion 1
    etaiov_fdepot_1 ~ 0.128 # Kitagawa 2021 Table 2: IOV on FA 35.8 %CV; Data S2 omega^2 0.128
    etaiov_fdepot_2 ~ fixed(0.128) # same variance as occasion 1
    etaiov_fdepot_3 ~ fixed(0.128) # same variance as occasion 1

    propSd <- 0.39; label("Proportional residual error (fraction)") # Kitagawa 2021 Table 2: proportional residual error 0.39; Data S2 THETA(1) CVPRED = 0.39, additive SDPRED 0 FIXED
  })

  model({
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2 + oc3 * etaiov_ka_3
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 + oc3 * etaiov_fdepot_3

    ka <- exp(lka + iov_ka) * cov_fed_ka^FED
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    tlag <- exp(ltlag)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # FED and MEAL_DELAY_30MIN are mutually exclusive and share one estimate
    # (Data S2: COVFA = THETA(12) for FOOD = 1 and FOOD = 2).
    fdepot <- exp(iov_fdepot) * cov_fed_fdepot^(FED + MEAL_DELAY_30MIN)

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot
    alag(depot) <- tlag

    # Dose in mg GBPA base equivalent; mg/L * 1000 = ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
