Lacampagne_2026_amoxicillin_pig <- function() {
  description <- paste(
    "Preclinical (pig). Two-compartment population pharmacokinetic model with",
    "first-order oral absorption for amoxicillin in post-weaning piglets",
    "(Lacampagne 2026), fitted in Monolix to a 10 mg/kg oral bolus and a",
    "10 mg/kg intravenous bolus given to the same nine piglets. All parameters",
    "are expressed per kg body weight (clearances in L/h/kg, volumes in L/kg,",
    "doses and amounts in mg/kg); no covariate was retained. Absolute oral",
    "bioavailability is logit-normal. Lacampagne 2026 used the model to",
    "simulate exposure from medicated drinking water by treating every",
    "recorded drink as an oral bolus into the depot, then derived",
    "AUC24h/MIC probabilities of target attainment for five porcine",
    "respiratory pathogens; the residual-error model was not reported and is",
    "fixed at zero."
  )
  reference <- paste(
    "Lacampagne M, Herve G, Claustre L, Jourdannaud N, Lacroix MZ, Roques BB",
    "(2026). Predicted PK/PD inadequacy of amoxicillin delivered in drinking",
    "water against respiratory pathogens in post-weaning piglets: can",
    "time-restricted dosing improve animals' exposure and potential treatment",
    "efficacy? Vet Anim Sci 33:100698. doi:10.1016/j.vas.2026.100698"
  )
  vignette <- "Lacampagne_2026_amoxicillin"
  units <- list(time = "h", dosing = "mg/kg", concentration = "mg/L")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "amoxicillin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "amoxicillin", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "amoxicillin", units = "mg/kg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "pig (Danbred x Duroc crossbred, post-weaning)",
    n_subjects = 9,
    n_studies = 1,
    age_range = "4 weeks on arrival, dosed after a 1.5-week acclimatisation; IV leg in week 4 of the study",
    weight_range = "weekly mean (SD) 8.5 (1.8), 12.9 (0.4) and 23.5 (0.9) kg on the oral legs; 27.7 (4.0) kg on the IV leg",
    sex_female_pct = 55.6,
    disease_state = "healthy post-weaning piglets, feed and water ad libitum (no fasting)",
    dose_range = "amoxicillin 10 mg/kg single oral bolus (Cofamox 10, syringe) and 10 mg/kg single IV bolus (ear vein, under anaesthesia)",
    regions = "France (INTHERES, Toulouse)",
    notes = paste(
      "Lacampagne 2026 Section 2.2: nine piglets (four male, five female) in a",
      "3 x 3 crossover, of which only the amoxicillin oral leg is reported; the",
      "three piglets dosed each week had the weekly body weights above. All",
      "nine then received the IV bolus in the fourth week as the reference for",
      "absolute bioavailability. Plasma sampled predose and 0.25-24 h after the",
      "oral dose and 2 min-10 h after the IV dose; LC-MS/MS LOQ 0.01 ug/mL",
      "(values below it censored in Monolix). Body weight, age and sex were",
      "tested as covariates and not retained (Section 2.5). The farm study of",
      "153 piglets (13.4 +/- 1.6 kg, 7 weeks old) given medicated drinking",
      "water was used only to evaluate the model, not to fit it."
    )
  )

  ini({
    # Lacampagne 2026 Table 2 'Mean (CV (%)) population PK parameters', per kg
    # body weight. The parenthesised CV is the between-animal variability
    # (Section 2.6.1 samples log-normal / logit-normal individual parameters
    # from it; Discussion: 'F ... estimated at 25% with a CV of 47%').
    lcl <- log(0.79); label("Clearance per kg body weight (L/h/kg)") # Table 2 'Cl 0.79 (6.9) L/h.kg'
    lvc <- log(0.28); label("Central volume of distribution per kg body weight (L/kg)") # Table 2 'V1 0.28 (3.47) L/kg'
    lq <- log(0.60); label("Intercompartmental clearance per kg body weight (L/h/kg)") # Table 2 'Q 0.60 (11.58) L/h.kg'
    lvp <- log(0.17); label("Peripheral volume of distribution per kg body weight (L/kg)") # Table 2 'V2 0.17 (5.47) L/kg'
    lka <- log(0.41); label("First-order absorption rate constant (1/h)") # Table 2 'Ka 0.41 (29.36) 1/h'
    logitfdepot <- logit(0.25); label("Logit of absolute oral bioavailability (unitless)") # Table 2 'F 25 (47) %'

    # Table 2 prints one CV(%) column that also covers the logit-normal F, for
    # which a coefficient of variation in the natural sense is undefined; the
    # whole column is read as 100 * omega (SD of eta on the transformed scale),
    # so variance = (CV/100)^2. For the log-normal parameters this differs from
    # log(1 + CV^2) by under 1.1 percent relative.
    etalcl ~ 0.004761 # Table 2 Cl CV 6.9%: (6.9/100)^2
    etalvc ~ 0.001204 # Table 2 V1 CV 3.47%: (3.47/100)^2
    etalq ~ 0.013410 # Table 2 Q CV 11.58%: (11.58/100)^2
    etalvp ~ 0.002992 # Table 2 V2 CV 5.47%: (5.47/100)^2
    etalka ~ 0.086201 # Table 2 Ka CV 29.36%: (29.36/100)^2
    etalogitfdepot ~ 0.2209 # Table 2 F CV 47%: (47/100)^2 on the logit scale

    # The residual-error model of the Monolix fit is not reported anywhere in
    # Lacampagne 2026; both components are carried at zero so the model
    # simulates individual predictions.
    propSd <- fixed(0); label("Proportional residual SD; not reported (fraction)") # not reported in Lacampagne 2026
    addSd <- fixed(0); label("Additive residual SD; not reported (mg/L)") # not reported in Lacampagne 2026
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    ka <- exp(lka + etalka)
    fdepot <- expit(logitfdepot + etalogitfdepot)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Lacampagne 2026 Eqs. (1)-(3); the depot is dosed with D and F is applied
    # through f(depot), equivalent to the paper's initial condition D x F.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (k12 + kel) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
