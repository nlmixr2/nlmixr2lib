GarciaGarcia_2016_interferonAlfa2b <- function() {
  description <- paste(
    "Integrated PK-PD model for interferon alfa-2b given intramuscularly as",
    "the co-formulation CIGB-128-A (interferon alfa-2b plus interferon gamma)",
    "to healthy adult men (Garcia-Garcia 2016), with the whole response of",
    "each marker attributed to interferon alfa-2b. PK (Model V): one",
    "compartment with first-order elimination and sequential zero- then",
    "first-order absorption (a fraction F of the dose enters plasma at a",
    "constant rate over Tk0, the remaining 1 - F is absorbed first-order",
    "after Tk0). PD: four independent indirect-response models with",
    "stimulation of production, dR/dt = kin * (1 + Smax * C / (SC50 + C)) -",
    "kout * R, for serum neopterin (ng/mL) and beta2-microglobulin (ug/mL),",
    "whose drive is switched on only after Tk0, and for serum 2'-5'",
    "oligoadenylate synthetase isoform 1 (ng/mL) and body temperature",
    "(degC), which are read as an initial level S0 plus a response that",
    "starts at zero. Typical values are the means of the nine subjects'",
    "individual estimates; IIV and residual error were not reported and",
    "are fixed to zero. Dose is in ug of interferon alfa-2b protein."
  )
  reference <- paste(
    "Garcia-Garcia I, Hernandez-Gonzalez I, Diaz-Machado A, Gonzalez-Delgado CA,",
    "Perez-Rodriguez S, Garcia-Vega Y, Campos-Mojena R, Tuero-Iglesias AD,",
    "Valenzuela-Silva CM, Cruz-Ramirez A, Martin-Trujillo A, Santana-Milian H,",
    "Lopez-Saura PA, Bello-Rivero I, et al.",
    "Pharmacokinetic and pharmacodynamic characterization of a novel",
    "formulation containing co-formulated interferons alpha-2b and gamma in",
    "healthy male volunteers. BMC Pharmacol Toxicol. 2016;17(1):58.",
    "doi:10.1186/s40360-016-0103-8"
  )
  vignette <- "GarciaGarcia_2016_interferons"
  units <- list(time = "h", dosing = "ug", concentration = "pg/mL")

  paper_specific_parameters <- c("ltk0")
  paper_specific_compartments <- c("neopterin", "b2m", "oas_inc", "oas", "temp_inc")

  compartmentData <- list(
    depot = list(analyte = "interferon alfa-2b", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "interferon alfa-2b", units = "ug", specimen = "serum", verified = TRUE),
    neopterin = list(analyte = "neopterin", units = "ng/mL", specimen = "serum", verified = TRUE),
    b2m = list(analyte = "beta2-microglobulin", units = "ug/mL", specimen = "serum", verified = TRUE),
    oas_inc = list(
      analyte = "2'-5' oligoadenylate synthetase isoform 1, increment over S0",
      units = "ng/mL",
      specimen = "serum",
      verified = TRUE
    ),
    temp_inc = list(
      analyte = "body temperature, increment over S0",
      units = "degC",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 9L,
    n_studies = 1L,
    age_range = "23-39 years",
    age_mean = "28 (SD 5) years",
    weight_range = "52-98 kg",
    weight_mean = "71 (SD 16) kg",
    height_range = "162-175 cm",
    sex_female_pct = 0,
    race_ethnicity = "White 66.7%; remainder not itemised.",
    disease_state = "Healthy adult male volunteers.",
    dose_range = "Single intramuscular (gluteal) injection of 24.5 x 10^6 IU CIGB-128-A (21 x 10^6 IU interferon alfa-2b + 3.5 x 10^6 IU interferon gamma; seven vials in 2 mL water for injection), with oral antipyretic cover. The administered protein masses are not reported.",
    regions = "Cuba (National Center for Toxicology, Havana).",
    notes = "Phase I trial RPCEC00000118. Interferon sampled pre-dose and 2-48 h; neopterin, beta2-microglobulin and 2'-5' OAS1 pre-dose and 6-192 h. Monolix 4.3.2; Tables 3 and 6 report arithmetic means and 95% CIs of the nine individual (EBE) estimates, not population estimates."
  )

  ini({
    # PK, Model V (Table 1). Values: Table 3 'IFN alpha-2b' Mean column,
    # mean of the nine individual estimates.
    ltk0 <- log(5.71); label("Duration of zero-order absorption Tk0 (h)") # Table 3 Tk0 = 5.71 h (95% CI 5.55-5.87)
    lka <- log(0.15); label("First-order absorption rate constant after Tk0, ka (1/h)") # Table 3 ka = 0.15 1/h (0.12-0.19)
    logitfr_zo <- log(0.22 / (1 - 0.22)); label("Logit of the dose fraction absorbed zero-order, F (unitless)") # Table 3 F = 0.22 (0.15-0.30); logit-normal per Methods 'Data analysis'
    lvc <- log(38.4); label("Central volume of distribution V (L)") # Table 3 V = 38.4 L (38.4-38.5)
    lkel <- log(0.21); label("First-order elimination rate constant k (1/h)") # Table 3 k = 0.21 1/h (0.18-0.23)

    # PD, Table 6 'IFN alpha-2b' Mean column. Smax is a unitless multiplier
    # on kin (Methods equation c). Table 6 prints the unit of every kin as
    # 'h-1'; from equation c it is the marker's unit per hour.
    lkin_neopterin <- log(0.027); label("Neopterin zero-order production rate kin (ng/mL/h)") # Table 6 Neopterin kin = 0.027 (0.024-0.030)
    lkout_neopterin <- log(0.022); label("Neopterin first-order loss rate kout (1/h)") # Table 6 Neopterin kout = 0.022 (0.022-0.022)
    lemax_neopterin <- log(25.8); label("Neopterin maximum stimulation factor Smax (unitless)") # Table 6 Neopterin Smax = 25.8 (25.2-26.4)
    lec50_neopterin <- log(15.5); label("Neopterin half-maximal interferon concentration SC50 (pg/mL)") # Table 6 Neopterin SC50 = 15.5 pg/mL (14.8-16.1)

    lkin_b2m <- log(0.141); label("Beta2-microglobulin zero-order production rate kin (ug/mL/h)") # Table 6 beta2-microglobulin kin = 0.141 (0.133-0.149)
    lkout_b2m <- log(0.070); label("Beta2-microglobulin first-order loss rate kout (1/h)") # Table 6 beta2-microglobulin kout = 0.070 (0.067-0.073)
    lemax_b2m <- log(1.03); label("Beta2-microglobulin maximum stimulation factor Smax (unitless)") # Table 6 beta2-microglobulin Smax = 1.03 (0.95-1.1)
    lec50_b2m <- log(0.31); label("Beta2-microglobulin half-maximal interferon concentration SC50 (pg/mL)") # Table 6 beta2-microglobulin SC50 = 0.31 pg/mL (0.03-0.58)

    lrbase_oas <- log(33.9); label("2'-5' OAS1 initial response level S0 (ng/mL)") # Table 6 2'-5' OAS S0 = 33.9 ng/mL (14.5-53.3)
    lkin_oas <- log(1990); label("2'-5' OAS1 zero-order production rate kin (ng/mL/h)") # Table 6 2'-5' OAS kin = 1990 (1754-2226)
    lkout_oas <- log(28.20); label("2'-5' OAS1 first-order loss rate kout (1/h)") # Table 6 2'-5' OAS kout = 28.20 (14.21-42.18)
    lemax_oas <- log(25.8); label("2'-5' OAS1 maximum stimulation factor Smax (unitless)") # Table 6 2'-5' OAS Smax = 25.8 (10.6-41.0)
    lec50_oas <- log(419); label("2'-5' OAS1 half-maximal interferon concentration SC50 (pg/mL)") # Table 6 2'-5' OAS SC50 = 419 pg/mL (392-446)

    lrbase_temp <- log(35.9); label("Body temperature initial response level S0 (degC)") # Table 6 Body temperature S0 = 35.9 degC (35.9-35.9)
    lkin_temp <- log(0.864); label("Body temperature zero-order production rate kin (degC/h)") # Table 6 Body temperature kin = 0.864 (0.858-0.870)
    lkout_temp <- log(1.0155); label("Body temperature first-order loss rate kout (1/h)") # Table 6 Body temperature kout = 1.0155 (1.015-1.016)
    lemax_temp <- log(9.7); label("Body temperature maximum stimulation factor Smax (unitless)") # Table 6 Body temperature Smax = 9.7 (9.5-9.8)
    lec50_temp <- log(252); label("Body temperature half-maximal interferon concentration SC50 (pg/mL)") # Table 6 Body temperature SC50 = 252 pg/mL (239-264)

    # IIV: log-normal on every parameter and logit-normal on F (Methods
    # 'Data analysis'); no omega is reported anywhere, so each is fixed to 0.
    etaltk0 ~ fixed(0) # not reported
    etalka ~ fixed(0) # not reported
    etalogitfr_zo ~ fixed(0) # not reported
    etalvc ~ fixed(0) # not reported
    etalkel ~ fixed(0) # not reported

    # Residual error: 'combined observational modeling' for the PK (Methods
    # 'Data analysis'); no a or b value, and no PD error model, is reported.
    addSd <- fixed(0); label("Additive residual SD for interferon alfa-2b, not reported (pg/mL)") # Methods 'combined' error model; value not reported
    propSd <- fixed(0); label("Proportional residual SD for interferon alfa-2b, not reported (fraction)") # Methods 'combined' error model; value not reported
    addSd_neopterin <- fixed(0); label("Additive residual SD for neopterin, not reported (ng/mL)") # not reported
    addSd_b2m <- fixed(0); label("Additive residual SD for beta2-microglobulin, not reported (ug/mL)") # not reported
    addSd_oas <- fixed(0); label("Additive residual SD for 2'-5' OAS1, not reported (ng/mL)") # not reported
    addSd_body_temperature <- fixed(0); label("Additive residual SD for body temperature, not reported (degC)") # not reported
  })

  model({
    tk0 <- exp(ltk0 + etaltk0)
    ka <- exp(lka + etalka)
    fr_zo <- expit(logitfr_zo + etalogitfr_zo)
    vc <- exp(lvc + etalvc)
    kel <- exp(lkel + etalkel)

    # Model V, sequential absorption: fraction fr_zo of the dose enters
    # central at a constant rate over [0, tk0]; the remaining 1 - fr_zo is
    # absorbed first-order from tk0 on. The whole dose is given into depot.
    mtime(tk_switch) <- tk0
    kzero <- fr_zo * podo(depot) / tk0
    if (tad(depot) > tk0) kzero <- 0.0
    ka_eff <- ka
    if (tad(depot) <= tk0) ka_eff <- 0.0

    d/dt(depot) <- -ka_eff * depot - kzero
    d/dt(central) <- ka_eff * depot + kzero - kel * central

    # ug / L = ng/mL; x 1000 gives pg/mL, the unit of the assay and of SC50.
    Cc <- 1000 * central / vc

    # Neopterin and beta2-microglobulin: the stimulation is delayed by Tk0
    # (Methods 'Data analysis'), encoded as a drive that is zero until tk0.
    Cdelay <- 0
    if (tad(depot) > tk0) Cdelay <- Cc

    kin_neopterin <- exp(lkin_neopterin)
    kout_neopterin <- exp(lkout_neopterin)
    emax_neopterin <- exp(lemax_neopterin)
    ec50_neopterin <- exp(lec50_neopterin)
    neopterin(0) <- kin_neopterin / kout_neopterin
    d/dt(neopterin) <- kin_neopterin * (1 + emax_neopterin * Cdelay / (ec50_neopterin + Cdelay)) - kout_neopterin * neopterin

    kin_b2m <- exp(lkin_b2m)
    kout_b2m <- exp(lkout_b2m)
    emax_b2m <- exp(lemax_b2m)
    ec50_b2m <- exp(lec50_b2m)
    b2m(0) <- kin_b2m / kout_b2m
    d/dt(b2m) <- kin_b2m * (1 + emax_b2m * Cdelay / (ec50_b2m + Cdelay)) - kout_b2m * b2m

    # 2'-5' OAS1 and body temperature: no delay; 'initial response level was
    # added' (Methods), read as observed = S0 + R with R(0) = 0.
    rbase_oas <- exp(lrbase_oas)
    kin_oas <- exp(lkin_oas)
    kout_oas <- exp(lkout_oas)
    emax_oas <- exp(lemax_oas)
    ec50_oas <- exp(lec50_oas)
    d/dt(oas_inc) <- kin_oas * (1 + emax_oas * Cc / (ec50_oas + Cc)) - kout_oas * oas_inc
    oas <- rbase_oas + oas_inc

    rbase_temp <- exp(lrbase_temp)
    kin_temp <- exp(lkin_temp)
    kout_temp <- exp(lkout_temp)
    emax_temp <- exp(lemax_temp)
    ec50_temp <- exp(lec50_temp)
    d/dt(temp_inc) <- kin_temp * (1 + emax_temp * Cc / (ec50_temp + Cc)) - kout_temp * temp_inc
    body_temperature <- rbase_temp + temp_inc

    Cc ~ add(addSd) + prop(propSd)
    neopterin ~ add(addSd_neopterin)
    b2m ~ add(addSd_b2m)
    oas ~ add(addSd_oas)
    body_temperature ~ add(addSd_body_temperature)
  })
}
