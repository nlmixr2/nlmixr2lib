GarciaGarcia_2016_interferonGamma <- function() {
  description <- paste(
    "Integrated PK-PD model for interferon gamma given intramuscularly as",
    "the co-formulation CIGB-128-A (interferon alfa-2b plus interferon gamma)",
    "to healthy adult men (Garcia-Garcia 2016), with the whole response of",
    "each marker attributed to interferon gamma. PK (Model V): one",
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
    "are fixed to zero. Dose is in ug of interferon gamma protein."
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
    depot = list(analyte = "interferon gamma", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "interferon gamma", units = "ug", specimen = "serum", verified = TRUE),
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
    # PK, Model V (Table 1). Values: Table 3 'IFN gamma' Mean column,
    # mean of the nine individual estimates.
    ltk0 <- log(2.66); label("Duration of zero-order absorption Tk0 (h)") # Table 3 Tk0 = 2.66 h (95% CI 2.08-3.23)
    lka <- log(0.42); label("First-order absorption rate constant after Tk0, ka (1/h)") # Table 3 ka = 0.42 1/h (0.25-0.58)
    logitfr_zo <- log(0.15 / (1 - 0.15)); label("Logit of the dose fraction absorbed zero-order, F (unitless)") # Table 3 F = 0.15 (0.15-0.15); logit-normal per Methods 'Data analysis'
    lvc <- log(118); label("Central volume of distribution V (L)") # Table 3 V = 118 L (21-214)
    lkel <- log(0.09); label("First-order elimination rate constant k (1/h)") # Table 3 k = 0.09 1/h (0.08-0.09)

    # PD, Table 6 'IFN gamma' Mean column. Smax is a unitless multiplier
    # on kin (Methods equation c). Table 6 prints the unit of every kin as
    # 'h-1'; from equation c it is the marker's unit per hour.
    lkin_neopterin <- log(0.03); label("Neopterin zero-order production rate kin (ng/mL/h)") # Table 6 Neopterin kin = 0.03 (0.026-0.034)
    lkout_neopterin <- log(0.0247); label("Neopterin first-order loss rate kout (1/h)") # Table 6 Neopterin kout = 0.0247 (0.0247-0.0248)
    lemax_neopterin <- log(16.7); label("Neopterin maximum stimulation factor Smax (unitless)") # Table 6 Neopterin Smax = 16.7 (15.8-17.6)
    lec50_neopterin <- log(19.5); label("Neopterin half-maximal interferon concentration SC50 (pg/mL)") # Table 6 Neopterin SC50 = 19.5 pg/mL (13.8-25.3)

    lkin_b2m <- log(0.04); label("Beta2-microglobulin zero-order production rate kin (ug/mL/h)") # Table 6 beta2-microglobulin kin = 0.04 (0.033-0.038)
    lkout_b2m <- log(0.0194); label("Beta2-microglobulin first-order loss rate kout (1/h)") # Table 6 beta2-microglobulin kout = 0.0194 (0.0190-0.0198)
    lemax_b2m <- log(4.5); label("Beta2-microglobulin maximum stimulation factor Smax (unitless)") # Table 6 beta2-microglobulin Smax = 4.5 (3.81-5.1)
    lec50_b2m <- log(76.4); label("Beta2-microglobulin half-maximal interferon concentration SC50 (pg/mL)") # Table 6 beta2-microglobulin SC50 = 76.4 pg/mL (37.2-115.7)

    lrbase_oas <- log(762); label("2'-5' OAS1 initial response level S0 (ng/mL)") # Table 6 2'-5' OAS S0 = 762 ng/mL (721-803)
    lkin_oas <- log(237); label("2'-5' OAS1 zero-order production rate kin (ng/mL/h)") # Table 6 2'-5' OAS kin = 237 (188-285)
    lkout_oas <- log(17.7); label("2'-5' OAS1 first-order loss rate kout (1/h)") # Table 6 2'-5' OAS kout = 17.7 (6.2-29.1)
    lemax_oas <- log(104); label("2'-5' OAS1 maximum stimulation factor Smax (unitless)") # Table 6 2'-5' OAS Smax = 104 (39-169)
    lec50_oas <- log(730); label("2'-5' OAS1 half-maximal interferon concentration SC50 (pg/mL)") # Table 6 2'-5' OAS SC50 = 730 pg/mL (394-1066)

    lrbase_temp <- log(36.2); label("Body temperature initial response level S0 (degC)") # Table 6 Body temperature S0 = 36.2 degC (36.0-36.2)
    lkin_temp <- log(0.851); label("Body temperature zero-order production rate kin (degC/h)") # Table 6 Body temperature kin = 0.851 (0.848-0.855)
    lkout_temp <- log(1.021); label("Body temperature first-order loss rate kout (1/h)") # Table 6 Body temperature kout = 1.021 (1.021-1.021)
    lemax_temp <- log(7.2); label("Body temperature maximum stimulation factor Smax (unitless)") # Table 6 Body temperature Smax = 7.2 (6.7-7.6)
    lec50_temp <- log(374); label("Body temperature half-maximal interferon concentration SC50 (pg/mL)") # Table 6 Body temperature SC50 = 374 pg/mL (254-493)

    # IIV: log-normal on every parameter and logit-normal on F (Methods
    # 'Data analysis'); no omega is reported anywhere, so each is fixed to 0.
    etaltk0 ~ fixed(0) # not reported
    etalka ~ fixed(0) # not reported
    etalogitfr_zo ~ fixed(0) # not reported
    etalvc ~ fixed(0) # not reported
    etalkel ~ fixed(0) # not reported

    # Residual error: 'combined observational modeling' for the PK (Methods
    # 'Data analysis'); no a or b value, and no PD error model, is reported.
    addSd <- fixed(0); label("Additive residual SD for interferon gamma, not reported (pg/mL)") # Methods 'combined' error model; value not reported
    propSd <- fixed(0); label("Proportional residual SD for interferon gamma, not reported (fraction)") # Methods 'combined' error model; value not reported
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
