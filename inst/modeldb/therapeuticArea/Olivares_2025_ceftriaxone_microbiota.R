Olivares_2025_ceftriaxone_microbiota <- function() {
  description <- paste(
    "QSP. Olivares 2025 semi-mechanistic model of the impact of ceftriaxone",
    "on gut bacterial diversity in healthy adults. A two-compartment plasma",
    "PK model with first-order extraintestinal elimination feeds a chain of",
    "three intestinal transit compartments draining to a fecal compartment;",
    "the free fecal concentration drives an indirect-response model in which",
    "the antibiotic increases the first-order loss of the Shannon diversity",
    "index. An optional activated-charcoal arm (the adsorbent DAV132) adsorbs",
    "fecal drug and is inert unless charcoal is dosed. Rate constants are per",
    "hour (see vignette Errata). Time in hours; plasma concentration in",
    "ug/mL, fecal concentration in ug/g, diversity in Shannon units.",
    sep = " "
  )
  reference <- paste(
    "Olivares C, Favier A, Khoudour N, Corbel T, Ferreira S, de Gunzburg J,",
    "Andremont A, Guedj J, Burdet C (2025). A modelling framework to",
    "characterize the impact of antibiotics on the gut microbiota diversity.",
    "Gut Microbes 17(1):2442523. doi:10.1080/19490976.2024.2442523.",
    "PMCID: PMC12931723. Structure and ceftriaxone estimates from",
    "Supplementary Text S3 and Supplementary Table S1; shared pharmacodynamic",
    "estimates from Supplementary Table S4. The DAV132 activated-charcoal",
    "sub-model is fixed from Khoudour et al. (reference 12 of the paper).",
    sep = " "
  )
  vignette <- "Olivares_2025_gut_microbiota"
  dosing <- c("central", "dav_transit1")

  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list()

  # Internal intestinal-transit, fecal, activated-charcoal and diversity
  # states are paper-mechanistic and do not map onto a canonical PK role.
  paper_specific_compartments <- c(
    "feces",
    "dav_transit1",
    "dav_transit2",
    "dav_transit3",
    "charcoal",
    "SI"
  )
  paper_specific_parameters <- c("lk_adsorption_charcoal", "lkcharc", "lkt_dav")

  compartmentData <- list(
    central = list(analyte = "ceftriaxone", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ceftriaxone", units = "mg", specimen = "plasma", verified = TRUE),
    transit1 = list(analyte = "ceftriaxone", units = "mg", specimen = "not applicable", verified = TRUE),
    transit2 = list(analyte = "ceftriaxone", units = "mg", specimen = "not applicable", verified = TRUE),
    transit3 = list(analyte = "ceftriaxone", units = "mg", specimen = "not applicable", verified = TRUE),
    feces = list(analyte = "ceftriaxone", units = "mg", specimen = "faeces", verified = TRUE),
    dav_transit1 = list(
      analyte = "DAV132 activated charcoal (delivery transit)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    dav_transit2 = list(
      analyte = "DAV132 activated charcoal (delivery transit)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    dav_transit3 = list(
      analyte = "DAV132 activated charcoal (delivery transit)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    charcoal = list(
      analyte = "DAV132 activated charcoal in the lower intestinal tract",
      units = "mg",
      specimen = "faeces",
      verified = TRUE
    ),
    SI = list(
      analyte = "Shannon bacterial diversity index",
      units = "Shannon unit",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 36L,
    n_studies = 1L,
    age_range = "18-60 years",
    age_median = "36 years",
    weight_range = "49-95 kg",
    weight_median = "71.6 kg",
    sex_female_pct = 47.1,
    disease_state = "healthy adult volunteers (DAV-132-CL1006 phase 1 trial)",
    dose_range = "ceftriaxone 1 g IV every 24 h for 5 days",
    regions = "France",
    notes = paste(
      "Ceftriaxone arm of the 121-subject modelling analysis (36 ceftriaxone",
      "subjects). No demographic covariate was retained in the final model.",
      "Baseline demographics from the Results 'Pharmacokinetic and",
      "pharmacodynamic modeling' paragraph.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Ceftriaxone PK (Supplementary Table S1). Rate constants are per hour
    # (the supplement labels them 'day-1', but ke = 0.17 implies a 4-h
    # plasma half-life, consistent with the 48-h plasma washout and the
    # once-daily regimen; a day basis gives a 4-day half-life, impossible
    # for either -- see vignette Errata). IIV standard deviations are the
    # SD of the exponential random effect, entered here as variances.
    # ------------------------------------------------------------------
    lvc <- log(4.69); label("Central volume of distribution (L)")  # Table S1 V_CRO = 4.69 (r.s.e. 2.4%)
    lkel <- log(0.17); label("Extraintestinal elimination rate from central (1/h)")  # Table S1 ke_CRO = 0.17 (2.3%)
    lk12 <- log(0.53); label("Central-to-peripheral transfer rate (1/h)")  # Table S1 k12_CRO = 0.53 (4.4%)
    lk21 <- log(0.47); label("Peripheral-to-central transfer rate (1/h)")  # Table S1 k21_CRO = 0.47 (3.8%)
    lk_central_transit1 <- log(0.00030); label("Central-to-intestinal-tract elimination rate (1/h)")  # Table S1 kct_CRO = 0.00030 (50.1%)
    lktr_intestine <- log(0.14); label("Inter-transit rate between intestinal compartments (1/h)")  # Table S1 kt_CRO = 0.14 (17.6%)
    lkfeces <- log(0.10); label("Elimination rate from the lower intestinal tract (1/h)")  # Table S1 kf_CRO = 0.10 (18.1%)

    # DAV132 activated-charcoal sub-model, fixed from Khoudour et al.
    # (reference 12). Inert unless charcoal is dosed.
    lkt_dav <- fixed(log(0.102)); label("DAV132 transit delivery rate (1/h)")  # Table S1 kt_DAV132 = 0.102 (fixed)
    lkcharc <- fixed(log(0.046)); label("Activated-charcoal elimination rate (1/h)")  # Table S1 kcharc = 0.046 (fixed)
    lk_adsorption_charcoal <- log(0.000044); label("Ceftriaxone adsorption rate onto charcoal (1/(mg*h))")  # Table S1 kad_CRO = 0.000044 (54.8%)

    # Shannon-index indirect-response model (Supplementary Table S4; SI0 and
    # kout shared across antibiotics, Emax and EC50 ceftriaxone-specific).
    lrbase <- log(4.70); label("Baseline Shannon diversity index (unitless)")  # Table S4 SI0 = 4.70 (1.2%)
    lkout <- log(0.0096); label("First-order loss rate of the Shannon index (1/h)")  # Table S4 kout_S = 0.0096 (10.5%)
    lemax <- log(0.071); label("Maximal fractional increase of the Shannon-index loss rate (fraction)")  # Table S4 Emax_CRO = 0.071 (39.1%)
    lec50 <- log(0.15); label("Fecal concentration for half-maximal effect (ug/g)")  # Table S4 EC50_CRO = 0.15 (18.9%)

    # IIV (exponential; variance = reported SD^2)
    etalvc ~ 0.0144  # Table S1 SD(V_CRO) = 0.12 (15.7%)
    etalkel ~ 0.0121  # Table S1 SD(ke_CRO) = 0.11 (15.7%)
    etalk12 ~ 0.0144  # Table S1 SD(k12_CRO) = 0.12 (37.8%)
    etalk21 ~ 0.0144  # Table S1 SD(k21_CRO) = 0.12 (54.3%)
    etalk_central_transit1 ~ 7.4529  # Table S1 SD(kct_CRO) = 2.73 (13.5%)
    etalktr_intestine ~ 0.7225  # Table S1 SD(kt_CRO) = 0.85 (21.7%)
    etalkfeces ~ 0.1225  # Table S1 SD(kf_CRO) = 0.35 (50.7%)
    etalkt_dav ~ fixed(0.1156)  # Table S1 SD(kt_DAV132) = 0.34, from Khoudour et al.
    etalkcharc ~ fixed(2.0164)  # Table S1 SD(kcharc) = 1.42, from Khoudour et al.
    etalk_adsorption_charcoal ~ 3.4969  # Table S1 SD(kad_CRO) = 1.87 (27.9%)
    etalrbase ~ 0.0121  # Table S4 SD(SI0) = 0.11 (8.4%)
    etalkout ~ 0.1521  # Table S4 SD(kout_S) = 0.39 (27.9%)
    etalemax ~ 1.44  # Table S4 SD(Emax_CRO) = 1.20 (21.9%)

    # Residual error
    propSd <- 0.14; label("Proportional residual error, plasma ceftriaxone (fraction)")  # Table S1 sigma_slope,c_CRO = 0.14 (2.7%)
    propSd_Cf <- 0.61; label("Proportional residual error, fecal ceftriaxone (fraction)")  # Table S1 sigma_slope,f_CRO = 0.61 (5.8%)
    addSd_SI <- 0.55; label("Additive residual error, Shannon index (unitless)")  # Table S4 sigma_inter,S = 0.55 (2.8%)
  })

  model({
    # Fecal weight used to convert fecal drug amount to concentration; fixed
    # to 200 g for every subject (Methods). Cf = amount(mg) * 1000 / 200 g,
    # giving ug/g.
    Pf <- 200

    # Individual parameters
    vc <- exp(lvc + etalvc)
    kel <- exp(lkel + etalkel)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    k_central_transit1 <- exp(lk_central_transit1 + etalk_central_transit1)
    ktr_intestine <- exp(lktr_intestine + etalktr_intestine)
    kfeces <- exp(lkfeces + etalkfeces)
    kt_dav <- exp(lkt_dav + etalkt_dav)
    kcharc <- exp(lkcharc + etalkcharc)
    k_adsorption_charcoal <- exp(lk_adsorption_charcoal + etalk_adsorption_charcoal)
    rbase <- exp(lrbase + etalrbase)
    kout <- exp(lkout + etalkout)
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50)

    # Ceftriaxone disposition and intestinal transit to feces
    d/dt(central) <- k21 * peripheral1 - (kel + k12 + k_central_transit1) * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(transit1) <- k_central_transit1 * central - ktr_intestine * transit1
    d/dt(transit2) <- ktr_intestine * transit1 - ktr_intestine * transit2
    d/dt(transit3) <- ktr_intestine * transit2 - ktr_intestine * transit3
    d/dt(feces) <- ktr_intestine * transit3 - kfeces * feces - k_adsorption_charcoal * charcoal * feces

    # DAV132 activated-charcoal delivery and elimination (inert unless dosed)
    d/dt(dav_transit1) <- -kt_dav * dav_transit1
    d/dt(dav_transit2) <- kt_dav * dav_transit1 - kt_dav * dav_transit2
    d/dt(dav_transit3) <- kt_dav * dav_transit2 - kt_dav * dav_transit3
    d/dt(charcoal) <- kt_dav * dav_transit3 - kcharc * charcoal

    # Concentrations
    Cc <- central / vc
    Cf <- feces * 1000 / Pf

    # Indirect-response model of the Shannon diversity index. At baseline
    # (Cf = 0) the production rate rbase*kout balances loss and SI holds at
    # rbase; the antibiotic increases the loss rate by up to emax.
    kout_drug <- kout * (1 + emax * Cf / (ec50 + Cf))
    d/dt(SI) <- rbase * kout - kout_drug * SI
    SI(0) <- rbase

    Cc ~ prop(propSd)
    Cf ~ prop(propSd_Cf)
    SI ~ add(addSd_SI)
  })
}
