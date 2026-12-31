Olivares_2025_piperacillin_tazobactam_microbiota <- function() {
  description <- paste(
    "QSP. Olivares 2025 semi-mechanistic model of the impact of",
    "piperacillin/tazobactam on gut bacterial diversity in healthy adults.",
    "Piperacillin (unsuffixed parent) and tazobactam (_taz suffix) each have",
    "a two-compartment plasma PK model feeding a four-compartment intestinal",
    "transit chain to a fecal compartment. The free fecal piperacillin",
    "concentration drives an indirect-response model increasing the loss of",
    "the Shannon diversity index; the beta-lactamase inhibitor tazobactam is",
    "assumed to have no effect on diversity. An optional activated-charcoal",
    "arm (DAV132) adsorbs fecal drug and is inert unless charcoal is dosed.",
    "Rate constants are per hour (see vignette Errata). Time in hours;",
    "plasma concentration in ug/mL, fecal concentration in ug/g, diversity",
    "in Shannon units.",
    sep = " "
  )
  reference <- paste(
    "Olivares C, Favier A, Khoudour N, Corbel T, Ferreira S, de Gunzburg J,",
    "Andremont A, Guedj J, Burdet C (2025). A modelling framework to",
    "characterize the impact of antibiotics on the gut microbiota diversity.",
    "Gut Microbes 17(1):2442523. doi:10.1080/19490976.2024.2442523.",
    "PMCID: PMC12931723. Structure from Supplementary Text S3; piperacillin",
    "and tazobactam estimates from Supplementary Table S3; shared",
    "pharmacodynamic estimates from Supplementary Table S4. The DAV132",
    "activated-charcoal sub-model is fixed from Khoudour et al. (reference 12",
    "of the paper).",
    sep = " "
  )
  vignette <- "Olivares_2025_gut_microbiota"
  dosing <- c("central", "central_taz", "dav_transit1")

  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list()

  paper_specific_compartments <- c(
    "feces",
    "feces_taz",
    "dav_transit1",
    "dav_transit2",
    "dav_transit3",
    "charcoal",
    "SI"
  )
  paper_specific_parameters <- c(
    "lk_adsorption_charcoal",
    "lk_adsorption_charcoal_tazobactam",
    "lkcharc",
    "lkct_taz",
    "lkt_dav"
  )

  compartmentData <- list(
    central = list(analyte = "piperacillin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "piperacillin", units = "mg", specimen = "plasma", verified = TRUE),
    transit1 = list(analyte = "piperacillin", units = "mg", specimen = "not applicable", verified = TRUE),
    transit2 = list(analyte = "piperacillin", units = "mg", specimen = "not applicable", verified = TRUE),
    transit3 = list(analyte = "piperacillin", units = "mg", specimen = "not applicable", verified = TRUE),
    transit4 = list(analyte = "piperacillin", units = "mg", specimen = "not applicable", verified = TRUE),
    feces = list(analyte = "piperacillin", units = "mg", specimen = "faeces", verified = TRUE),
    central_taz = list(analyte = "tazobactam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_taz = list(analyte = "tazobactam", units = "mg", specimen = "plasma", verified = TRUE),
    transit1_taz = list(analyte = "tazobactam", units = "mg", specimen = "not applicable", verified = TRUE),
    transit2_taz = list(analyte = "tazobactam", units = "mg", specimen = "not applicable", verified = TRUE),
    transit3_taz = list(analyte = "tazobactam", units = "mg", specimen = "not applicable", verified = TRUE),
    transit4_taz = list(analyte = "tazobactam", units = "mg", specimen = "not applicable", verified = TRUE),
    feces_taz = list(analyte = "tazobactam", units = "mg", specimen = "faeces", verified = TRUE),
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
    n_subjects = 37L,
    n_studies = 1L,
    age_range = "18-60 years",
    age_median = "36 years",
    weight_range = "49-95 kg",
    weight_median = "71.6 kg",
    sex_female_pct = 47.1,
    disease_state = "healthy adult volunteers (DAV-132-CL1006 phase 1 trial)",
    dose_range = "piperacillin/tazobactam 4 g/0.5 g IV every 8 h for 5 days",
    regions = "France",
    notes = paste(
      "Piperacillin/tazobactam arm of the 121-subject modelling analysis (37",
      "subjects). No demographic covariate was retained in the final model.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Piperacillin PK (Supplementary Table S3, unsuffixed parent). Rate
    # constants are per hour (supplement labels 'day-1'; see vignette
    # Errata). IIV standard deviations entered as variances.
    # ------------------------------------------------------------------
    lvc <- log(8.88); label("Piperacillin central volume of distribution (L)")  # Table S3 V_PIP = 8.88 (3.4%)
    lkel <- log(1.28); label("Piperacillin extraintestinal elimination rate from central (1/h)")  # Table S3 ke_PIP = 1.28 (5.4%)
    lk12 <- log(0.69); label("Piperacillin central-to-peripheral transfer rate (1/h)")  # Table S3 k12_PIP = 0.69 (19.2%)
    lk21 <- log(1.36); label("Piperacillin peripheral-to-central transfer rate (1/h)")  # Table S3 k21_PIP = 1.36 (12.7%)
    lk_central_transit1 <- log(0.01); label("Piperacillin central-to-intestinal-tract elimination rate (1/h)")  # Table S3 kct_PIP = 0.01 (123.6%)
    lktr_intestine <- log(0.29); label("Piperacillin inter-transit rate between intestinal compartments (1/h)")  # Table S3 kt_PIP = 0.29 (29.6%)
    lkfeces <- log(0.65); label("Piperacillin elimination rate from the lower intestinal tract (1/h)")  # Table S3 kf_PIP = 0.65 (144%)
    lk_adsorption_charcoal <- log(0.32); label("Piperacillin adsorption rate onto charcoal (1/(mg*h))")  # Table S3 kad_PIP = 0.32 (246.4%)

    # Tazobactam PK (Supplementary Table S3, _taz suffix)
    lvc_taz <- log(9.02); label("Tazobactam central volume of distribution (L)")  # Table S3 V_TZB = 9.02 (3.2%)
    lkel_tazobactam <- log(1.19); label("Tazobactam extraintestinal elimination rate from central (1/h)")  # Table S3 ke_TZB = 1.19 (4.9%)
    lk12_taz <- log(0.82); label("Tazobactam central-to-peripheral transfer rate (1/h)")  # Table S3 k12_TZB = 0.82 (13%)
    lk21_taz <- log(1.53); label("Tazobactam peripheral-to-central transfer rate (1/h)")  # Table S3 k21_TZB = 1.53 (8.4%)
    lkct_taz <- log(0.0043); label("Tazobactam central-to-intestinal-tract elimination rate (1/h)")  # Table S3 kct_TZB = 0.0043 (44.1%)
    lktr_intestine_tazobactam <- log(0.43); label("Tazobactam inter-transit rate between intestinal compartments (1/h)")  # Table S3 kt_TZB = 0.43 (26.2%)
    lkfeces_taz <- log(0.41); label("Tazobactam elimination rate from the lower intestinal tract (1/h)")  # Table S3 kf_TZB = 0.41 (46.7%)
    lk_adsorption_charcoal_tazobactam <- log(0.00032); label("Tazobactam adsorption rate onto charcoal (1/(mg*h))")  # Table S3 kad_TZB = 0.00032 (81.9%)

    # DAV132 activated-charcoal sub-model, fixed from Khoudour et al.
    lkt_dav <- fixed(log(0.102)); label("DAV132 transit delivery rate (1/h)")  # Table S3 kt_DAV132 = 0.102 (fixed)
    lkcharc <- fixed(log(0.046)); label("Activated-charcoal elimination rate (1/h)")  # Table S3 kcharc = 0.046 (fixed)

    # Shannon-index indirect-response model (Supplementary Table S4; piperacillin effect)
    lrbase <- log(4.70); label("Baseline Shannon diversity index (unitless)")  # Table S4 SI0 = 4.70 (1.2%)
    lkout <- log(0.0096); label("First-order loss rate of the Shannon index (1/h)")  # Table S4 kout_S = 0.0096 (10.5%)
    lemax <- log(0.78); label("Maximal fractional increase of the Shannon-index loss rate (fraction)")  # Table S4 Emax_PIP = 0.78 (1%)
    lec50 <- log(6.68); label("Fecal piperacillin concentration for half-maximal effect (ug/g)")  # Table S4 EC50_PIP = 6.68 (122.8%)

    # IIV (exponential; variance = reported SD^2). Piperacillin and
    # tazobactam central volumes had IIV fixed to 0 (no eta on vc / vc_taz).
    etalkel ~ 0.0676  # Table S3 SD(ke_PIP) = 0.26 (13%)
    etalk12 ~ 0.1764  # Table S3 SD(k12_PIP) = 0.42 (23.8%)
    etalk21 ~ 0.3136  # Table S3 SD(k21_PIP) = 0.56 (17.1%)
    etalk_central_transit1 ~ 3.3124  # Table S3 SD(kct_PIP) = 1.82 (62.7%)
    etalktr_intestine ~ 1.1664  # Table S3 SD(kt_PIP) = 1.08 (22%)
    etalkfeces ~ 3.3489  # Table S3 SD(kf_PIP) = 1.83 (54.8%)
    etalk_adsorption_charcoal ~ 76.5625  # Table S3 SD(kad_PIP) = 8.75 (25.4%)
    etalkel_tazobactam ~ 0.0576  # Table S3 SD(ke_TZB) = 0.24 (13%)
    etalk12_taz ~ 0.1444  # Table S3 SD(k12_TZB) = 0.38 (23.1%)
    etalk21_taz ~ 0.16  # Table S3 SD(k21_TZB) = 0.40 (19.7%)
    etalkct_taz ~ 1.4161  # Table S3 SD(kct_TZB) = 1.19 (37.4%)
    etalktr_intestine_tazobactam ~ 1.8225  # Table S3 SD(kt_TZB) = 1.35 (15.7%)
    etalkfeces_taz ~ 2.1609  # Table S3 SD(kf_TZB) = 1.47 (31.3%)
    etalk_adsorption_charcoal_tazobactam ~ 7.8961  # Table S3 SD(kad_TZB) = 2.81 (29%)
    etalrbase ~ 0.0121  # Table S4 SD(SI0) = 0.11 (8.4%)
    etalkout ~ 0.1521  # Table S4 SD(kout_S) = 0.39 (27.9%)
    etalec50 ~ 31.2481  # Table S4 SD(EC50_PIP) = 5.59 (20.1%)

    # Residual error
    addSd <- 0.10; label("Additive residual error, plasma piperacillin (ug/mL)")  # Table S3 sigma_inter,c_PIP = 0.10 (14.5%)
    propSd <- 0.24; label("Proportional residual error, plasma piperacillin (fraction)")  # Table S3 sigma_slope,c_PIP = 0.24 (3.6%)
    propSd_Cf <- 0.74; label("Proportional residual error, fecal piperacillin (fraction)")  # Table S3 sigma_slope,f_PIP = 0.74 (6.8%)
    propSd_taz <- 0.25; label("Proportional residual error, plasma tazobactam (fraction)")  # Table S3 sigma_slope,c_TZB = 0.25 (2.9%)
    propSd_Cf_taz <- 0.70; label("Proportional residual error, fecal tazobactam (fraction)")  # Table S3 sigma_slope,f_TZB = 0.70 (7%)
    addSd_SI <- 0.55; label("Additive residual error, Shannon index (unitless)")  # Table S4 sigma_inter,S = 0.55 (2.8%)
  })

  model({
    Pf <- 200  # fecal weight (g), fixed (Methods); Cf = amount(mg) * 1000 / Pf -> ug/g

    # Piperacillin individual parameters (no IIV on vc)
    vc <- exp(lvc)
    kel <- exp(lkel + etalkel)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    k_central_transit1 <- exp(lk_central_transit1 + etalk_central_transit1)
    ktr_intestine <- exp(lktr_intestine + etalktr_intestine)
    kfeces <- exp(lkfeces + etalkfeces)
    k_adsorption_charcoal <- exp(lk_adsorption_charcoal + etalk_adsorption_charcoal)

    # Tazobactam individual parameters (no IIV on vc_taz)
    vc_taz <- exp(lvc_taz)
    kel_tazobactam <- exp(lkel_tazobactam + etalkel_tazobactam)
    k12_taz <- exp(lk12_taz + etalk12_taz)
    k21_taz <- exp(lk21_taz + etalk21_taz)
    kct_taz <- exp(lkct_taz + etalkct_taz)
    ktr_intestine_tazobactam <- exp(lktr_intestine_tazobactam + etalktr_intestine_tazobactam)
    kfeces_taz <- exp(lkfeces_taz + etalkfeces_taz)
    k_adsorption_charcoal_tazobactam <- exp(lk_adsorption_charcoal_tazobactam + etalk_adsorption_charcoal_tazobactam)

    # Shared / PD parameters
    kt_dav <- exp(lkt_dav)
    kcharc <- exp(lkcharc)
    rbase <- exp(lrbase + etalrbase)
    kout <- exp(lkout + etalkout)
    emax <- exp(lemax)
    ec50 <- exp(lec50 + etalec50)

    # Piperacillin disposition and intestinal transit to feces (4 transit)
    d/dt(central) <- k21 * peripheral1 - (kel + k12 + k_central_transit1) * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(transit1) <- k_central_transit1 * central - ktr_intestine * transit1
    d/dt(transit2) <- ktr_intestine * transit1 - ktr_intestine * transit2
    d/dt(transit3) <- ktr_intestine * transit2 - ktr_intestine * transit3
    d/dt(transit4) <- ktr_intestine * transit3 - ktr_intestine * transit4
    d/dt(feces) <- ktr_intestine * transit4 - kfeces * feces - k_adsorption_charcoal * charcoal * feces

    # Tazobactam disposition and intestinal transit to feces (4 transit)
    d/dt(central_taz) <- k21_taz * peripheral1_taz - (kel_tazobactam + k12_taz + kct_taz) * central_taz
    d/dt(peripheral1_taz) <- k12_taz * central_taz - k21_taz * peripheral1_taz
    d/dt(transit1_taz) <- kct_taz * central_taz - ktr_intestine_tazobactam * transit1_taz
    d/dt(transit2_taz) <- ktr_intestine_tazobactam * transit1_taz - ktr_intestine_tazobactam * transit2_taz
    d/dt(transit3_taz) <- ktr_intestine_tazobactam * transit2_taz - ktr_intestine_tazobactam * transit3_taz
    d/dt(transit4_taz) <- ktr_intestine_tazobactam * transit3_taz - ktr_intestine_tazobactam * transit4_taz
    d/dt(feces_taz) <- ktr_intestine_tazobactam * transit4_taz - kfeces_taz * feces_taz - k_adsorption_charcoal_tazobactam * charcoal * feces_taz

    # DAV132 activated-charcoal delivery and elimination (inert unless dosed)
    d/dt(dav_transit1) <- -kt_dav * dav_transit1
    d/dt(dav_transit2) <- kt_dav * dav_transit1 - kt_dav * dav_transit2
    d/dt(dav_transit3) <- kt_dav * dav_transit2 - kt_dav * dav_transit3
    d/dt(charcoal) <- kt_dav * dav_transit3 - kcharc * charcoal

    # Concentrations
    Cc <- central / vc
    Cf <- feces * 1000 / Pf
    Cc_taz <- central_taz / vc_taz
    Cf_taz <- feces_taz * 1000 / Pf

    # Shannon-index indirect response (piperacillin fecal concentration only)
    kout_drug <- kout * (1 + emax * Cf / (ec50 + Cf))
    d/dt(SI) <- rbase * kout - kout_drug * SI
    SI(0) <- rbase

    Cc ~ add(addSd) + prop(propSd)
    Cf ~ prop(propSd_Cf)
    Cc_taz ~ prop(propSd_taz)
    Cf_taz ~ prop(propSd_Cf_taz)
    SI ~ add(addSd_SI)
  })
}
