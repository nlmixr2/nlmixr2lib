Olivares_2025_ceftazidime_avibactam_microbiota <- function() {
  description <- paste(
    "QSP. Olivares 2025 semi-mechanistic model of the impact of",
    "ceftazidime/avibactam on gut bacterial diversity in healthy adults.",
    "Ceftazidime (unsuffixed parent) and avibactam (_avi suffix) each have a",
    "two-compartment plasma PK model feeding a three-compartment intestinal",
    "transit chain to a fecal compartment; the two drugs' central",
    "elimination rates are correlated (rho 0.80). The free fecal ceftazidime",
    "concentration drives an indirect-response model increasing the loss of",
    "the Shannon diversity index; the beta-lactamase inhibitor avibactam is",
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
    "PMCID: PMC12931723. Structure from Supplementary Text S3; ceftazidime",
    "and avibactam estimates from Supplementary Table S2; shared",
    "pharmacodynamic estimates from Supplementary Table S4. The DAV132",
    "activated-charcoal sub-model is fixed from Khoudour et al. (reference 12",
    "of the paper).",
    sep = " "
  )
  vignette <- "Olivares_2025_gut_microbiota"
  dosing <- c("central", "central_avi", "dav_transit1")

  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list()

  paper_specific_compartments <- c(
    "feces",
    "feces_avi",
    "dav_transit1",
    "dav_transit2",
    "dav_transit3",
    "charcoal",
    "SI"
  )
  paper_specific_parameters <- c(
    "k_adsorption_charcoal_avibactam",
    "lk_adsorption_charcoal",
    "lkcharc",
    "lkct_avi",
    "lkt_dav"
  )

  compartmentData <- list(
    central = list(analyte = "ceftazidime", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ceftazidime", units = "mg", specimen = "plasma", verified = TRUE),
    transit1 = list(analyte = "ceftazidime", units = "mg", specimen = "not applicable", verified = TRUE),
    transit2 = list(analyte = "ceftazidime", units = "mg", specimen = "not applicable", verified = TRUE),
    transit3 = list(analyte = "ceftazidime", units = "mg", specimen = "not applicable", verified = TRUE),
    feces = list(analyte = "ceftazidime", units = "mg", specimen = "faeces", verified = TRUE),
    central_avi = list(analyte = "avibactam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_avi = list(analyte = "avibactam", units = "mg", specimen = "plasma", verified = TRUE),
    transit1_avi = list(analyte = "avibactam", units = "mg", specimen = "not applicable", verified = TRUE),
    transit2_avi = list(analyte = "avibactam", units = "mg", specimen = "not applicable", verified = TRUE),
    transit3_avi = list(analyte = "avibactam", units = "mg", specimen = "not applicable", verified = TRUE),
    feces_avi = list(analyte = "avibactam", units = "mg", specimen = "faeces", verified = TRUE),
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
    dose_range = "ceftazidime/avibactam 2 g/0.5 g IV every 8 h for 5 days",
    regions = "France",
    notes = paste(
      "Ceftazidime/avibactam arm of the 121-subject modelling analysis (36",
      "subjects). No demographic covariate was retained in the final model.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Ceftazidime PK (Supplementary Table S2, unsuffixed parent). Rate
    # constants are per hour (supplement labels 'day-1'; see vignette
    # Errata). IIV standard deviations entered as variances.
    # ------------------------------------------------------------------
    lvc <- log(9.67); label("Ceftazidime central volume of distribution (L)")  # Table S2 V_CEF = 9.67 (3.1%)
    lkel <- log(0.64); label("Ceftazidime extraintestinal elimination rate from central (1/h)")  # Table S2 ke_CEF = 0.64 (2.5%)
    lk12 <- log(0.61); label("Ceftazidime central-to-peripheral transfer rate (1/h)")  # Table S2 k12_CEF = 0.61 (3.7%)
    lk21 <- log(0.83); label("Ceftazidime peripheral-to-central transfer rate (1/h)")  # Table S2 k21_CEF = 0.83 (3.2%)
    lk_central_transit1 <- log(0.0017); label("Ceftazidime central-to-intestinal-tract elimination rate (1/h)")  # Table S2 kct_CEF = 0.0017 (42.4%)
    lktr_intestine <- log(0.24); label("Ceftazidime inter-transit rate between intestinal compartments (1/h)")  # Table S2 kt_CEF = 0.24 (28.3%)
    lkfeces <- log(0.086); label("Ceftazidime elimination rate from the lower intestinal tract (1/h)")  # Table S2 kf_CEF = 0.086 (23%)
    lk_adsorption_charcoal <- log(0.00019); label("Ceftazidime adsorption rate onto charcoal (1/(mg*h))")  # Table S2 kad_CEF = 0.00019 (67.5%)

    # Avibactam PK (Supplementary Table S2, _avi suffix)
    lvc_avi <- log(11.28); label("Avibactam central volume of distribution (L)")  # Table S2 V_AVI = 11.28 (5.2%)
    lkel_avibactam <- log(1.00); label("Avibactam extraintestinal elimination rate from central (1/h)")  # Table S2 ke_AVI = 1.00 (3.5%)
    lk12_avi <- fixed(log(0.46)); label("Avibactam central-to-peripheral transfer rate (1/h)")  # Table S2 k12_AVI = 0.46 (reported with 0% r.s.e. and no IIV; encoded as fixed)
    lk21_avi <- log(0.73); label("Avibactam peripheral-to-central transfer rate (1/h)")  # Table S2 k21_AVI = 0.73 (2.8%)
    lkct_avi <- log(0.00054); label("Avibactam central-to-intestinal-tract elimination rate (1/h)")  # Table S2 kct_AVI = 0.00054 (30.1%)
    lktr_intestine_avibactam <- log(0.38); label("Avibactam inter-transit rate between intestinal compartments (1/h)")  # Table S2 kt_AVI = 0.38 (42%)
    lkfeces_avi <- log(0.083); label("Avibactam elimination rate from the lower intestinal tract (1/h)")  # Table S2 kf_AVI = 0.083 (14.9%)
    k_adsorption_charcoal_avibactam <- fixed(0); label("Avibactam adsorption rate onto charcoal (1/(mg*h))")  # Table S2 kad_AVI = 0 (fixed; avibactam poorly adsorbed)

    # DAV132 activated-charcoal sub-model, fixed from Khoudour et al.
    lkt_dav <- fixed(log(0.102)); label("DAV132 transit delivery rate (1/h)")  # Table S2 kt_DAV132 = 0.102 (fixed)
    lkcharc <- fixed(log(0.046)); label("Activated-charcoal elimination rate (1/h)")  # Table S2 kcharc = 0.046 (fixed)

    # Shannon-index indirect-response model (Supplementary Table S4; ceftazidime effect)
    lrbase <- log(4.70); label("Baseline Shannon diversity index (unitless)")  # Table S4 SI0 = 4.70 (1.2%)
    lkout <- log(0.0096); label("First-order loss rate of the Shannon index (1/h)")  # Table S4 kout_S = 0.0096 (10.5%)
    lemax <- log(0.58); label("Maximal fractional increase of the Shannon-index loss rate (fraction)")  # Table S4 Emax_CEF = 0.58 (22.4%)
    lec50 <- log(10.90); label("Fecal ceftazidime concentration for half-maximal effect (ug/g)")  # Table S4 EC50_CEF = 10.90 (23.7%)

    # IIV (exponential; variance = reported SD^2). Ceftazidime and avibactam
    # central elimination rates are correlated (rho 0.80): covariance =
    # 0.80 * 0.13 * 0.20 = 0.0208.
    etalkel + etalkel_avibactam ~ c(
      0.0169,
      0.0208, 0.04
    )  # Table S2 SD(ke_CEF)=0.13 (15%), SD(ke_AVI)=0.20 (15.8%), rho(ke_CEF,ke_AVI)=0.80 (15.9%)
    etalvc ~ 0.0289  # Table S2 SD(V_CEF) = 0.17 (12.9%)
    etalk12 ~ 0.005184  # Table S2 SD(k12_CEF) = 0.072 (53%)
    etalk21 ~ 0.0121  # Table S2 SD(k21_CEF) = 0.11 (22.5%)
    etalk_central_transit1 ~ 3.2041  # Table S2 SD(kct_CEF) = 1.79 (13.9%)
    etalktr_intestine ~ 2.0736  # Table S2 SD(kt_CEF) = 1.44 (15.7%)
    etalkfeces ~ 0.36  # Table S2 SD(kf_CEF) = 0.60 (27.9%)
    etalk_adsorption_charcoal ~ 4.3681  # Table S2 SD(kad_CEF) = 2.09 (28%)
    etalvc_avi ~ 0.09  # Table S2 SD(V_AVI) = 0.30 (27.7%)
    etalk21_avi ~ 0.0169  # Table S2 SD(k21_AVI) = 0.13 (18.7%)
    etalkct_avi ~ 2.6244  # Table S2 SD(kct_AVI) = 1.62 (13.4%)
    etalktr_intestine_avibactam ~ 3.8809  # Table S2 SD(kt_AVI) = 1.97 (18.3%)
    etalkfeces_avi ~ 0.3721  # Table S2 SD(kf_AVI) = 0.61 (47.2%)
    etalrbase ~ 0.0121  # Table S4 SD(SI0) = 0.11 (8.4%)
    etalkout ~ 0.1521  # Table S4 SD(kout_S) = 0.39 (27.9%)
    etalemax ~ 1.0201  # Table S4 SD(Emax_CEF) = 1.01 (21.1%)

    # Residual error
    addSd <- 0.027; label("Additive residual error, plasma ceftazidime (ug/mL)")  # Table S2 sigma_inter,c_CEF = 0.027 (20.7%)
    propSd <- 0.13; label("Proportional residual error, plasma ceftazidime (fraction)")  # Table S2 sigma_slope,c_CEF = 0.13 (3.2%)
    propSd_Cf <- 0.84; label("Proportional residual error, fecal ceftazidime (fraction)")  # Table S2 sigma_slope,f_CEF = 0.84 (7.2%)
    addSd_avi <- 0.025; label("Additive residual error, plasma avibactam (ug/mL)")  # Table S2 sigma_inter,c_AVI = 0.025 (15.4%)
    propSd_avi <- 0.13; label("Proportional residual error, plasma avibactam (fraction)")  # Table S2 sigma_slope,c_AVI = 0.13 (7.9%)
    propSd_Cf_avi <- 0.68; label("Proportional residual error, fecal avibactam (fraction)")  # Table S2 sigma_slope,f_AVI = 0.68 (6.5%)
    addSd_SI <- 0.55; label("Additive residual error, Shannon index (unitless)")  # Table S4 sigma_inter,S = 0.55 (2.8%)
  })

  model({
    Pf <- 200  # fecal weight (g), fixed (Methods); Cf = amount(mg) * 1000 / Pf -> ug/g

    # Ceftazidime individual parameters
    vc <- exp(lvc + etalvc)
    kel <- exp(lkel + etalkel)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    k_central_transit1 <- exp(lk_central_transit1 + etalk_central_transit1)
    ktr_intestine <- exp(lktr_intestine + etalktr_intestine)
    kfeces <- exp(lkfeces + etalkfeces)
    k_adsorption_charcoal <- exp(lk_adsorption_charcoal + etalk_adsorption_charcoal)

    # Avibactam individual parameters
    vc_avi <- exp(lvc_avi + etalvc_avi)
    kel_avibactam <- exp(lkel_avibactam + etalkel_avibactam)
    k12_avi <- exp(lk12_avi)
    k21_avi <- exp(lk21_avi + etalk21_avi)
    kct_avi <- exp(lkct_avi + etalkct_avi)
    ktr_intestine_avibactam <- exp(lktr_intestine_avibactam + etalktr_intestine_avibactam)
    kfeces_avi <- exp(lkfeces_avi + etalkfeces_avi)

    # Shared / PD parameters
    kt_dav <- exp(lkt_dav)
    kcharc <- exp(lkcharc)
    rbase <- exp(lrbase + etalrbase)
    kout <- exp(lkout + etalkout)
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50)

    # Ceftazidime disposition and intestinal transit to feces
    d/dt(central) <- k21 * peripheral1 - (kel + k12 + k_central_transit1) * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(transit1) <- k_central_transit1 * central - ktr_intestine * transit1
    d/dt(transit2) <- ktr_intestine * transit1 - ktr_intestine * transit2
    d/dt(transit3) <- ktr_intestine * transit2 - ktr_intestine * transit3
    d/dt(feces) <- ktr_intestine * transit3 - kfeces * feces - k_adsorption_charcoal * charcoal * feces

    # Avibactam disposition and intestinal transit to feces (no charcoal
    # adsorption: kad_avi = 0)
    d/dt(central_avi) <- k21_avi * peripheral1_avi - (kel_avibactam + k12_avi + kct_avi) * central_avi
    d/dt(peripheral1_avi) <- k12_avi * central_avi - k21_avi * peripheral1_avi
    d/dt(transit1_avi) <- kct_avi * central_avi - ktr_intestine_avibactam * transit1_avi
    d/dt(transit2_avi) <- ktr_intestine_avibactam * transit1_avi - ktr_intestine_avibactam * transit2_avi
    d/dt(transit3_avi) <- ktr_intestine_avibactam * transit2_avi - ktr_intestine_avibactam * transit3_avi
    d/dt(feces_avi) <- ktr_intestine_avibactam * transit3_avi - kfeces_avi * feces_avi - k_adsorption_charcoal_avibactam * charcoal * feces_avi

    # DAV132 activated-charcoal delivery and elimination (inert unless dosed)
    d/dt(dav_transit1) <- -kt_dav * dav_transit1
    d/dt(dav_transit2) <- kt_dav * dav_transit1 - kt_dav * dav_transit2
    d/dt(dav_transit3) <- kt_dav * dav_transit2 - kt_dav * dav_transit3
    d/dt(charcoal) <- kt_dav * dav_transit3 - kcharc * charcoal

    # Concentrations
    Cc <- central / vc
    Cf <- feces * 1000 / Pf
    Cc_avi <- central_avi / vc_avi
    Cf_avi <- feces_avi * 1000 / Pf

    # Shannon-index indirect response (ceftazidime fecal concentration only)
    kout_drug <- kout * (1 + emax * Cf / (ec50 + Cf))
    d/dt(SI) <- rbase * kout - kout_drug * SI
    SI(0) <- rbase

    Cc ~ add(addSd) + prop(propSd)
    Cf ~ prop(propSd_Cf)
    Cc_avi ~ add(addSd_avi) + prop(propSd_avi)
    Cf_avi ~ prop(propSd_Cf_avi)
    SI ~ add(addSd_SI)
  })
}
