Rhodes_2018_h56ic31_human_qsp <- function() {
  description <- paste(
    "QSP. Four-compartment vaccine immunostimulation/immunodynamic (IS/ID)",
    "nonlinear mixed-effects ODE model of IFN-gamma secreting CD4+ T-cell",
    "dynamics (ELISPOT SFU per million PBMC) in healthy, BCG-vaccinated,",
    "LTBI-negative adults following prime-boost H56+IC31 or H1+IC31",
    "tuberculosis vaccination (50 ug antigen + 500 nmol IC31 IM on days 0 and",
    "56). Tracks primary and post-revaccination transitional effector memory",
    "(tem1, tem2) and resting central memory (cm1, cm2) CD4+ T-cell pools with",
    "Gaussian recruitment and post-revaccination CM1 proliferation (r_cm = 1.8",
    "/day from the published Monolix code).",
    sep = " "
  )
  reference <- paste(
    "Rhodes SJ, Guedj J, Fletcher HA, Lindenstrom T, Scriba TJ, Evans TG,",
    "Knight GM, White RG. Using vaccine Immunostimulation/Immunodynamic",
    "modelling methods to inform vaccine dose decision-making.",
    "NPJ Vaccines. 2018;3:36. doi:10.1038/s41541-018-0075-3. PMID: 30245860.",
    "Fitted Monolix MLXTRAN code and ODEs from Supplementary Material pp. 28-34;",
    "parameter estimates from Table 1 (Analysis 1ii).",
    sep = " "
  )
  vignette <- "Rhodes_2018_h56ic31_qsp"

  paper_specific_parameters <- c(
    "la_rec",
    "lb_rec",
    "lc_rec",
    "lr_cm",
    "t_revacc",
    "tem1_0",
    "lk_cm1_tem2",
    "lk_tem_cm"
  )
  units <- list(
    time = "day",
    dosing = "ug",
    concentration = "SFU/10^6 PBMC"
  )

  covariateData <- list()

  compartmentData <- list(
    tem1 = list(
      analyte = "IFN-gamma secreting transitional effector memory CD4+ T cells (primary vaccination)",
      units = "SFU/10^6 PBMC",
      specimen = "blood cell",
      verified = TRUE
    ),
    cm1 = list(
      analyte = "IFN-gamma secreting resting central memory CD4+ T cells (primary vaccination)",
      units = "SFU/10^6 PBMC",
      specimen = "blood cell",
      verified = TRUE
    ),
    tem2 = list(
      analyte = "IFN-gamma secreting transitional effector memory CD4+ T cells (revaccination)",
      units = "SFU/10^6 PBMC",
      specimen = "blood cell",
      verified = TRUE
    ),
    cm2 = list(
      analyte = "IFN-gamma secreting resting central memory CD4+ T cells (revaccination)",
      units = "SFU/10^6 PBMC",
      specimen = "blood cell",
      verified = TRUE
    )
  )

  paper_specific_compartments <- c("tem1", "cm1", "tem2", "cm2")

  population <- list(
    species = "human",
    n_subjects = 18L,
    n_studies = 2L,
    age_range = "19-54 years (trial IQRs: 19-38 and 24-54)",
    age_median = "32 years (H56+IC31, N=8) and 49 years (H1+IC31, N=10)",
    sex_female_pct = 38.9,
    disease_state = "healthy, HIV-negative, LTBI-negative, BCG-vaccinated adults",
    dose_range = "50 ug H56 or H1 + 500 nmol IC31 IM on days 0 and 56",
    regions = "South Africa (NCT01967134, N=8) and Netherlands (NCT00929396, N=10)",
    notes = paste(
      "Pooled from two Phase 1 trials (Table S4): H56+IC31 (NCT01967134, N=8,",
      "4M/4F, ELISPOT on days 0, 14, 56, 70, 112) and H1+IC31 (NCT00929396,",
      "N=10, 7M/3F, ELISPOT on days 0, 7, 42, 63, 98, 224). Vaccine type",
      "(H56 vs H1) was screened as a covariate in Table S8 and did not improve",
      "fit. All between-subject variability SDs were held at 0.5 on the",
      "log-normal scale (variance 0.25) in Monolix v4.3.3 SAEM; combined",
      "residual-error magnitudes were not published.",
      sep = " "
    )
  )

  ini({
    # Fixed literature / mechanistic parameters (Table 1 & Supplement p. 33 Monolix code)
    lkdeath_tem <- fixed(log(0.2)); label("TEM cell terminal death rate, literature value from Hao 2014 (1/day)") # Table 1 (0.2 /day, NE, ref 53)
    lr_cm <- fixed(log(1.8)); label("CM cell replication rate during revaccination burst, from Monolix code (1/day)") # Supplement p. 33 Monolix code (Rmem = 1.8 /day; Table 1 prints 0.4 from 10 h doubling time)
    lk_cm1_tem2 <- fixed(log(10)); label("CM1 to TEM2 burst transition rate after replication (1/day)") # Table 1 (10 /day, NE) & Supplement p. 33 (BCM = 10)
    t_revacc <- fixed(56); label("Revaccination time (day)") # Methods & Table S4: revaccination on day 56
    tem1_0 <- fixed(40); label("Initial baseline TEM1 count, median human ELISPOT (cells)") # Supplement p. 33 Monolix code comment (40 for humans, SFU/10^6 PBMC)

    # Estimated population typical parameters (Table 1, Analysis 1ii, Monolix SAEM)
    lk_tem_cm <- log(0.022); label("TEM to CM transition rate at 50 ug H56/H1 (1/day)") # Table 1 Analysis 1ii (0.022 /day, RSE 27%)
    ltdelay_cm <- log(0.5); label("CM1 replication duration after revaccination (day)") # Table 1 Analysis 1ii (0.5 days, RSE 30%)
    la_rec <- log(58); label("TEM recruitment Gaussian amplitude, SFU per million PBMC per day (cells/day)") # Table 1 Analysis 1ii (a = 58, RSE 23%)
    lb_rec <- log(20.1); label("TEM recruitment Gaussian peak time after vaccination (day)") # Table 1 Analysis 1ii (b = 20.1 days, RSE 20%)
    lc_rec <- log(9.8); label("TEM recruitment Gaussian width parameter (day)") # Table 1 Analysis 1ii (c = 9.8 days, RSE 13%)

    # Inter-individual variability: lognormal SD held at 0.5 (variance = 0.5^2 = 0.25) on all 5 estimated parameters
    etalk_tem_cm ~ fixed(0.25) # Table 1 footnote & Supplement p. 34: parameter SD = 0.5 (omega^2 = 0.25)
    etaltdelay_cm   ~ fixed(0.25) # Table 1 footnote & Supplement p. 34: parameter SD = 0.5 (omega^2 = 0.25)
    etala_rec    ~ fixed(0.25) # Table 1 footnote & Supplement p. 34: parameter SD = 0.5 (omega^2 = 0.25)
    etalb_rec    ~ fixed(0.25) # Table 1 footnote & Supplement p. 34: parameter SD = 0.5 (omega^2 = 0.25)
    etalc_rec    ~ fixed(0.25) # Table 1 footnote & Supplement p. 34: parameter SD = 0.5 (omega^2 = 0.25)

    # Residual error: combined model chosen in Methods (Y = f + (a + b*f)*e); magnitudes not reported in source
    addSd_ifng  <- fixed(0); label("Additive residual SD on IFN-gamma ELISPOT; not reported in source (cells)") # Methods: combined error; estimate not published
    propSd_ifng <- fixed(0); label("Proportional residual SD on IFN-gamma ELISPOT; not reported in source (fraction)") # Methods: combined error; estimate not published
  })

  model({
    # 1. Fixed biological rates
    kdeath_tem  <- exp(lkdeath_tem)
    r_cm    <- exp(lr_cm)
    k_cm1_tem2 <- exp(lk_cm1_tem2)

    # 2. Individual parameters
    k_tem_cm <- exp(lk_tem_cm + etalk_tem_cm)
    tdelay_cm   <- exp(ltdelay_cm + etaltdelay_cm)
    a_rec    <- exp(la_rec + etala_rec)
    b_rec    <- exp(lb_rec + etalb_rec)
    c_rec    <- exp(lc_rec + etalc_rec)

    # 3. Time-dependent Gaussian TEM recruitment and revaccination gates (Supplement pp. 29, 33-34)
    delta_prim   <- a_rec * exp(-((time - b_rec)^2) / (2 * c_rec^2))
    delta_revacc <- a_rec * exp(-((time - (t_revacc + b_rec))^2) / (2 * c_rec^2))

    r_cm_t <- 0
    if (time >= t_revacc && time < (t_revacc + tdelay_cm)) {
      r_cm_t <- r_cm
    }
    beta_cm_t <- 0
    if (time >= (t_revacc + tdelay_cm)) {
      beta_cm_t <- k_cm1_tem2
    }

    # 4. ODE system (Supplement Eqs 1-4 and Monolix code pp. 33-34)
    d/dt(tem1) <- delta_prim - k_tem_cm * tem1 - kdeath_tem * tem1
    d/dt(cm1)  <- k_tem_cm * tem1 + r_cm_t * cm1 - beta_cm_t * cm1
    d/dt(tem2) <- delta_revacc - k_tem_cm * tem2 - kdeath_tem * tem2 + beta_cm_t * cm1
    d/dt(cm2)  <- k_tem_cm * tem2

    # 5. Initial conditions (cm1, tem2, cm2 default to 0)
    tem1(0) <- tem1_0

    # 6. Observation: total IFN-gamma secreting CD4+ T cells (SFU/10^6 PBMC)
    ifng <- tem1 + cm1 + tem2 + cm2
    ifng ~ add(addSd_ifng) + prop(propSd_ifng)
  })
}
