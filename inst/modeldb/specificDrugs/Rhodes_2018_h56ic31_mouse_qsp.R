Rhodes_2018_h56ic31_mouse_qsp <- function() {
  description <- paste(
    "Preclinical (mouse). QSP. Four-compartment vaccine immunostimulation/immunodynamic",
    "(IS/ID) nonlinear mixed-effects ODE model of IFN-gamma secreting CD4+ T-cell",
    "dynamics (ELISPOT SFU per million splenocytes) in female CB6F1 mice following",
    "prime-boost H56+IC31 tuberculosis vaccination (0.1-15 ug H56 + 100 nmol IC31",
    "SC on days 0 and 15; revaccination coded at day 16 in the published Monolix",
    "code). Tracks primary and post-revaccination transitional effector memory",
    "(tem1, tem2) and resting central memory (cm1, cm2) CD4+ T-cell pools with",
    "Gaussian recruitment, post-revaccination CM1 proliferation (r_cm = 1.8 /day",
    "from the published Monolix code), and dose-group-stratified TEM-to-CM",
    "transition rate beta_tem (Low 0.1-1 ug, Middle 5 ug reference, High 15 ug).",
    sep = " "
  )
  reference <- paste(
    "Rhodes SJ, Guedj J, Fletcher HA, Lindenstrom T, Scriba TJ, Evans TG,",
    "Knight GM, White RG. Using vaccine Immunostimulation/Immunodynamic",
    "modelling methods to inform vaccine dose decision-making.",
    "NPJ Vaccines. 2018;3:36. doi:10.1038/s41541-018-0075-3. PMID: 30245860.",
    "Fitted Monolix MLXTRAN code and ODEs from Supplementary Material pp. 28-34;",
    "parameter estimates from Table 1 (Analysis 1i).",
    sep = " "
  )
  vignette <- "Rhodes_2018_h56ic31_qsp"

  paper_specific_parameters <- c(
    "la_rec",
    "lb_rec",
    "lc_rec",
    "t_revacc",
    "tem1_0",
    "lk_cm1_tem2",
    "lk_tem_cm_low",
    "lk_tem_cm_mid",
    "lk_tem_cm_high"
  )
  units <- list(
    time = "day",
    dosing = "ug",
    concentration = "SFU/10^6 splenocytes"
  )

  covariateData <- list(
    DOSE_H56_UG = list(
      description = "Administered H56 vaccine antigen dose per vaccination (with 100 nmol IC31 adjuvant)",
      units = "ug",
      type = "continuous",
      notes = paste(
        "Constant within a mouse across prime and boost vaccinations.",
        "Selects the dose-group-stratified TEM-to-CM transition rate beta_tem:",
        "Low (< 2.5 ug, covering 0.1, 0.5, and 1 ug) = 0.23 /day;",
        "Middle (2.5-10 ug, covering 5 ug) = 0.15 /day (reference);",
        "High (> 10 ug, covering 15 ug) = 0.05 /day.",
        "Reference as the source reports it: 5 ug (Middle dose group).",
        sep = " "
      ),
      source_name = "Dose group"
    )
  )

  compartmentData <- list(
    tem1 = list(
      analyte = "IFN-gamma secreting transitional effector memory CD4+ T cells (primary vaccination)",
      units = "SFU/10^6 splenocytes",
      specimen = "tissue",
      verified = TRUE
    ),
    cm1 = list(
      analyte = "IFN-gamma secreting resting central memory CD4+ T cells (primary vaccination)",
      units = "SFU/10^6 splenocytes",
      specimen = "tissue",
      verified = TRUE
    ),
    tem2 = list(
      analyte = "IFN-gamma secreting transitional effector memory CD4+ T cells (revaccination)",
      units = "SFU/10^6 splenocytes",
      specimen = "tissue",
      verified = TRUE
    ),
    cm2 = list(
      analyte = "IFN-gamma secreting resting central memory CD4+ T cells (revaccination)",
      units = "SFU/10^6 splenocytes",
      specimen = "tissue",
      verified = TRUE
    )
  )

  paper_specific_compartments <- c("tem1", "cm1", "tem2", "cm2")
  paper_specific_etas <- c("etalbeta_tem")

  population <- list(
    species = "mouse (CB6F1, female)",
    n_subjects = 200L,
    n_studies = 1L,
    age_range = "6-8 weeks",
    sex_female_pct = 100,
    disease_state = "healthy (Mtb-uninfected)",
    dose_range = "0.1, 0.5, 1, 5, or 15 ug H56 + 100 nmol IC31 SC on days 0 and 15 (grouped as Low 0.1-1 ug, Middle 5 ug, High 15 ug)",
    regions = "UK (Charles River UK / LSHTM)",
    notes = paste(
      "Cross-sectional mouse ELISPOT study (Rhodes et al. ref. 7; Supplement",
      "Methods pp. 21-22): 5 mice per time point x 8 time points (days 2, 7, 9,",
      "14, 16, 21, 28, 56) = 40 mice per dose group across 5 active dose levels",
      "(200 active-dose mice; plus unvaccinated 0 ug control group; note the",
      "paper Abstract prints '45 mice'). All between-subject variability SDs",
      "were held at 0.5 on the log-normal scale (variance 0.25) in Monolix",
      "v4.3.3 SAEM; combined residual-error magnitudes were not published.",
      sep = " "
    )
  )

  ini({
    # Fixed literature / mechanistic parameters (Table 1 & Supplement p. 33 Monolix code)
    lkdeath_tem <- fixed(log(0.3)); label("TEM cell terminal death rate, literature value from Sprent 1973 (1/day)") # Table 1 (0.3 /day, NE, ref 52)
    lkgrow_cm <- fixed(log(1.8)); label("CM cell replication rate during revaccination burst, from Monolix code (1/day)") # Supplement p. 33 Monolix code (Rmem = 1.8 /day; Table 1 prints 0.4 from 10 h doubling time)
    lk_cm1_tem2 <- fixed(log(10)); label("CM1 to TEM2 burst transition rate after replication (1/day)") # Table 1 (10 /day, NE) & Supplement p. 33 (BCM = 10)
    t_revacc <- fixed(16); label("Revaccination onset time in published Monolix code (day)") # Supplement p. 33 Monolix code (t >= 16; revaccination administered day 15)
    tem1_0 <- fixed(1); label("Initial baseline TEM1 count, median mouse ELISPOT (cells)") # Supplement p. 33 Monolix code (E_0 = 1 SFU/10^6 splenocytes)

    # Estimated population typical parameters (Table 1, Analysis 1i, Monolix SAEM)
    lk_tem_cm_low <- log(0.23); label("TEM to CM transition rate, low dose 0.1-1 ug H56 (1/day)") # Table 1 Analysis 1i Low (0.23 /day, RSE 30%)
    lk_tem_cm_mid <- log(0.15); label("TEM to CM transition rate, middle dose 5 ug H56 reference (1/day)") # Table 1 Analysis 1i Middle (0.15 /day, RSE 29%)
    lk_tem_cm_high <- log(0.05); label("TEM to CM transition rate, high dose 15 ug H56 (1/day)") # Table 1 Analysis 1i High (0.05 /day, RSE 26%)
    ltdelay_cm <- log(1.15); label("CM1 replication duration after revaccination (day)") # Table 1 Analysis 1i (1.15 days, RSE 15%)
    la_rec <- log(100); label("TEM recruitment Gaussian amplitude, SFU per million splenocytes per day (cells/day)") # Table 1 Analysis 1i (a = 100, RSE 13%)
    lb_rec <- log(6.2); label("TEM recruitment Gaussian peak time after vaccination (day)") # Table 1 Analysis 1i (b = 6.2 days, RSE 10%)
    lc_rec <- log(1); label("TEM recruitment Gaussian width parameter (day)") # Table 1 Analysis 1i (c = 1 day, RSE 7%)

    # Inter-individual variability: lognormal SD held at 0.5 (variance = 0.5^2 = 0.25) on all 5 estimated parameters
    etalbeta_tem ~ fixed(0.25) # Table 1 footnote & Supplement p. 34: parameter SD = 0.5 (omega^2 = 0.25)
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
    kgrow_cm    <- exp(lkgrow_cm)
    k_cm1_tem2 <- exp(lk_cm1_tem2)

    # 2. Individual parameters (dose-group stratified beta_tem)
    beta_tem_pop <- exp(lk_tem_cm_mid)
    if (DOSE_H56_UG < 2.5) {
      beta_tem_pop <- exp(lk_tem_cm_low)
    }
    if (DOSE_H56_UG > 10) {
      beta_tem_pop <- exp(lk_tem_cm_high)
    }
    beta_tem <- beta_tem_pop * exp(etalbeta_tem)
    tdelay_cm   <- exp(ltdelay_cm + etaltdelay_cm)
    a_rec    <- exp(la_rec + etala_rec)
    b_rec    <- exp(lb_rec + etalb_rec)
    c_rec    <- exp(lc_rec + etalc_rec)

    # 3. Time-dependent Gaussian TEM recruitment and revaccination gates (Supplement pp. 29, 33-34)
    delta_prim   <- a_rec * exp(-((time - b_rec)^2) / (2 * c_rec^2))
    delta_revacc <- a_rec * exp(-((time - (t_revacc + b_rec))^2) / (2 * c_rec^2))

    r_cm_t <- 0
    if (time >= t_revacc && time < (t_revacc + tdelay_cm)) {
      r_cm_t <- kgrow_cm
    }
    beta_cm_t <- 0
    if (time >= (t_revacc + tdelay_cm)) {
      beta_cm_t <- k_cm1_tem2
    }

    # 4. ODE system (Supplement Eqs 1-4 and Monolix code pp. 33-34)
    d/dt(tem1) <- delta_prim - beta_tem * tem1 - kdeath_tem * tem1
    d/dt(cm1)  <- beta_tem * tem1 + r_cm_t * cm1 - beta_cm_t * cm1
    d/dt(tem2) <- delta_revacc - beta_tem * tem2 - kdeath_tem * tem2 + beta_cm_t * cm1
    d/dt(cm2)  <- beta_tem * tem2

    # 5. Initial conditions (cm1, tem2, cm2 default to 0)
    tem1(0) <- tem1_0

    # 6. Observation: total IFN-gamma secreting CD4+ T cells (SFU/10^6 splenocytes)
    ifng <- tem1 + cm1 + tem2 + cm2
    ifng ~ add(addSd_ifng) + prop(propSd_ifng)
  })
}
