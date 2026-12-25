Rhodehouse_2026_SIV_plasma_viralload <- function() {
  description <- paste(
    "Preclinical (pig-tailed macaque, Macaca nemestrina). Biphasic decay model",
    "of plasma SIVmac239-deltaGY RNA fitted by Rhodehouse et al. (2026) in a",
    "nonlinear mixed-effects framework (Monolix 2024R1) to 9 pig-tailed macaques:",
    "6 spontaneous viral controllers (decay from peak viremia, Eq. 1) and 3",
    "non-controllers initiating subcutaneous antiretroviral therapy at week 16",
    "post-infection (single-exponential pre-therapy decay followed by biphasic",
    "post-therapy decay, Eq. 2). The two groups are fitted jointly and switched",
    "by the covariate VIRAL_NONCONTROLLER; therapy initiation time enters only",
    "through the per-animal time switch T_ART_INIT (no drug PK is modeled). The",
    "model best supported (model 4) shares the second-phase decay rate between",
    "the groups. Time is days since peak viral load. Linear output viral_load",
    "(copies/mL). The paper estimated log-normal / logit-normal IIV and a",
    "residual error but reported neither magnitude, so the etas and residual SD",
    "are carried as fixed(0)."
  )
  reference <- paste(
    "Rhodehouse K, Zitzmann C, et al. Dynamics of natural and pharmacologic",
    "control of an SIV variant with an envelope trafficking defect.",
    "J Exp Med. 2026;223(2):e20251172. doi:10.1084/jem.20251172"
  )
  vignette <- "Rhodehouse_2026_SIV_decay"

  units <- list(
    time = "day (days since peak plasma viral load)",
    dosing = "no dosing (antiretroviral therapy enters only as the time switch T_ART_INIT)",
    concentration = "copies/mL (fitted on the log10 scale; Y0 reported as log10 copies/mL)"
  )

  covariateData <- list(
    VIRAL_NONCONTROLLER = list(
      description = paste(
        "1 = ART-treated viral non-controller (Eq. 2), 0 = spontaneous viral",
        "controller (Eq. 1)."
      ),
      source_name = "Phenotype (Table 1)",
      units = "(binary)",
      type = "binary"
    ),
    T_ART_INIT = list(
      description = paste(
        "Time of antiretroviral-therapy initiation on the model time axis (days",
        "since peak viral load). Used only for non-controllers; the default 95 d",
        "corresponds to therapy at 16 wk post-infection with peak near day 17",
        "(individual range 91-98 d)."
      ),
      source_name = "ART initiation at 16 wk after infection (Materials and methods)",
      units = "day",
      type = "continuous"
    )
  )

  paper_specific_parameters <- c(
    "logitf_controller_first",
    "logitf_noncontroller_first",
    "y0log10_ctrl",
    "y0log10_nonctrl"
  )

  compartmentData <- list(
    viral_load = list(
      analyte = "SIVmac239-deltaGY RNA (pig-tailed macaque, Macaca nemestrina)",
      units = "copies/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "pig-tailed macaque (Macaca nemestrina)",
    n_subjects = 9L,
    n_controllers = 6L,
    n_noncontrollers = 3L,
    n_studies = 1L,
    age_range = "3.0-4.8 years at infection (Table 1).",
    weight_range = "Not reported.",
    sex_female_pct = NA_real_,
    race_ethnicity = "n/a (non-human primate).",
    disease_state = paste(
      "Experimental SIVmac239-deltaGY infection (2000 TCID50 intravenous).",
      "6 animals spontaneously controlled viremia; 3 non-controllers initiated",
      "subcutaneous tenofovir + emtricitabine + dolutegravir at 16 wk after",
      "infection."
    ),
    dose_range = "No study drug PK modeled.",
    regions = "United States (Tulane National Biomedical Research Center).",
    notes = paste(
      "First-phase fractions A (controllers) and B (non-controllers) are taken",
      "from the individual estimates in Table S2 (logit-mean A = 0.999977,",
      "B = 0.999694) because Table S1 truncated both to 0.99, which overpredicts",
      "the Fig. 2 C/D second phase by ~500x (controllers) and ~33x",
      "(non-controllers). All other typical values are the group fits of Table S1."
    )
  )

  ini({
    y0log10_ctrl <- fixed(5.96)
    label("log10 baseline plasma viral load, controllers (log10 copies/mL)") # Table S1, Controllers VL Y0 = 5.96 [5.56, 6.37]
    y0log10_nonctrl <- fixed(6.46)
    label("log10 baseline plasma viral load, non-controllers (log10 copies/mL)") # Table S1, Non-controllers VL Y0 = 6.46 [5.82, 7.10]

    logitf_controller_first <- fixed(qlogis(0.999977))
    label("First-phase fraction A, controllers, logit scale (unitless)") # Table S2 logit-mean A = 0.999977 (Table S1 truncated to 0.99)
    logitf_noncontroller_first <- fixed(qlogis(0.999694))
    label("Post-ART first-phase fraction B, non-controllers, logit scale (unitless)") # Table S2 logit-mean B = 0.999694 (Table S1 truncated to 0.99)

    lkdecay_controller_first <- fixed(log(0.17))
    label("log magnitude of first-phase decay rate a1, controllers (1/day)") # Table S1 a1 = -0.17 [-0.21, -0.14] (t1/2 4 d)
    lkdecay_noncontroller_untreated <- fixed(log(0.04))
    label("log magnitude of pre-ART decay rate a3, non-controllers (1/day)") # Table S1 a3 = -0.04 [-0.075, -0.0042] (t1/2 17 d)
    lkdecay_noncontroller_first <- fixed(log(0.68))
    label("log magnitude of post-ART first-phase rate b1, non-controllers (1/day)") # Table S1 b1 = -0.68 [-0.92, -0.43] (t1/2 1 d)
    lkdecay_second <- fixed(log(0.0087))
    label("log magnitude of shared second-phase decay rate a2=b2 (1/day)") # Table S1 a2=b2 = -0.0087 [-0.017, -0.00091] (t1/2 80 d)

    # Section 'Modeling of decay processes': log-normal / logit-normal IIV on the
    # parameters; magnitudes not reported, so held at zero.
    etay0log10_ctrl ~ fixed(0)
    etay0log10_nonctrl ~ fixed(0)
    etalogitf_controller_first ~ fixed(0)
    etalogitf_noncontroller_first ~ fixed(0)
    etalkdecay_controller_first ~ fixed(0)
    etalkdecay_noncontroller_untreated ~ fixed(0)
    etalkdecay_noncontroller_first ~ fixed(0)
    etalkdecay_second ~ fixed(0)

    # Residual error reported but not quantified, so held at zero.
    addSd <- fixed(0)
    label("Additive residual SD on viral_load; not reported (copies/mL)")
  })

  model({
    base_ctrl <- 10^(y0log10_ctrl + etay0log10_ctrl)
    base_nonctrl <- 10^(y0log10_nonctrl + etay0log10_nonctrl)
    f_controller_first <- expit(logitf_controller_first + etalogitf_controller_first)
    f_noncontroller_first <- expit(logitf_noncontroller_first + etalogitf_noncontroller_first)
    kdecay_controller_first <- -exp(lkdecay_controller_first + etalkdecay_controller_first)
    kdecay_noncontroller_untreated <- -exp(lkdecay_noncontroller_untreated + etalkdecay_noncontroller_untreated)
    kdecay_noncontroller_first <- -exp(lkdecay_noncontroller_first + etalkdecay_noncontroller_first)
    kdecay_second <- -exp(lkdecay_second + etalkdecay_second)
    tT <- T_ART_INIT

    # Eq. 1 (controllers): biphasic decay from peak viral load
    Yctrl <- base_ctrl * (f_controller_first * exp(kdecay_controller_first * time) + (1 - f_controller_first) * exp(kdecay_second * time))

    # Eq. 2 (non-controllers): single-exponential pre-ART, biphasic post-ART
    Ync <- base_nonctrl * exp(kdecay_noncontroller_untreated * time) * (time < tT) +
      base_nonctrl * exp(kdecay_noncontroller_untreated * tT) *
        (f_noncontroller_first * exp(kdecay_noncontroller_first * (time - tT)) + (1 - f_noncontroller_first) * exp(kdecay_second * (time - tT))) *
        (time >= tT)

    viral_load <- Yctrl * (1 - VIRAL_NONCONTROLLER) + Ync * VIRAL_NONCONTROLLER
    viral_load ~ add(addSd)
  })
}
