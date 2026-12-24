Rhodehouse_2026_SIV_blood_hypermutated <- function() {
  description <- paste(
    "Preclinical (pig-tailed macaque, Macaca nemestrina). Biphasic decay model",
    "of cell-associated SIVmac239-deltaGY DNA (hypermutated proviruses (HPDA)) in peripheral blood fitted",
    "by Rhodehouse et al. (2026) in a nonlinear mixed-effects framework",
    "(Monolix 2024R1) to 9 pig-tailed macaques: 6 spontaneous viral controllers",
    "(decay from the acute peak, Eq. 1) and 3 non-controllers initiating",
    "subcutaneous antiretroviral therapy at week 16 post-infection",
    "(single-exponential pre-therapy decay followed by biphasic post-therapy",
    "decay, Eq. 2). The two groups are fitted jointly and switched by the",
    "covariate VIRAL_NONCONTROLLER; therapy initiation time enters only through",
    "the per-animal time switch T_ART_INIT (no drug PK is modeled). The model",
    "best supported (model 4) shares the second-phase decay rate between the",
    "groups. Time is days since peak plasma viral load. Linear output proviral_dna (copies per",
    "10^6 CD4+ T cells). The paper estimated log-normal / logit-normal IIV and a",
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
    concentration = "copies per 10^6 CD4+ T cells (fitted on the log10 scale; Y0 reported as log10)"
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
        "Time of antiretroviral-therapy initiation on the model time axis (days since peak viral load). Used only for non-controllers; the default 95 d corresponds to therapy at 16 wk post-infection with peak near day 17 (individual range 91-98 d)."
      ),
      source_name = "ART initiation at 16 wk after infection (Materials and methods)",
      units = "day",
      type = "continuous"
    )
  )

  compartmentData <- list(
    proviral_dna = list(
      analyte = "SIVmac239-deltaGY hypermutated proviruses (HPDA), peripheral blood (pig-tailed macaque, Macaca nemestrina)",
      units = "copies per 10^6 CD4+ T cells",
      specimen = "peripheral blood mononuclear cells",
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
      "Typical values are the group (population) fits of Table S1 (Peripheral Blood/Plasma).",
      "First-phase fractions A (controllers) and B (non-controllers) are the",
      "Table S1 group values except where Table S1 truncated a fraction to 0.99,",
      "in which case the Table S2 individual logit-mean is used (see each lA/lB",
      "comment)."
    )
  )

  ini({
    y0log10_ctrl <- fixed(2.72)
    label("log10 baseline DNA, controllers (log10 copies/10^6 cells)") # Table S1 (Peripheral Blood/Plasma) Controllers Y0 = 2.72
    y0log10_nonctrl <- fixed(2.72)
    label("log10 baseline DNA, non-controllers (log10 copies/10^6 cells)") # Table S1 (Peripheral Blood/Plasma) Non-controllers Y0 = 2.72

    lA <- fixed(qlogis(0.75))
    label("First-phase fraction A, controllers, logit scale (unitless)") # Table S1 (Peripheral Blood/Plasma) A = 0.75
    lB <- fixed(qlogis(0.99))
    label("Post-ART first-phase fraction B, non-controllers, logit scale (unitless)") # Table S1 (Peripheral Blood/Plasma) B = 0.99

    la1 <- fixed(log(0.033))
    label("log magnitude of first-phase decay rate a1, controllers (1/day)") # Table S1 (Peripheral Blood/Plasma) a1 = -0.033
    la3 <- fixed(log(0.015))
    label("log magnitude of pre-ART decay rate a3, non-controllers (1/day)") # Table S1 (Peripheral Blood/Plasma) a3 = -0.015
    lb1 <- fixed(log(0.0019))
    label("log magnitude of post-ART first-phase rate b1, non-controllers (1/day)") # Table S1 (Peripheral Blood/Plasma) b1 = -0.0019
    la2b2 <- fixed(log(0.00063))
    label("log magnitude of shared second-phase decay rate a2=b2 (1/day)") # Table S1 (Peripheral Blood/Plasma) a2=b2 = -0.00063

    # Section 'Modeling of decay processes': log-normal / logit-normal IIV on the
    # parameters; magnitudes not reported, so held at zero.
    etay0log10_ctrl ~ fixed(0)
    etay0log10_nonctrl ~ fixed(0)
    etalA ~ fixed(0)
    etalB ~ fixed(0)
    etala1 ~ fixed(0)
    etala3 ~ fixed(0)
    etalb1 ~ fixed(0)
    etala2b2 ~ fixed(0)

    # Residual error reported but not quantified, so held at zero.
    addSd <- fixed(0)
    label("Additive residual SD on proviral_dna; not reported (copies/10^6 cells)")
  })

  model({
    base_ctrl <- 10^(y0log10_ctrl + etay0log10_ctrl)
    base_nonctrl <- 10^(y0log10_nonctrl + etay0log10_nonctrl)
    A <- expit(lA + etalA)
    B <- expit(lB + etalB)
    a1 <- -exp(la1 + etala1)
    a3 <- -exp(la3 + etala3)
    b1 <- -exp(lb1 + etalb1)
    a2b2 <- -exp(la2b2 + etala2b2)
    tT <- T_ART_INIT

    # Eq. 1 (controllers): biphasic decay from the acute peak
    Yctrl <- base_ctrl * (A * exp(a1 * time) + (1 - A) * exp(a2b2 * time))

    # Eq. 2 (non-controllers): single-exponential pre-ART, biphasic post-ART
    Ync <- base_nonctrl * exp(a3 * time) * (time < tT) +
      base_nonctrl * exp(a3 * tT) *
        (B * exp(b1 * (time - tT)) + (1 - B) * exp(a2b2 * (time - tT))) *
        (time >= tT)

    proviral_dna <- Yctrl * (1 - VIRAL_NONCONTROLLER) + Ync * VIRAL_NONCONTROLLER
    proviral_dna ~ add(addSd)
  })
}
