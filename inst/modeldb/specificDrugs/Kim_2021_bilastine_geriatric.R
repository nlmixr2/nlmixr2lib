Kim_2021_bilastine_geriatric <- function() {
  description <- "Two-compartment population PK model with first-order absorption for oral bilastine in healthy elderly adults aged 65 years or older (geriatric PopPK model of Kim 2021; structural values are the means of the individual Bayesian estimates)"
  reference <- paste(
    "Kim C, Lo Re V, Rodriguez M, Lukas JC, Leal N, Campo C, Garcia-Bea A,",
    "Suarez E, Schmidt S, Vozmediano V. Application of a dual mechanistic",
    "approach to support bilastine dose selection for older adults.",
    "CPT Pharmacometrics Syst Pharmacol. 2021;10(9):1006-1017.",
    "doi:10.1002/psp4.12671.",
    sep = " "
  )
  vignette <- "Kim_2021_bilastine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "bilastine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "bilastine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "bilastine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 16L,
    n_studies = 1L,
    age_range = "65-83 years",
    age_mean = "68.69 years",
    weight_range = "48.4-85.1 kg",
    weight_mean = "73.06 kg",
    bmi_range = "21.51-30.15 kg/m^2 (mean 26.33)",
    sex_female_pct = 50,
    disease_state = "Healthy elderly volunteers (study BILA/459-05, elderly arm)",
    dose_range = "20 mg single oral dose (tablet)",
    regions = "Spain (bilastine clinical development, FAES FARMA)",
    notes = "Kim 2021 Methods 'Geriatric Bilastine 20 mg p.o. data (BILA/459-05)' and Table S1 (individual demographics). Developed in NONMEM (FOCE, ADVAN4 TRANS4) primarily to supply individual Ka values to the Senescence model (see Kim_2021_bilastine_senescence)."
  )

  ini({
    # Kim 2021 reports no population (THETA) estimates for this model. Table 3
    # (right-hand column) gives the mean and CV of the 16 individual Bayesian
    # estimates (EBEs); those means are used here as the typical values.
    lka <- log(1.28); label("Absorption rate constant Ka (1/h)") # Table 3 geriatric PopPK 'Ka (1/h)' = 1.28 (mean EBE)
    lcl <- log(18.04); label("Apparent clearance CL/F (L/h)") # Table 3 geriatric PopPK 'CL/F (L/h)' = 18.04 (mean EBE)
    lvc <- log(77.44); label("Apparent central volume Vc/F (L)") # Table 3 geriatric PopPK 'Vc/F (L)' = 77.44 (mean EBE)
    lvp <- log(37.62); label("Apparent peripheral volume Vp/F (L)") # Table 3 geriatric PopPK 'Vp/F (L)' = 37.62 (mean EBE)
    lq <- log(1.57); label("Apparent intercompartmental clearance Q/F (L/h)") # Table 3 geriatric PopPK 'Q/F (L/h)' = 1.57 (mean EBE)

    # IIV: omega^2 = log(1 + CV^2) from the CV of the EBEs (Table 3). An EBE CV
    # is shrinkage-attenuated, so these variances are lower bounds on the
    # model's own (unreported) OMEGA estimates.
    etalka ~ 0.05908 # Table 3 'CV (%) Ka' = 24.67 -> log(1 + 0.2467^2)
    etalcl ~ 0.06669 # Table 3 'CV (%) CL' = 26.26 -> log(1 + 0.2626^2)
    etalvc ~ 0.08895 # Table 3 'CV (%) Vc' = 30.50 -> log(1 + 0.3050^2)
    etalq ~ 0.08193 # Table 3 'CV (%) Q' = 29.22 -> log(1 + 0.2922^2)
    etalvp ~ 0.13600 # Table 3 'CV (%) Vp' = 38.17 -> log(1 + 0.3817^2)

    propSd <- fixed(0); label("Proportional residual error; not reported in source (fraction)") # residual-error model and magnitude not reported
  })
  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    q <- exp(lq + etalq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # dose in mg, volume in L -> mg/L = ug/mL; x 1000 -> ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
