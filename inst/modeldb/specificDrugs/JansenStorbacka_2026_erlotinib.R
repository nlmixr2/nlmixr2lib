JansenStorbacka_2026_erlotinib <- function() {
  description <- paste(
    "Two-compartment oral PK model for erlotinib in adults with stage IV",
    "non-small cell lung cancer (Jansen-Storbacka 2026, Appendix 2):",
    "first-order absorption with lag time and linear elimination, fitted to",
    "pooled dose-normalised plasma concentrations from 46 START-TKI trial",
    "patients (30 intensively sampled, 16 sparsely sampled) via Python",
    "scipy.optimize.minimize (L-BFGS-B) with 1,000-iteration patient-level",
    "bootstrapping. V1, CL, ka, and tlag were estimated; V2, Q, and F were",
    "fixed to Yin et al. (2024). Deterministic typical-value model (no IIV",
    "or residual error parameter was estimated). The paper's two-population",
    "tumour-growth ODE models are not included because their fitted clinical",
    "parameter estimates were not reported in the paper, figures, or code",
    "repository (see the vignette).",
    sep = " "
  )
  reference <- paste(
    "Jansen-Storbacka LR, Honasoge KS, Molnarova E, Soboleva A, Agema BC,",
    "Paats MS, Moes DJAR, Veerman GDM, Barbaro ABT, Dobbe R, Grossmann I,",
    "Azimi S, Mathijssen RHJ, Dingemans AMC, Stankova K. Can evolutionary",
    "therapy be applied in non-small cell lung cancer? Sci Rep.",
    "2026;16(1):7442. doi:10.1038/s41598-026-36712-x.",
    "Fixed peripheral disposition parameters (V2, Q, F) taken from Yin et",
    "al. (2024) CPT Pharmacometrics Syst Pharmacol 13(4):612-623,",
    "doi:10.1002/psp4.13105; see modellib('Yin_2024_erlotinib').",
    "Author code repository:",
    "https://gitlab.tudelft.nl/evolutionary-game-theory-lab/erlotinib_project.",
    sep = " "
  )
  vignette <- "JansenStorbacka_2026_erlotinib"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "erlotinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "erlotinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "erlotinib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 46L,
    n_studies = 1L,
    disease_state = "Stage IV non-small cell lung cancer (NSCLC) treated with erlotinib",
    dose_range = "50-150 mg orally once daily (MTD 150 mg/day; 4 of 18 tumour-cohort patients reduced to 100 or 50 mg for toxicity)",
    regions = "The Netherlands (START-TKI clinical trial, NCT05221372, Erasmus Medical Center)",
    notes = paste(
      "Methods (Data sources and processing) and Appendix 2. Pooled PK cohort",
      "of N = 46 stage IV NSCLC patients from START-TKI (NCT05221372):",
      "30 intensively sampled patients (50-150 mg daily; samples predose and",
      "at 0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 6, 8, 12, and 24 h post-dose) and",
      "16 sparsely sampled patients (samples 0.25-30.5 h post-dose, binned",
      "into 0.5-3 h intervals before merging). Concentrations were normalised",
      "by dose and pooled across all 46 patients. Demographics (age, weight,",
      "sex, race) were not separately tabulated in Jansen-Storbacka (2026).",
      sep = " "
    )
  )

  ini({
    # Appendix 2 Table 6 ('Mean fitted parameter values for the PK model'):
    # 1,000-iteration bootstrap means (SD = bootstrap parameter SE, not IIV).
    # Author code fit_model_to_patient2.py line 81 carries the unrounded values
    # [192.782953, 4.416696, 2.753169, 0.450839].
    lka <- log(2.75)
    label("Absorption rate constant ka (1/h)") # Appendix 2 Table 6 'ka (/h)' = 2.75 (bootstrap SD 0.64); fit_model_to_patient2.py 2.753169
    lcl <- log(4.42)
    label("Apparent clearance CL/F (L/h)") # Appendix 2 Table 6 'CL (L/h)' = 4.42 (bootstrap SD 0.23); fit_model_to_patient2.py 4.416696
    lvc <- log(192.78)
    label("Apparent central volume V1/F (L)") # Appendix 2 Table 6 'V1 (L)' = 192.78 (bootstrap SD 37.04); fit_model_to_patient2.py 192.782953
    ltlag <- log(0.45)
    label("Absorption lag time (h)") # Appendix 2 Table 6 'tlag (h)' = 0.45 (bootstrap SD 0.09); fit_model_to_patient2.py 0.450839

    # Appendix 2 text and ODESystem3.py line 53 (defaults = [142, 2420, 4.1, 0.548, 1.61, 0.4]):
    # V2, Q, and bioavailability F were held constant at Yin et al. (2024) values.
    lvp <- fixed(log(2420))
    label("Apparent peripheral volume V2/F, taken from Yin 2024 (L)") # Appendix 2 text ('V2, Q fixed based on ref 37') and ODESystem3.py line 53 V2 = 2420 L (Yin 2024 Table 2)
    lq <- fixed(log(0.548))
    label("Apparent inter-compartmental clearance Q/F, taken from Yin 2024 (L/h)") # Appendix 2 text ('V2, Q fixed based on ref 37') and ODESystem3.py line 53 Q = 0.548 L/h (Yin 2024 Table 2)
    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability F, taken from Yin 2024 (fraction)") # Appendix 2 text ('Bioavailability was set to 1, consistent with previous studies37')
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    tlag <- exp(ltlag)
    fdepot <- exp(lfdepot)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    alag(depot) <- tlag
    f(depot) <- fdepot

    # Dose in mg and volume in L give mg/L; multiplying by 1000 gives ug/L (= ng/mL),
    # matching Methods ('1000 * D(t) * C(t)' in ug/L) and ODESystem3.py line 201.
    Cc <- 1000 * central / vc
  })
}
