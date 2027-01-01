Carrot_2021_prostateCancer_psa <- function() {
  description <- paste(
    "Three-compartment kinetic-pharmacodynamic (K-PD) indirect-response model",
    "of prostate-specific antigen (PSA) kinetics during the first 100 days of",
    "androgen-deprivation therapy (ADT) with or without docetaxel in patients",
    "with recurrent prostate cancer after primary local therapy (phase III",
    "trial NCT00764166; PAGE 29 (2021) Abstr 9709). An arbitrary-unit treatment",
    "dose enters a K-PD depot compartment (C1) and a transit compartment (C2)",
    "sharing a single rate constant K; C2 inhibits zero-order PSA production",
    "(KPROD) via 1 - C2/(EC50 + C2), while PSA is eliminated first-order at",
    "rate KELIM from an estimated initial baseline PSA0E. No clinical covariate",
    "was retained. Log-scale additive residual error SD was not reported in",
    "the abstract or poster and is set to fixed(0)."
  )
  reference <- "Carrot A, Elaidi RT, Colomban O, Maillet D, Tod M, You B, Oudard S. Population K-PD modelling of PSA kinetics in patients with recurrent prostate cancer. PAGE 29 (2021) Abstr 9709 [www.page-meeting.org/?abstract=9709]."
  vignette <- "Carrot_2021_prostateCancer_psa"
  units <- list(
    time = "day",
    dosing = "a.u. (arbitrary K-PD dose, fixed to 1 per treatment administration)",
    concentration = "ng/mL"
  )

  compartmentData <- list(
    depot = list(
      analyte = "ADT with or without docetaxel (K-PD virtual treatment amount)",
      units = "a.u.",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "ADT with or without docetaxel (K-PD virtual treatment amount)",
      units = "a.u.",
      specimen = "not applicable",
      verified = TRUE
    ),
    psa = list(
      analyte = "prostate-specific antigen (PSA)",
      units = "ng/mL",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 177L,
    n_studies = 1L,
    age_range = "not reported in abstract or poster",
    weight_range = "not reported in abstract or poster",
    sex_female_pct = 0,
    disease_state = paste(
      "Recurrent prostate cancer with rising PSA levels after primary local",
      "therapy and high-risk factors for metastatic disease (N+, positive",
      "margins, Gleason >= 8, PSA velocity >= 0.75 ng/mL/year, PSA-DT <=",
      "6 months, or time to PSA recurrence < 12 months) without evidence of",
      "metastatic disease"
    ),
    dose_range = paste(
      "Androgen-deprivation therapy (ADT) with or without docetaxel (phase III",
      "trial NCT00764166, Oudard et al. JAMA Oncol 2019); no PK measurements",
      "available, so virtual K-PD dose is supplied in arbitrary units (1 a.u.",
      "per administration)"
    ),
    regions = "France (phase III trial NCT00764166)",
    notes = paste(
      "177 of 250 trial patients were selected for PSA kinetic modelling over",
      "the first 100 days of treatment (>= 3 PSA assays and PSA decline during",
      "the first 100 days). PSA was measured every 3 weeks (docetaxel arm) or",
      "every month (ADT-only arm) during treatment, and every 3 weeks after",
      "treatment until progression. 36.44% of PSA measurements were below the",
      "LLOQ (0.1 ng/mL). No clinical covariate improved the objective function",
      "(OF = 497.467). Full demographic distributions were not reported in the",
      "PAGE 29 abstract or poster."
    )
  )

  ini({
    # Population structural parameters (Poster Results table, 'Population
    # estimates' Median column; NONMEM 7.5.0 FOCEI + Laplace).
    # K-PD compartments C1 (depot) and C2 (transit1) share one rate constant K.
    lkel   <- log(2.13);   label("K-PD treatment kinetic rate constant K (1/day)")                                    # Poster Table, row 'K (day-1)': Median = 2.13 (SE 0.17, RSE 33.2%)
    lkin   <- log(0.0021); label("Zero-order PSA production rate KPROD; poster prints 1/day (ng/mL/day)")             # Poster Table, row 'KPROD (day-1)': Median = 0.0021 (SE 0.0004, RSE 19.2%)
    lec50  <- log(0.38);   label("K-PD transit concentration for 50% inhibition of PSA production EC50 (unitless)")   # Poster Table, row 'EC50 (AU)': Median = 0.38 (SE 0.15, RSE 42.3%)
    lrbase <- log(4.22);   label("Initial PSA concentration PSA0E (ng/mL)")                                           # Poster Table, row 'PSA0E (ng.mL-1)': Median = 4.22 (SE 0.55, RSE 13.03%)
    lkout  <- log(0.081);  label("PSA elimination rate constant KELIM (1/day)")                                       # Poster Table, row 'KELIM (day-1)': Median = 0.081 (SE 0.0035, RSE 4.3%)

    # Inter-individual variability (Poster Results bullet: 'Standard deviation
    # scale: variance'; Table 'Inter-individual estimates' Median column).
    # Diagonal log-normal omega^2 variances; no off-diagonal covariances reported.
    etalkel   ~ 0.064  # Poster Table, row 'K (day-1)': IIV variance = 0.064 (SE 0.044, RSE 69.4%, shrinkage 97.3%)
    etalkin   ~ 4.26   # Poster Table, row 'KPROD (day-1)': IIV variance = 4.26 (SE 0.66, RSE 15.6%, shrinkage 18.1%)
    etalec50  ~ 0.14   # Poster Table, row 'EC50 (AU)': IIV variance = 0.14 (SE 0.11, RSE 75.9%, shrinkage 97.3%)
    etalrbase ~ 1.68   # Poster Table, row 'PSA0E (ng.mL-1)': IIV variance = 1.68 (SE 0.27, RSE 16.3%, shrinkage 13.3%)
    etalkout  ~ 0.12   # Poster Table, row 'KELIM (day-1)': IIV variance = 0.12 (SE 0.022, RSE 17.9%, shrinkage 26.9%)

    # Residual error: Poster Results states PSA was log-transformed with an
    # additive error model and LLOQ = 0.1 ng/mL (36.44% BLQ), equivalent to
    # lnorm() on the linear PSA scale. Neither the abstract nor the poster
    # reports the residual error SD estimate; encoded as fixed(0) per
    # convention (see vignette Assumptions and deviations).
    expSd <- fixed(0); label("Additive residual SD on log-transformed PSA; unreported in source (unitless)") # Poster Results: additive error on log scale with LLOQ = 0.1 ng/mL, value not reported
  })

  model({
    kel   <- exp(lkel + etalkel)
    kin   <- exp(lkin + etalkin)
    ec50  <- exp(lec50 + etalec50)
    rbase <- exp(lrbase + etalrbase)
    kout  <- exp(lkout + etalkout)

    # Poster Materials & Methods ODE system:
    # C1 (Blood / depot) = depot; C2 (Transit / unobserved treatment
    # concentration) = transit1; PSA = psa.
    # Initial conditions: C1(0) = 0, C2(0) = 0, PSA(0) = PSA0E.
    d/dt(depot)    <- -kel * depot
    d/dt(transit1) <-  kel * depot - kel * transit1
    effect         <- 1 - transit1 / (ec50 + transit1)
    psa(0)         <- rbase
    d/dt(psa)      <- kin * effect - kout * psa

    psa ~ lnorm(expSd)
  })
}
