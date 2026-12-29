Sawe_2023_levofloxacin <- function() {
  description <- paste(
    "One-compartment population PK model for oral levofloxacin in South",
    "African adults treated for rifampicin-resistant tuberculosis (RR-TB)",
    "in the BEAT Tuberculosis trial (Sawe 2023 PAGE 31 poster interim",
    "analysis; n = 25). First-order absorption with a lag time feeds a",
    "one-compartment disposition model with first-order elimination.",
    "Clearance and volume are scaled allometrically by fat-free mass with",
    "fixed exponents 0.75 and 1 and the cohort-median 43.6 kg as",
    "reference; HIV status and Cockcroft-Gault creatinine clearance had",
    "no significant effect. Between-subject variability is retained on CL",
    "only; between-occasion variability is carried on ka, lag time, and",
    "F, with the BOV on F inflated 2.46-fold on the unobserved-dose",
    "occasion preceding the pre-dose trough. Bioavailability is fixed at",
    "1, with combined proportional and additive residual error.",
    sep = " "
  )
  reference <- paste(
    "Sawe S, Gausi K, Court R, Badat T, Poswa A, Novem L, Economou T,",
    "Maartens G, Conradie F, Denti P.",
    "Population pharmacokinetics of levofloxacin in South African adults",
    "treated for rifampicin-resistant tuberculosis.",
    "PAGE 31 (2023) Abstr 10538 [www.page-meeting.org/?abstract=10538].",
    sep = " "
  )
  vignette <- "Sawe_2023_levofloxacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Verified against Sawe 2023 poster Figure 3 (Absorption compartment ->
  # Central compartment -> Clearance) and abstract Methods (blood samples
  # assayed for levofloxacin concentrations in mg/L).
  compartmentData <- list(
    depot = list(analyte = "levofloxacin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "levofloxacin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Cohort median 43.6 kg (range 27.3-51.2 kg, poster Figure 2); 43.6",
        "kg is the allometric normalisation reference (poster Table 1",
        "footnote a; poster Results equations CL = TVCL * (FFM/TVFFM)^0.75",
        "and V = TVV * (FFM/TVFFM)). Allometric scaling with FFM",
        "significantly outperformed total body weight (abstract Results:",
        "dOFV = -37.4). Exponents are fixed to 0.75 on CL and 1 on V.",
        sep = " "
      ),
      source_name = "FFM"
    ),
    OCC = list(
      description = "Sampling-occasion indicator: 1 = unobserved self-reported dose preceding the pre-dose trough, 2 = observed clinic dose and post-dose profile",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Each participant in this interim adult intensive-PK analysis",
        "contributed one PK sampling visit after approximately 4 weeks of",
        "treatment (pre-dose and 2, 4, 6, 8, 10, and 24 h post-dose),",
        "spanning two dosing occasions: occasion 1 (preceding self-reported",
        "home dose and its pre-dose trough sample) and occasion 2",
        "(observed clinic dose on the sampling day and the subsequent",
        "post-dose profile). Decomposed inside model() into binary",
        "indicators oc1 and oc2 selecting the per-occasion BOV etas on",
        "log-ka, log-tlag, and log-F. Occasion 1 carries the 2.46-fold",
        "inflated BOV on F for unobserved doses (poster Table 1 footnote",
        "d). Pass OCC = 2 for prospective simulations in which every dose",
        "is observed.",
        sep = " "
      ),
      source_name = "OCC"
    )
  )

  # Covariates screened by Sawe 2023 and not retained in the final model, plus
  # demographic descriptors reported in poster Figure 2. Documentation only:
  # none of these is referenced in model().
  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Poster Figure 2 median 54.5 kg (range 37.0-67.9 kg; submitted",
        "abstract n = 16 median 51 kg, IQR 43-57 kg). Tested as an",
        "allometric size descriptor and outperformed by fat-free mass",
        "(abstract Results: dOFV = -37.4 for FFM vs WT). Governs the",
        "weight-banded daily dose (750 mg for 34-50 kg; 1000 mg for >50",
        "kg).",
        sep = " "
      )
    ),
    CRCL = list(
      description = "Creatinine clearance (Cockcroft-Gault, raw mL/min, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      notes = paste(
        "Poster Figure 2 median 109 mL/min (range 43.3-198 mL/min;",
        "submitted abstract n = 16 median 89 mL/min, IQR 71-115 mL/min).",
        "Estimated using the Cockcroft-Gault formula; tested on",
        "levofloxacin clearance and did not significantly improve the",
        "model fit (abstract Results; poster Methods).",
        sep = " "
      )
    ),
    HIV_POS = list(
      description = "HIV-positive status indicator: 1 = HIV-positive, 0 = HIV-negative",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "13 of 25 participants (52%) living with HIV in the poster cohort",
        "(poster Figure 2; abstract n = 16 notes all HIV-positive",
        "participants received dolutegravir-based antiretroviral therapy).",
        "Tested on levofloxacin clearance and did not significantly",
        "improve the model fit (abstract Results; poster Methods).",
        sep = " "
      )
    ),
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Poster Figure 2 median 36.0 years (range 20.0-51.0 years;",
        "submitted abstract n = 16 median 36 years, IQR 30-42 years).",
        "Reported as a baseline demographic descriptor; not a covariate in",
        "the final model.",
        sep = " "
      )
    ),
    SEXF = list(
      description = "Biological sex: 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "12 of 25 participants (48%) female in the poster cohort (poster",
        "Figure 2). Reported as a baseline demographic descriptor; not a",
        "covariate in the final model.",
        sep = " "
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 25L,
    n_studies = 1L,
    age_range = "20.0-51.0 years (poster Figure 2: median 36.0 years)",
    weight_range = "37.0-67.9 kg (poster Figure 2: median 54.5 kg)",
    ffm_range = "27.3-51.2 kg (poster Figure 2: median 43.6 kg)",
    crcl_range = "43.3-198 mL/min (poster Figure 2: median 109 mL/min, Cockcroft-Gault)",
    sex_female_pct = 48,
    n_hiv_positive = 13L,
    disease_state = paste(
      "South African adults (>= 18 years) treated for rifampicin-resistant",
      "tuberculosis (RR-TB) in the BEAT Tuberculosis phase 3 open-label",
      "randomized controlled trial (ClinicalTrials.gov NCT04062201)."
    ),
    dose_range = paste(
      "Levofloxacin 750 mg/24 h (34-50 kg) or 1000 mg/24 h (>50 kg) orally",
      "once daily by body-weight band (poster Figure 2; abstract Methods",
      "also mentions 500 mg in the trial dosing schedule)."
    ),
    regions = "South Africa (intensively sampled at Jose Pearson TB Hospital, Port Elizabeth; trial also recruited at King Dinuzulu Hospital, Durban)",
    co_medication = paste(
      "BEAT Tuberculosis study regimen: bedaquiline, delamanid,",
      "clofazimine, linezolid, and levofloxacin. 13 of 25 participants",
      "(52%) were living with HIV on antiretroviral therapy (abstract",
      "notes dolutegravir-based ART in the initial n = 16 cohort)."
    ),
    notes = paste(
      "Poster analysis (n = 25) includes 9 additional participants",
      "enrolled later in BEAT Tuberculosis beyond the submitted PAGE 2023",
      "abstract (n = 16, 112 concentrations, 6.25% BLQ). Intensive",
      "sampling at 0 (pre-dose), 2, 4, 6, 8, 10, and 24 h post-dose after",
      "approximately 4 weeks of treatment. Assayed by HPLC-MS/MS with LLOQ",
      "0.0781 mg/L; BLQ concentrations were imputed at LLOQ/2 (Beal M6)",
      "with additive error inflated by 50% of LLOQ. Fitted in NONMEM 7.5.1",
      "(FOCE-I), PsN 5.3.1, Pirana 2.9.9, and R 4.2.2, with empirical 95%",
      "CIs from Sampling Importance Resampling (SIR)."
    )
  )

  ini({
    # Structural PK parameters from Sawe 2023 poster Table 1. Typical values
    # of CL and V refer to a subject with fat-free mass 43.6 kg (poster Table
    # 1 footnote a).
    lcl     <- log(5.98);      label("Typical apparent oral clearance CL/F at FFM 43.6 kg (L/h)")        # Sawe 2023 poster Table 1: Clearance = 5.98 L/h (95% CI 5.40-6.55)
    lvc     <- log(93.9);      label("Typical apparent volume of distribution V/F at FFM 43.6 kg (L)")   # Sawe 2023 poster Table 1: Volume of distribution = 93.9 L (95% CI 87.3-101)
    lka     <- log(1.10);      label("Absorption rate constant ka from depot to central (1/h)")          # Sawe 2023 poster Table 1: Absorption rate constant = 1.10 1/h (95% CI 0.783-1.54)
    ltlag   <- log(1.09);      label("Absorption lag time (h)")                                          # Sawe 2023 poster Table 1: Lag time = 1.09 h (95% CI 0.847-1.36)
    lfdepot <- fixed(log(1));  label("Bioavailability F of the depot (unitless)")                        # Sawe 2023 poster Table 1: Bioavailability, F = 1 (fixed)

    # Allometric exponents on fat-free mass, fixed to their theory-based
    # values (abstract Methods: 'fixed exponent of 0.75' on CL and 'fixed
    # exponent of 1' on V; poster Results equations with TVFFM = 43.6 kg).
    cov_ffm_cl <- fixed(0.75); label("Allometric exponent on (FFM / 43.6) for CL (unitless)")              # Sawe 2023 poster Results equations and abstract Methods: (FFM / 43.6)^0.75
    cov_ffm_vc <- fixed(1);    label("Allometric exponent on (FFM / 43.6) for V (unitless)")               # Sawe 2023 poster Results equations and abstract Methods: (FFM / 43.6)^1

    # Between-subject variability (BSV). Retained on CL only (poster Table 1
    # leaves Variability blank for V).
    #
    # NOTE ON VARIANCE SCALE. Poster Table 1 footnote c explicitly defines
    # the printed %CV as %CV = sqrt(omega^2) * 100, where omega^2 is the
    # variance on the log-parameter scale. Thus omega^2 = (%CV / 100)^2, and
    # the log-normal conversion log(CV^2 + 1) must NOT be applied.
    etalcl ~ 0.039601 # Sawe 2023 poster Table 1: BSV on CL = 19.9% (95% CI 15.6-24.9); 0.199^2 = 0.039601

    # Between-occasion variability (BOV) on ka and lag time. Shared variance
    # across the two occasions (occasion 1 estimated; occasion 2 fixed equal
    # per NONMEM SAME block).
    etaiov_ka_1   ~ 0.487204        # Sawe 2023 poster Table 1: BOV on ka = 69.8% (95% CI 53.3-89.7); 0.698^2 = 0.487204
    etaiov_ka_2   ~ fixed(0.487204) # occasion 2; same variance as occasion 1
    etaiov_tlag_1 ~ 0.156816        # Sawe 2023 poster Table 1: BOV on lag time = 39.6% (95% CI 26.7-51.3); 0.396^2 = 0.156816
    etaiov_tlag_2 ~ fixed(0.156816) # occasion 2; same variance as occasion 1

    # Between-occasion variability on F. Poster Table 1 reports BOV on F =
    # 16.7% (95% CI 12.9-21.0; 0.167^2 = 0.027889) for observed doses
    # (occasion 2), and a multiplicative scaling factor of 2.46-fold (95% CI
    # 1.56-3.71; footnote d) increasing the BOV in F for unobserved doses
    # preceding pre-dose troughs (occasion 1). Scaling the normal deviate by
    # 2.46 multiplies its variance by 2.46^2: 2.46^2 * 0.167^2 = 0.168773
    # (equivalently 41.1% on the Table 1 %CV scale).
    etaiov_fdepot_1 ~ fixed(0.168773) # unobserved-dose occasion: 2.46^2 * 0.167^2; poster Table 1 scaling factor 2.46 (95% CI 1.56-3.71)
    etaiov_fdepot_2 ~ 0.027889        # Sawe 2023 poster Table 1: BOV on F = 16.7% (95% CI 12.9-21.0); 0.167^2 = 0.027889 (observed clinic dose)

    # Combined proportional and additive residual error on the linear
    # concentration scale (mg/L). BLQ-only +50% LLOQ inflation (Beal M6
    # fitting device, abstract Methods) is omitted for forward simulation.
    addSd  <- 0.233;  label("Additive residual error (mg/L)")          # Sawe 2023 poster Table 1: Additive error = 0.233 mg/L (95% CI 0.0906-0.381)
    propSd <- 0.0798; label("Proportional residual error (fraction)")  # Sawe 2023 poster Table 1: Proportional error = 7.98% (95% CI 6.70-9.59)
  })

  model({
    # 1. Occasion indicators (binary decomposition of OCC).
    # OCC = 1 is the unobserved self-reported dose preceding the pre-dose
    # trough; OCC = 2 is the observed clinic dose on the PK sampling day.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)

    # 2. Per-occasion BOV etas on absorption parameters and bioavailability.
    iov_ka     <- oc1 * etaiov_ka_1     + oc2 * etaiov_ka_2
    iov_tlag   <- oc1 * etaiov_tlag_1   + oc2 * etaiov_tlag_2
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2

    # 3. Individual structural PK parameters. Allometric scaling on
    # fat-free mass with reference 43.6 kg; BSV on CL only.
    cl   <- exp(lcl + etalcl) * (FFM / 43.6)^cov_ffm_cl
    vc   <- exp(lvc)          * (FFM / 43.6)^cov_ffm_vc
    ka   <- exp(lka   + iov_ka)
    tlag <- exp(ltlag + iov_tlag)
    fbio <- exp(lfdepot + iov_fdepot)

    # 4. Micro-constants and ODE system (one-compartment disposition with
    # first-order absorption, lag time, and first-order elimination).
    kel <- cl / vc
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 5. Bioavailability and absorption lag time applied to depot.
    f(depot)    <- fbio
    alag(depot) <- tlag

    # 6. Observation and error. Dose in mg and V in L give Cc in mg/L.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
