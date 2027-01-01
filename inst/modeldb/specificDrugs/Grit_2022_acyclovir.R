Grit_2022_acyclovir <- function() {
  description <- "Linked population PK/PD model of intravenous acyclovir and oral valacyclovir and varicella zoster virus (VZV) plasma viral-load decline in immunocompromised patients (Grit 2022, pilot study). PK: one-compartment model with first-order absorption of the oral prodrug (bioavailability F applied to the oral dose) and first-order elimination (rate constant Ke), no covariates. PD: the plasma viral load starts at an estimated initial condition and declines by a first-order drug-induced kill that is a sigmoid Emax function of the central acyclovir concentration; the observation is log10 copies/mL. Estimated with the Pmetrics non-parametric adaptive grid (NPAG); typical values are the means of the non-parametric marginal distributions and the IIV is a log-normal (logit-normal for F) approximation from the reported SDs. The PD layer was fitted to only 4 patients."
  reference <- paste(
    "Grit GF, Maertson AG, Knoester M, Toren-Wielema ML, Touw DJ.",
    "Shedding a Light on Acyclovir Pharmacodynamics: A",
    "Retrospective Analysis on Pharmacokinetic/Pharmacodynamic Modelling of",
    "Acyclovir for the Treatment of Varicella Zoster Virus Infection in",
    "Immunocompromised Patients: A Pilot Study. Pharmaceutics.",
    "2022;14(11):2311. doi:10.3390/pharmaceutics14112311."
  )
  vignette <- "Grit_2022_acyclovir"
  # oral valacyclovir into depot; IV acyclovir into central.
  dosing <- c("depot", "central")
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L",
    log10_viral_load = "log10 copies/mL"
  )

  compartmentData <- list(
    depot = list(
      analyte = "valacyclovir",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "acyclovir",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    virus = list(
      analyte = "VZV",
      units = "copies/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariatesDataExcluded <- list(
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Screened on the PK parameters and not retained (Supplementary Methods, 'PK model'); cohort median 87 (range 13-279) umol/L (Table S1).",
      source_name = "SER_CREAT"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened and not retained; cohort median 80 (range 14-140) kg (Table S1).",
      source_name = "WEIGHT"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened and not retained; 47% female (Table S1).",
      source_name = "GENDER"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened and not retained; cohort median 57 (range 2-81) years (Table S1).",
      source_name = "AGE"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      notes = "Screened and not retained; cohort median 175 (range 87-192) cm (Table S1, 'Length').",
      source_name = "HEIGHT"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened and not retained; cohort median 25.3 (range 14-46) kg/m^2 (Table S1).",
      source_name = "BMI"
    ),
    LBM = list(
      description = "Lean body mass",
      units = "kg",
      type = "continuous",
      notes = "Screened and not retained (Supplementary Methods).",
      source_name = "LBM"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Screened and not retained (Supplementary Methods).",
      source_name = "BSA"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Screened on the PK parameters and not retained; also listed in the #COV block of the PK/PD model code but not used in any of its equations. Cohort median 76 (range 26-255) mL/min/1.73 m^2 (Table S1).",
      source_name = "eGFR"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 43L,
    n_subjects_pd = 4L,
    n_observations = "96 acyclovir serum concentrations (PK); 23 measure points for the PK/PD fit",
    n_studies = 1L,
    age_range = "2-81 years (PK cohort); PD patients aged 2, 36, 60 and 69 years",
    age_median = "57 years",
    weight_range = "14-140 kg",
    weight_median = "80 kg",
    sex_female_pct = 47,
    disease_state = "Patients treated with oral valacyclovir and/or intravenous acyclovir for herpes simplex virus or VZV infection with acyclovir therapeutic drug monitoring (PK cohort). The PD cohort was 4 immunocompromised patients (chemotherapy, immunosuppressants, haematological disorders) with at least two positive plasma VZV viral loads; first measured viral loads 2.8-5.4 log10 copies/mL (Table 1).",
    dose_range = "Not reported. Administration route in the PK cohort: IV acyclovir only 14, valacyclovir only 17, both 12 patients (Table S1).",
    renal_function = "eGFR median 76 mL/min/1.73 m^2 (range 26-255); dialysis patients excluded. PD patients' eGFR 143, 131, 26 and 73 (Table 1).",
    regions = "The Netherlands (University Medical Center Groningen).",
    notes = "Retrospective single-centre TDM cohort, 1 January 2018 to 1 December 2021; acyclovir levels < 0.1 mg/L excluded. VZV viral loads converted from PCR Ct values with the EBV calibration line; lower limit of detection 1.4 log10 copies/mL. Sources: Methods 2.1-2.4, Table 1, Table S1."
  )

  ini({
    # All typical values are the MEAN of the Pmetrics NPAG non-parametric
    # marginal distribution (Table 2 for PK, n = 43; Table 3 for PD, n = 4);
    # the median is noted in each comment. The authors' Figure 1a predictions
    # used the mean.
    logitfdepot <- qlogis(0.443)
    label("Bioavailability of the oral valacyclovir dose FA, logit scale (unitless)") # Table 2 FA mean 0.443 (median 0.438, SD 0.226)
    lka <- log(0.601)
    label("Absorption rate constant Ka (1/h)") # Table 2 Ka mean 0.601 (median 0.557, SD 0.385)
    lvc <- log(44.298)
    label("Volume of distribution V (L)") # Table 2 V mean 44.298 (median 52.173, SD 16.351)
    lkel <- log(0.274)
    label("Elimination rate constant Ke (1/h)") # Table 2 Ke mean 0.274 (median 0.235, SD 0.191)

    # Table 3 prints the Kkmax unit as 'log10 copies/mL/h', but Equation 3 and
    # the supplement code multiply Kkmax by the viral load X3 (copies/mL), so
    # it acts as a first-order rate constant in 1/h.
    lkkill <- log(0.040)
    label("Maximal first-order rate of drug-induced viral kill Kkmax (1/h)") # Table 3 Kkmax mean 0.040 (median 0.020, SD 0.044)
    hill <- 6.29
    label("Hill coefficient of the kill function Hk (unitless)") # Table 3 Hk mean 6.29 (median 3.27, SD 5.29)
    lrbase_virus <- log(6442)
    label("Initial VZV viral load at time 0, IC (copies/mL)") # Table 3 IC mean 6442 (median 4661, SD 6029)
    lec50 <- log(10.50)
    label("Acyclovir concentration at half-maximal kill rate EC50 (mg/L)") # Table 3 EC50 mean 10.50 (median 8.37, SD 10.91)

    # IIV: NPAG reports each marginal distribution by mean and SD only, with no
    # covariances. Each SD/mean ratio (CV) is carried into a log-normal random
    # effect through omega^2 = log(CV^2 + 1); F is logit-normal with the delta
    # method omega^2 = (SD / (F * (1 - F)))^2. Approximation of a
    # non-parametric distribution; diagonal because no correlations are reported.
    etalogitfdepot ~ 0.838878 # Table 2 FA: (0.226 / (0.443 * 0.557))^2
    etalka ~ 0.34385 # Table 2 Ka CV 64.1%
    etalvc ~ 0.127729 # Table 2 V CV 36.9%
    etalkel ~ 0.396035 # Table 2 Ke CV 69.7%
    etalkkill ~ 0.792993 # Table 3 Kkmax CV 110%
    etahill ~ 0.534919 # Table 3 Hk CV 84.1%
    etalrbase_virus ~ 0.629083 # Table 3 IC CV 93.6%
    etalec50 ~ 0.732185 # Table 3 EC50 CV 103.9%

    # Residual error: the supplement code gives the Pmetrics assay-error
    # polynomials (PK SD = 0.1 + 0.1 * C mg/L with an additive lambda, initial
    # value 0.1; PD SD = 0.05 + 0.1 * Y log10 copies/mL with a multiplicative
    # gamma, initial value 5), but the final lambda and gamma are not
    # reported, so both outputs carry zero residual error.
    propSd <- fixed(0)
    label("Proportional residual SD of acyclovir concentration; final value not reported (fraction)")
    addSd <- fixed(0)
    label("Additive residual SD of acyclovir concentration; final value not reported (mg/L)")
    addSd_log10_viral_load <- fixed(0)
    label("Additive residual SD of the log10 viral load; final value not reported (log10 copies/mL)")
  })

  model({
    fdepot <- expit(logitfdepot + etalogitfdepot)
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    kel <- exp(lkel + etalkel)
    cl <- kel * vc

    kmax <- exp(lkkill + etalkkill)
    hill_i <- hill * exp(etahill)
    rbase <- exp(lrbase_virus + etalrbase_virus)
    ec50 <- exp(lec50 + etalec50)

    # Equations 1-2: valacyclovir doses into depot (F applied there), IV
    # acyclovir into central.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    f(depot) <- fdepot

    Cc <- central / vc

    # Equation 3: drug-induced first-order kill of the plasma viral load,
    # starting from the estimated initial condition IC (supplement code
    # '#INIT X(3)=IC'); no production term. Written with EC50^Hk as printed in
    # Equation 3 (the supplement code reads 'EC50*Hk'; see the vignette). Cc
    # is floored at 0 because a solver undershoot of central below zero raised
    # to a non-integer Hill power is NaN.
    cc_kill <- max(Cc, 0)
    kill <- kmax * cc_kill^hill_i / (cc_kill^hill_i + ec50^hill_i)
    d/dt(virus) <- -kill * virus
    virus(0) <- rbase

    log10_viral_load <- log10(virus)

    Cc ~ add(addSd) + prop(propSd)
    log10_viral_load ~ add(addSd_log10_viral_load)
  })
}
