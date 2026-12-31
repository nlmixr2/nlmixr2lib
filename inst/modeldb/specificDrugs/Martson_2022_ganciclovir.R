Martson_2022_ganciclovir <- function() {
  description <- "Linked population PK/PD model of intravenous ganciclovir and oral valganciclovir and cytomegalovirus (CMV) plasma viral-load decline in adult haematopoietic-stem-cell and solid-organ transplant recipients (Martson 2022). PK: two-compartment model with first-order absorption of the oral prodrug (bioavailability F applied to the valganciclovir dose in mg) and first-order elimination, with clearance linear in the CKD-EPI eGFR, CL = CL0 + CL1 * eGFR. PD: the plasma viral load starts at an estimated initial condition (patients assumed at viral steady state, production equal to clearance) and declines by a first-order drug-induced kill that is a sigmoid Emax function of the central ganciclovir concentration; the observation is log10 copies/mL. Estimated with the Pmetrics non-parametric adaptive grid (NPAG); typical values are the means of the non-parametric marginal distributions and the IIV is a log-normal (logit-normal for F) approximation from the reported SDs."
  reference <- paste(
    "Martson AG, Sturkenboom MGG, Knoester M, van der Werf TS, Alffenaar JWC,",
    "Hope W; GATEWAY-1 Study Consortium. Standard ganciclovir dosing results in",
    "slow decline of cytomegalovirus viral loads. J Antimicrob Chemother.",
    "2022;77(2):466-473. doi:10.1093/jac/dkab419."
  )
  vignette <- "Martson_2022_ganciclovir"
  # oral valganciclovir into depot; IV ganciclovir into central.
  dosing <- c("depot", "central")
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L",
    log10_viral_load = "log10 copies/mL"
  )

  compartmentData <- list(
    depot = list(
      analyte = "valganciclovir",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ganciclovir",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "ganciclovir",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    virus = list(
      analyte = "CMV",
      units = "copies/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    CRCL = list(
      description = "Estimated glomerular filtration rate from the creatinine CKD-EPI equation",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters clearance as the through-origin linear relationship CL = CL0 + CL1 * eGFR (Martson 2022 Equation 4), so CL0 is the clearance at eGFR 0. Cohort median 69 mL/min/1.73 m^2 (IQR 55-100; Table 1); the Monte Carlo simulations used a median of 71.1 (range 51.9-90.3).",
      source_name = "eGFR"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 85L,
    n_subjects_pd = 17L,
    n_observations = "306 ganciclovir concentrations (PK); 69 log10 CMV viral loads (PD)",
    n_studies = 1L,
    age_range = "IQR 46-64 years (adults >= 18 years)",
    age_median = "57 years",
    weight_range = "IQR 61.5-83.5 kg",
    weight_median = "72.6 kg",
    sex_female_pct = 43.5,
    disease_state = "Adult transplant recipients receiving ganciclovir or valganciclovir as CMV prophylaxis (43.5%) or pre-emptive therapy / treatment (56.5%): HSCT 28%, lung 14%, liver 12%, kidney 10%, heart 6%, small intestine 3%, combined SOT 4% (Table 1). The PD sub-cohort was 17 patients on CMV treatment (11 allogeneic HSCT, 3 liver, 2 kidney, 1 heart) with a median starting viral load of 3.01 log10 copies/mL (Table 2).",
    dose_range = "Oral valganciclovir 900 mg twice daily or IV ganciclovir 5 mg/kg twice daily (1-h infusion) on day 1, then eGFR-adjusted maintenance (oral 450 mg twice daily down to 450 mg every other day; IV 2.5 mg/kg twice daily down to 1.25 mg/kg once daily).",
    renal_function = "eGFR (CKD-EPI) median 69 mL/min/1.73 m^2 (IQR 55-100); concentrations measured during renal replacement therapy were excluded.",
    regions = "The Netherlands (University Medical Center Groningen).",
    notes = "Observational therapeutic-drug-monitoring cohort; routine trough (oral and IV) and post-infusion peak (IV) concentrations measured by LC-MS/MS (LLOQ 0.1 mg/L) and plasma CMV viral loads by in-house PCR. Sources: Martson 2022 Methods ('Patients', 'Drug, dose and schedule'), Results Table 1 (PK cohort) and Table 2 (PD cohort)."
  )

  ini({
    # All typical values are the MEAN of the Pmetrics NPAG non-parametric
    # marginal distribution (Table 3 for PK, n = 85; Table 4 for PD, n = 17);
    # the median is noted in each comment. The authors' Figure 3 simulated
    # cohort starts at a median of about 4.6 log10 copies/mL, which matches a
    # log-normal initial condition centred on the Table 4 mean IC (50 086
    # copies/mL = 4.70 log10) rather than on the median (756 = 2.88 log10).
    logitfdepot <- qlogis(0.419)
    label("Bioavailability of the oral valganciclovir dose, logit scale (unitless)") # Table 3 F mean 0.419 (median 0.356, SD 0.255)
    lka <- log(1.169)
    label("Absorption rate constant ka (1/h)") # Table 3 Ka mean 1.169 (median 0.201, SD 2.214)
    lvc <- log(24.272)
    label("Central volume of distribution Vc (L)") # Table 3 V mean 24.272 (median 23.722, SD 16.026)
    lcl_nonrenal <- log(1.349)
    label("Clearance intercept CL0 at eGFR 0 (L/h)") # Table 3 CL0 mean 1.349 (median 0.786, SD 1.906)
    cov_crcl_cl_renal <- 0.060
    label("Clearance slope CL1 per unit eGFR (L/h/(mL/min/1.73 m^2))") # Table 3 CL1 mean 0.060 (median 0.066, SD 0.029)
    lk12 <- log(6.461)
    label("Central-to-peripheral rate constant KCP (1/h)") # Table 3 KCP mean 6.461 (median 7.003, SD 4.811)
    lk21 <- log(7.003)
    label("Peripheral-to-central rate constant KPC (1/h)") # Table 3 KPC mean 7.003 (median 5.701, SD 6.235)

    # Table 4 prints the Kkmax unit as 'log10 copies/mL/h', but Equation 5
    # multiplies Kkmax by the viral load X4 (copies/mL), so it acts as a
    # first-order rate constant in 1/h.
    lkkill <- log(0.01)
    label("Maximal first-order rate of drug-induced viral kill Kkmax (1/h)") # Table 4 Kkmax mean 0.01 (median 0.01, SD 0.01)
    hill <- 2.56
    label("Hill coefficient of the kill function Hk (unitless)") # Table 4 Hk mean 2.56 (median 1.74, SD 3.24)
    lrbase_virus <- log(50086.37)
    label("Initial CMV viral load at time 0, IC (copies/mL)") # Table 4 IC mean 50 086.37 (median 756.05, SD 131 481.69)
    lec50 <- log(13.86)
    label("Ganciclovir concentration at half-maximal kill rate EC50 (mg/L)") # Table 4 EC50 mean 13.86 (median 16.76, SD 8.03)

    # IIV: NPAG reports each marginal distribution by mean and SD only, with no
    # covariances. Each SD/mean ratio (CV) is carried into a log-normal random
    # effect through omega^2 = log(CV^2 + 1); F is logit-normal with the delta
    # method omega^2 = (SD / (F * (1 - F)))^2. Approximation of a
    # non-parametric distribution; diagonal because no correlations are reported.
    etalogitfdepot ~ 1.097236 # Table 3 F: (0.255 / (0.419 * 0.581))^2
    etalka ~ 1.52322 # Table 3 Ka CV 189.4%
    etalvc ~ 0.361828 # Table 3 V CV 66.0%
    etalcl_nonrenal ~ 1.09737 # Table 3 CL0 CV 141.3%
    etacov_crcl_cl_renal ~ 0.209946 # Table 3 CL1 CV 48.3%
    etalk12 ~ 0.441129 # Table 3 KCP CV 74.5%
    etalk21 ~ 0.583719 # Table 3 KPC CV 89.0%
    etalkkill ~ 0.693147 # Table 4 Kkmax CV 100%
    etahill ~ 0.956206 # Table 4 Hk CV 126.6%
    etalrbase_virus ~ 2.06574 # Table 4 IC CV 262.5%
    etalec50 ~ 0.289428 # Table 4 EC50 CV 57.9%

    # Residual error: the Pmetrics assay-error polynomials and the
    # gamma/lambda terms of the fits are not reported, so both outputs carry
    # zero residual error.
    propSd <- fixed(0)
    label("Proportional residual SD of ganciclovir concentration; not reported in the source (fraction)")
    addSd <- fixed(0)
    label("Additive residual SD of ganciclovir concentration; not reported in the source (mg/L)")
    addSd_log10_viral_load <- fixed(0)
    label("Additive residual SD of the log10 viral load; not reported in the source (log10 copies/mL)")
  })

  model({
    fdepot <- expit(logitfdepot + etalogitfdepot)
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    cl_nonrenal <- exp(lcl_nonrenal + etalcl_nonrenal)
    cl_renal_slope <- cov_crcl_cl_renal * exp(etacov_crcl_cl_renal)
    # Equation 4
    cl <- cl_nonrenal + cl_renal_slope * CRCL
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    kel <- cl / vc

    kmax <- exp(lkkill + etalkkill)
    hill_i <- hill * exp(etahill)
    rbase <- exp(lrbase_virus + etalrbase_virus)
    ec50 <- exp(lec50 + etalec50)

    # Equations 1-3: valganciclovir doses into depot (F applied there), IV
    # ganciclovir infusions into central.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- fdepot

    Cc <- central / vc

    # Equation 5: drug-induced first-order kill of the plasma viral load,
    # starting from the estimated initial condition IC. Production and natural
    # clearance are assumed balanced (viral steady state), so no other term.
    # Cc is floored at 0 because a solver undershoot of central below zero
    # raised to a non-integer Hill power is NaN.
    cc_kill <- max(Cc, 0)
    kill <- kmax * cc_kill^hill_i / (cc_kill^hill_i + ec50^hill_i)
    d/dt(virus) <- -kill * virus
    virus(0) <- rbase

    log10_viral_load <- log10(virus)

    Cc ~ add(addSd) + prop(propSd)
    log10_viral_load ~ add(addSd_log10_viral_load)
  })
}
