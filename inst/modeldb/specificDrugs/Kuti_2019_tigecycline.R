Kuti_2019_tigecycline <- function() {
  description <- paste(
    "Two-compartment linear IV population PK model for adjunctive tigecycline",
    "in critically ill hospitalized adults with bloodstream infection or",
    "ventilator-associated pneumonia caused by carbapenem-resistant",
    "Enterobacteriaceae (CRE) in Cohort 1 of the Phase 3 CARE Study",
    "(ACHN-490-007). Fitted nonparametrically with the NPAG algorithm in",
    "Pmetrics to 89 remnant plasma concentrations from 11 patients receiving",
    "standard (50 mg q12h after 100 mg load) or high-dose (100 mg q12h after",
    "200 mg load) IV tigecycline alongside plazomicin. Population CL and Vc",
    "means and SDs are taken from the Results text; intercompartmental transfer",
    "rate constants k12 (kcp) and k21 (kpc) and their IIVs are derived as the",
    "sample mean and SD of the 11 printed individual Bayesian posterior medians",
    "(Table 3 / Table S2) because population kcp and kpc summaries were not",
    "reported. Independent log-normal marginals are encoded, and unreported",
    "residual variability is carried as fixed(0).",
    sep = " "
  )
  reference <- paste(
    "Kuti JL, Kim A, Cloutier DJ, Nicolau DP. Evaluation of Plazomicin,",
    "Tigecycline, and Meropenem Pharmacodynamic Exposure against",
    "Carbapenem-Resistant Enterobacteriaceae in Patients with Bloodstream",
    "Infection or Hospital-Acquired/Ventilator-Associated Pneumonia from the",
    "CARE Study (ACHN-490-007). Infect Dis Ther. 2019;8(3):383-396.",
    "doi:10.1007/s40121-019-0251-4. PMID 31254273; PMCID PMC6702525.",
    "Population CL and Vc (mean +/- SD) are from Results p. 388; k12 (kcp) and",
    "k21 (kpc) are summarised from the 11 individual Bayesian posterior medians",
    "in Table 3 and Supplementary Table S2. Supplementary data (Tables S1-S4)",
    "also report raw plasma concentrations and steady-state AUC24.",
    sep = " "
  )
  vignette <- "Kuti_2019_tigecycline"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # No covariates were included in Kuti 2019's Pmetrics NPAG model. One
  # additional tigecycline patient without plasma samples (Patient 17) had CL
  # estimated using an external covariate equation from Rubino et al. (2010),
  # which is not part of the fitted Pmetrics model.
  covariateData <- list()

  compartmentData <- list(
    central     = list(analyte = "tigecycline", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tigecycline", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species        = "human",
    n_subjects     = 11L,
    n_studies      = 1L,
    age_range      = "33-84 years (all 15 CARE Cohort 1 patients; mean 67 +/- 13 years; tigecycline-subset age not reported separately)",
    weight_range   = "65-165 kg",
    weight_median  = "90 kg",
    height_range   = "148-185 cm",
    height_median  = "168 cm",
    sex_female_pct = 26.7,
    renal_function = "Baseline CrCL 18-196 mL/min (median 74 mL/min, mean 88.8 mL/min) across the 11 tigecycline PK patients; 4 of 11 received renal replacement therapy during the study (Table 1)",
    disease_state  = "Critically ill hospitalized adults with bloodstream infection (n = 8) or ventilator-associated pneumonia (n = 3) due to carbapenem-resistant Enterobacteriaceae (10 Klebsiella pneumoniae, 1 Enterobacter aerogenes); baseline APACHE II 16-25 (median 20) (Tables 1 and 2)",
    dose_range     = "Standard regimen (100 mg IV loading dose, then 50 mg IV q12h; n = 9) or high-dose regimen (200 mg IV loading dose, then 100 mg IV q12h; n = 2), given adjunctively with plazomicin for 2-15 days (Methods, Tables 1 and S3)",
    regions        = "Multicenter Phase 3 CARE Study (NCT01970371); post hoc PK analysis performed at Hartford Hospital, Hartford, CT, USA",
    notes          = paste(
      "Retrospective post hoc analysis of 15 evaluable plazomicin-treated",
      "patients from Cohort 1 of the CARE Study (12 received adjunctive",
      "tigecycline, 4 received meropenem, 1 received both). Sex (11/15 male,",
      "26.7% female) and age (67 +/- 13 years, range 33-84) are reported only",
      "for the 15-patient cohort; weight, height, CrCL, and APACHE II above",
      "are computed directly from Table 1 for the 11 tigecycline PK patients",
      "(Patients 3-12 and 16). Remnant K2EDTA plasma from plazomicin TDM was",
      "assayed by LC-MS/MS (Alturas Analytics; linear range 50-2000 ng/mL;",
      "QC CV <= 9.9%, bias <= 6.4%), yielding 89 samples for the Pmetrics NPAG",
      "fit (110 tigecycline rows appear in Table S1, 50.6-1390 ng/mL).",
      "Estimation was nonparametric (NPAG); the joint support-point density,",
      "parameter correlations, population kcp/kpc summaries, and assay error",
      "polynomial were not published."
    )
  )

  ini({
    # =====================================================================
    # STRUCTURAL PARAMETERS
    #
    # CL and Vc are the printed NPAG population means (Results p. 388).
    # Population summaries for kcp (k12) and kpc (k21) were not printed;
    # following maintainer policy for papers printing every individual
    # Bayesian posterior, k12 and k21 are set to the arithmetic mean of the
    # 11 individual posterior medians in Table 3 / Table S2. Following the
    # library's Pmetrics conventions (Joshi_2017_vancomycin_rat.R,
    # Sime_2019_tazobactam.R), each mean is carried as the median of a
    # log-normal marginal.
    # =====================================================================
    lcl  <- log(24.8);  label("Elimination clearance, CL (L/h)")                             # Results p. 388: mean +/- SD = 24.8 +/- 7.7 L/h (Pmetrics NPAG, n = 11)
    lvc  <- log(84.9);  label("Central volume of distribution, Vc (L)")                      # Results p. 388: mean +/- SD = 84.9 +/- 41.5 L (Pmetrics NPAG, n = 11)
    lk12 <- log(3.336); label("Transfer rate constant central to peripheral1, kcp (1/h)")    # Derived from Table 3 / Table S2 individual Bayesian posteriors (n = 11): mean 3.336, SD 2.144 1/h (range 1.045-7.885); population mean not published
    lk21 <- log(0.881); label("Transfer rate constant peripheral1 to central, kpc (1/h)")    # Derived from Table 3 / Table S2 individual Bayesian posteriors (n = 11): mean 0.881, SD 0.673 1/h (range 0.110-1.986); population mean not published

    # =====================================================================
    # INTER-INDIVIDUAL VARIABILITY
    #
    # CV = SD / mean converted to log-normal variance via omega^2 = log(CV^2 + 1).
    # Encoded as independent marginals because the NPAG support-point joint
    # distribution and parameter correlations were not published.
    # =====================================================================
    etalcl  ~ 0.092032 # Results p. 388, CL 24.8 +/- 7.7 L/h: CV = 7.7/24.8 = 31.0%; log(CV^2 + 1)
    etalvc  ~ 0.214253 # Results p. 388, Vc 84.9 +/- 41.5 L: CV = 41.5/84.9 = 48.9%; log(CV^2 + 1)
    etalk12 ~ 0.345825 # Table 3 / Table S2 individual posteriors (n = 11), kcp mean 3.3363, SD 2.1445 1/h: CV = 64.3%; log(CV^2 + 1)
    etalk21 ~ 0.459058 # Table 3 / Table S2 individual posteriors (n = 11), kpc mean 0.8812, SD 0.6726 1/h: CV = 76.3%; log(CV^2 + 1)

    # =====================================================================
    # RESIDUAL UNEXPLAINED VARIABILITY
    #
    # Neither the Pmetrics error model (gamma or lambda) nor an assay error
    # polynomial (C0-C3) was reported; Methods report only LC-MS/MS QC mean
    # %CV (<= 9.9%) and %bias (<= 6.4%). Carried as fixed(0) rather than
    # invented; an author query (kind: omission) is logged for the RUV and
    # population kcp/kpc values.
    # =====================================================================
    propSd <- fixed(0); label("Proportional residual SD, not reported in source (fraction)") # Not reported in Kuti 2019 (Pmetrics error model omitted; placeholder)
    addSd  <- fixed(0); label("Additive residual SD, not reported in source (mg/L)")         # Not reported in Kuti 2019 (Pmetrics error model omitted; placeholder)
  })

  model({
    # 1. Individual primary PK parameters (Table 3 parameterisation: CL, Vc, kcp, kpc)
    cl  <- exp(lcl + etalcl)
    vc  <- exp(lvc + etalvc)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)

    # 2. Micro-constant and clearance/volume equivalents
    kel <- cl / vc
    q   <- k12 * vc
    vp  <- q / k21

    # 3. Two-compartment IV ODE system (tigecycline infused into central)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 4. Observation and residual error (dose in mg, volume in L -> mg/L)
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
