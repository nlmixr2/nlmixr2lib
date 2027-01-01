Hirabatake_2022_everolimus <- function() {
  description <- paste(
    "Two-compartment oral pharmacokinetic model with first-order absorption",
    "and allometric body-weight scaling for whole-blood everolimus in",
    "Japanese patients with advanced or metastatic breast cancer receiving",
    "concomitant exemestane (Hirabatake 2022). Individual PK parameters",
    "were estimated for 18 patients by MAP Bayesian analysis in MW/Pharm++",
    "using the de Wit 2016 two-compartment base model as prior; the",
    "packaged typical values and log-normal inter-individual variances",
    "are derived from the reported cohort means and SDs across the 18",
    "individual Bayesian posteriors (allometrically standardized to 70 kg",
    "with fixed exponents 0.75 on CL/Q and 1 on V1/V2). Ka is fixed at",
    "0.643 1/h from de Wit 2016, bioavailability is anchored at 1",
    "(apparent oral PK), and no residual error model was published",
    "(propSd fixed at 0)."
  )
  reference <- paste(
    "Hirabatake M, Mizuno T, Kato H, Hashida T.",
    "Everolimus pharmacokinetics and exposure-response relationship in",
    "Japanese patients with advanced breast cancer.",
    "Front Pharmacol. 2022;13:984002.",
    "doi:10.3389/fphar.2022.984002. PMID: 36188563. PMCID: PMC9520775.",
    "Bayesian prior structure and fixed Ka taken from de Wit D et al.",
    "(2016) Cancer Chemother Pharmacol 78(1):63-71;",
    "doi:10.1007/s00280-016-3050-6; see modellib('deWit_2016_everolimus').",
    sep = " "
  )
  vignette <- "Hirabatake_2022_everolimus"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "everolimus",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "everolimus",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "everolimus",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed body weight used for allometric scaling of apparent",
        "clearance (CL/F) and intercompartmental clearance (Q/F) with",
        "exponent 0.75, and apparent central (V1/F) and peripheral (V2/F)",
        "volumes with exponent 1, referenced to 70 kg:",
        "Pi = Ppop * (BWi / 70)^power (Methods 'Pharmacokinetic analysis').",
        "Cohort median 51.8 kg, range 39.0-67.8 kg (Table 1)."
      ),
      source_name = "BW"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 18L,
    n_studies = 1L,
    n_observations = 72L,
    age_range = "42-85 years",
    age_median = "66 years",
    weight_range = "39.0-67.8 kg",
    weight_median = "51.8 kg",
    race_ethnicity = "Japanese (100%)",
    disease_state = paste(
      "Advanced or metastatic breast cancer (ECOG performance status 0 in",
      "18/18 patients; 1 metastatic site in 8 [44.4%], 2 in 5 [27.8%],",
      ">=3 in 5 [27.8%]; prior chemotherapy lines in advanced setting:",
      "1 in 2 [11.1%], 2 in 3 [16.7%], 3 in 6 [33.3%], >=4 in 7 [38.9%])."
    ),
    dose_range = paste(
      "Oral everolimus starting at 10 mg once daily (n = 12) or 5 mg once",
      "daily (n = 6), reduced to 5 mg/day, 2.5 mg/day, or 5 mg every",
      "alternate day for grade > 2 adverse events. Doses at steady-state",
      "PK sampling: 10 mg/day (n = 7), 5 mg/day (n = 6), 2.5 mg/day (n = 2),",
      "and 5 mg every alternate day (n = 3)."
    ),
    regions = "Japan (Kobe City Medical Center General Hospital)",
    co_medication = paste(
      "Exemestane (n = 18), gastric mucoprotectants (n = 11), vitamins",
      "including active vitamin D preparations (n = 10), analgesics (n = 9),",
      "antibacterial agents (n = 9), HMG-CoA reductase inhibitors (n = 8),",
      "and clarithromycin 200 mg twice daily for 7 days during therapy",
      "(n = 3); no CYP3A4 inducers."
    ),
    notes = paste(
      "Prospective observational PK study (November 2015 - November 2018;",
      "IRB Approval Number zn151103; demographics in Table 1). Sex was not",
      "explicitly tabulated in Table 1 (all 18 patients had advanced breast",
      "cancer treated with everolimus plus exemestane; both representative",
      "cases in Figure 3 were female). Whole blood was sampled at steady",
      "state (>= 2 weeks after initiation or last dose change) at pre-dose,",
      "1, 4, and 8 h post-dose (4 samples/patient, 72 samples total) and",
      "assayed by latex agglutination turbidimetric immunoassay (Nov 2015 -",
      "Sep 2016, n = 10) or electrochemiluminescence immunoassay (Oct 2016 -",
      "Nov 2018, n = 8; r = 0.972). Individual PK parameters were estimated",
      "by MAP Bayesian analysis in MW/Pharm++ using de Wit et al. (2016)",
      "priors (CL 20.3 L/h [CV 38.1%], V1 29.1 L [CV 87.3%], Q 60 L/h",
      "[CV 38.1%], V2 475 L [CV 87.3%], Ka 0.643 1/h). Table 3 reports the",
      "cohort mean and SD of the 18 individual Bayesian posteriors rather",
      "than a formal NLME population fit."
    )
  )

  ini({
    # ====================================================================
    # Structural PK parameters -- Hirabatake 2022 Table 3 ('Everolimus
    # pharmacokinetic parameter estimates') and Methods ('Pharmacokinetic
    # analysis'). Table 3 reports the cohort mean and SD of the 18
    # individual MAP Bayesian posterior estimates allometrically
    # standardized to 70 kg body weight. Apparent oral parameters (CL/F,
    # V1/F, Q/F, V2/F) with absolute bioavailability unknown (F = 1).
    # ====================================================================
    lcl <- log(11.7)
    label("Apparent oral clearance CL/F at 70 kg body weight (L/h)") # Table 3, row 'CL (L/h/70 kg)' Mean = 11.7 (SD 4.5, CV 38.5%, range 5.1-21.3)
    lvc <- log(54.0)
    label("Apparent central volume of distribution V1/F at 70 kg body weight (L)") # Table 3, row 'V1 (L/70 kg)' Mean = 54.0 (SD 31.2, CV 57.8%, range 9.9-103.6)
    lq <- log(42.2)
    label("Apparent intercompartmental clearance Q/F at 70 kg body weight (L/h)") # Table 3, row 'Q (L/h/70 kg)' Mean = 42.2 (SD 11.4)
    lvp <- log(309.4)
    label("Apparent peripheral volume of distribution V2/F at 70 kg body weight (L)") # Table 3, row 'V2 (L/70 kg)' Mean = 309.4 (SD 144.9)

    # First-order oral absorption rate constant taken from de Wit 2016 and
    # held constant across all analyses due to sparse absorption sampling.
    lka <- fixed(log(0.643))
    label("First-order oral absorption rate constant, taken from de Wit 2016 (1/h)") # Methods 'Pharmacokinetic analysis': Ka = 0.643 h^-1 from de Wit et al. (2016), held constant for all analyses

    # Bioavailability anchor (apparent oral PK; absolute F unknown).
    lfdepot <- fixed(log(1))
    label("Reference oral bioavailability anchor (fraction)") # Apparent oral PK parameters (CL/F, V1/F, Q/F, V2/F) with F anchored at 1 per de Wit 2016 prior

    # Allometric body-weight exponents (Methods 'Pharmacokinetic analysis':
    # Pi = Ppop * (BWi / 70)^power; 0.75 for CL and Q, 1 for V1 and V2).
    cov_wt_cl_q <- fixed(0.75)
    label("Allometric body weight exponent on CL and Q (unitless)") # Methods 'Pharmacokinetic analysis': power coefficient 0.75 for CL and intercompartmental clearance
    cov_wt_vc_vp <- fixed(1)
    label("Allometric body weight exponent on V1 and V2 (unitless)") # Methods 'Pharmacokinetic analysis': power coefficient 1 for V1 and V2

    # ====================================================================
    # Inter-individual variability -- derived from Table 3 natural-scale
    # cohort SD and Mean of the 18 individual Bayesian posteriors via
    # omega^2 = log(1 + (SD / Mean)^2). Diagonal only (no covariances
    # reported). Note that these represent empirical spread of individual
    # MAP Bayesian estimates rather than NLME omega estimates.
    # ====================================================================
    etalcl ~ log(1 + (4.5 / 11.7)^2)    # Table 3 'CL (L/h/70 kg)' Mean 11.7, SD 4.5 (CV 38.5% in text) -> omega^2 = 0.137959
    etalvc ~ log(1 + (31.2 / 54.0)^2)   # Table 3 'V1 (L/70 kg)' Mean 54.0, SD 31.2 (CV 57.8% in text) -> omega^2 = 0.288055
    etalq  ~ log(1 + (11.4 / 42.2)^2)   # Table 3 'Q (L/h/70 kg)' Mean 42.2, SD 11.4 (CV 27.0%) -> omega^2 = 0.070435
    etalvp ~ log(1 + (144.9 / 309.4)^2) # Table 3 'V2 (L/70 kg)' Mean 309.4, SD 144.9 (CV 46.8%) -> omega^2 = 0.198296

    # ====================================================================
    # Residual error -- not reported in Hirabatake 2022 (neither estimated
    # nor given as an assay-error polynomial in MW/Pharm++). Held at 0 so
    # simulations reflect structural + between-subject predictions without
    # inventing an assay variance.
    # ====================================================================
    propSd <- fixed(0)
    label("Proportional residual SD; not published in source (fraction)") # Methods / Table 3: no residual error model reported
  })

  model({
    # 1. Individual PK parameters with allometric scaling to 70 kg
    #    (Methods 'Pharmacokinetic analysis': Pi = Ppop * (BWi / 70)^power)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl_q
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc_vp
    q  <- exp(lq  + etalq)  * (WT / 70)^cov_wt_cl_q
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vc_vp

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # 3. Two-compartment oral disposition with first-order absorption and
    #    first-order elimination from the central compartment
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 4. Bioavailability anchor
    f(depot) <- exp(lfdepot)

    # 5. Observation: dose in mg, central volume in L -> mg/L;
    #    multiply by 1000 to obtain whole-blood everolimus in ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
