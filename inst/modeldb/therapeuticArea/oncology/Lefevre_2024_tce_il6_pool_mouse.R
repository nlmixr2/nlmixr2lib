Lefevre_2024_tce_il6_pool_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Precursor-pool PKPD model (repurposed from",
    "Movin-Osswald and Hammarlund-Udenaes 1995) describing plasma",
    "interleukin-6 (IL-6) release and transient pool depletion following",
    "two repeated administrations of a CD3 T-cell engager (anti-HER2",
    "T-cell bispecific, 0.5 mg/kg IV in mammary tumor-bearing mice).",
    "Three ODEs couple a one-compartment linear PK model (V and CL held",
    "constant from Yu et al. 2019), a releasable cytokine precursor pool",
    "with Emax-stimulated drug release, and plasma IL-6 with first-order",
    "degradation (held constant from Frances et al. 2022). Estimated in",
    "Monolix (naive pool approach, proportional residual error, no IIV)",
    "against digitized mouse IL-6 data from Li et al. (2019) as the",
    "parsimonious comparator to modellib('Lefevre_2024_tce_il6_mouse_qsp').",
    sep = " "
  )
  reference <- paste(
    "Lefevre A, Parra-Guillen ZP, Troconiz IF, Boetsch C, Frances N.",
    "Mechanistic PKPD modeling to describe cytokine release associated",
    "with CD3 T-cell engager therapies. Front Immunol. 2024;15:1463915",
    "(epub 2025 Jan 17). doi:10.3389/fimmu.2024.1463915. PMID: 39896804;",
    "PMCID: PMC11782561.",
    "Supplementary Material: Pool model, Equations S1-S4, Table S.III,",
    "Figures S2-S3; digitized mouse IL-6 data from Li et al. (2019)",
    "Sci Transl Med 11(508):eaax8861 (Supplementary Table S.I).",
    sep = " "
  )
  vignette <- "Lefevre_2024_tce_cytokine_release"

  # Time is hours; dosing into `central` is in ug (0.5 mg/kg * 20 g = 10 ug);
  # drug concentration `Cc` is in ug/mL; `precursor1` and `il6` are in pg/mL.
  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ug/mL"
  )

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "anti-HER2 CD3 T-cell engager",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    precursor1 = list(
      analyte = "releasable interleukin-6 precursor pool",
      units = "pg/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    il6 = list(
      analyte = "interleukin-6",
      units = "pg/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (mammary tumor-bearing; IL-6 degradation rate borrowed from cynomolgus monkey)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "HER2-positive mammary tumor-bearing mice (in vivo IL-6 data from Li et al. 2019)",
    dose_range = "0.5 mg/kg IV (10 ug per 20 g mouse) given as two doses at intervals of 1, 7, 14, 21, or 28 days",
    notes = paste(
      "Estimated in Monolix 2021R2 using the naive pool approach (no",
      "inter-individual variability; standard errors computed by",
      "linearization) against six mean IL-6 time points digitized from",
      "Li et al. (2019) (Supplementary Table S.I). PK parameters (V, CL) and",
      "IL-6 degradation rate (kdeg) were held constant from Yu et al. (2019)",
      "and Frances et al. (2022), respectively.",
      sep = " "
    )
  )

  paper_specific_parameters <- c("lk_il6_release")

  ini({
    # PK parameters held constant (Supp Eq S1; main paper Table 1; Yu et al. 2019)
    lvc <- fixed(log(2.3)); label("Central volume of distribution; adapted from Yu et al. 2019 (mL)") # Table 1 & Supp Pool model text: V = 2.3 mL
    lcl <- fixed(log(0.025)); label("Systemic clearance; adapted from Yu et al. 2019 (mL/h)") # Table 1 & Supp Pool model text: CL = 0.025 mL/h

    # Pool-model PD parameters estimated in Monolix (Supp Table S.III)
    lemax <- log(95.5); label("Maximum TCE stimulation factor on IL-6 pool release (unitless)") # Supp Table S.III: Emax,cyt = 95.5 (RSE 35.7%)
    lec50 <- log(1.2); label("TCE plasma concentration for half-maximal IL-6 pool release (ug/mL)") # Supp Table S.III: EC50 = 1.2 ug/mL (RSE 33.6%)
    lksyn_il6_precursor <- log(3.92); label("Zero-order synthesis rate into the IL-6 precursor pool (pg/mL/h)") # Supp Table S.III: kin,cyt = 3.92 (RSE 4.90%; written kin,pool in Eqs S2-S3)
    lk_il6_release <- log(0.02); label("First-order baseline IL-6 release rate constant from the precursor pool (1/h)") # Supp Table S.III: kbaseline = 0.02 (RSE 8.09%)
    lkdeg <- fixed(log(0.41)); label("First-order plasma IL-6 degradation rate constant; from Frances et al. 2022 (1/h)") # Supp Table S.III: kdeg = 0.41 (fixed)

    # Residual error on plasma IL-6 (Supp Table S.III: proportional error parameter b)
    propSd_il6 <- 0.06; label("Proportional residual error on plasma IL-6 (fraction)") # Supp Table S.III: b = 0.06 (RSE 28.9%)
  })

  model({
    # 1. Structural parameters
    vc <- exp(lvc)
    cl <- exp(lcl)
    kel <- cl / vc

    emax <- exp(lemax)
    ec50 <- exp(lec50)
    ksyn_il6_precursor <- exp(lksyn_il6_precursor)
    k_il6_release <- exp(lk_il6_release)
    kdeg <- exp(lkdeg)

    # 2. Steady-state initial conditions (Supp Eqs S2-S3)
    precursor1(0) <- ksyn_il6_precursor / k_il6_release
    il6(0) <- ksyn_il6_precursor / kdeg

    # 3. Drug concentration and Emax release stimulation (Supp Eq S4)
    Cc <- central / vc
    cpla_pos <- max(Cc, 0)
    fKCyt_pool <- 1 + emax * (cpla_pos / (cpla_pos + ec50))

    # 4. ODE system (Supp Eqs S1-S3)
    d/dt(central) <- -kel * central
    d/dt(precursor1) <- ksyn_il6_precursor - k_il6_release * fKCyt_pool * precursor1
    d/dt(il6) <- k_il6_release * fKCyt_pool * precursor1 - kdeg * il6

    # 5. Residual error model (Supp Pool model text & Table S.III)
    il6 ~ prop(propSd_il6)
  })
}
