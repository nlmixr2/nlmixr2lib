Cortes_2025_bi1607 <- function() {
  description <- paste0(
    "Two-compartment population PK model with parallel linear and ",
    "Michaelis-Menten elimination and a direct Emax CD32b (FcgammaRIIB) ",
    "receptor occupancy PD model for intravenous BI-1607 in adults with ",
    "HER2-positive advanced solid tumors (Cortes 2025)"
  )
  reference <- paste(
    "Cortes J, Priego A, Garralda E, Rojas K, Lord SR, Goetze TO, Kuemmel S,",
    "Crabb SJ, Parra-Guillen ZP, Borggren M, Karlsson I, Lindahl D,",
    "Martensson L, Oldham R, Ropenga A, Teige I, Wallin J, Frendeus B,",
    "McAllister A. A First-in-Class mAb (BI-1607) Targeting FcgammaRIIB:",
    "Preclinical Data and First-in-Human Studies in Patients with",
    "HER2-Positive Advanced Solid Tumors.",
    "Clin Cancer Res. 2025;31(23):4953-4963.",
    "doi:10.1158/1078-0432.CCR-25-1348.",
    sep = " "
  )
  vignette <- "Cortes_2025_bi1607"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ng/mL (BI-1607 serum Cc); % (CD32b receptor occupancy RO)"
  )

  compartmentData <- list(
    central = list(
      analyte = "BI-1607",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "BI-1607",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 18L,
    n_studies = 1L,
    age_range = "46-77 years",
    age_median = "63 years",
    sex_female_pct = 77.8,
    race_ethnicity = c(White = 83.3, Unknown = 16.7),
    disease_state = "HER2-positive locally advanced, unresectable, or metastatic solid tumors (breast 44.4%, gastroesophageal/stomach 33.3%, uterus 11.1%, colorectal 5.6%, extramammary Paget's disease 5.6%); first-in-human phase 1 study (NCT05555251)",
    dose_range = "75, 225, 500, 700, and 900 mg IV infusion Q3W in combination with trastuzumab (8 mg/kg cycle 1, 6 mg/kg cycle 2+, given 1 day after BI-1607)",
    regions = "Spain (n = 13), United Kingdom (n = 3), Germany (n = 2)",
    notes = "Baseline demographics from Table 1 and Supplementary Table S1 (n = 18 treated patients: 4 male, 14 female; median age 63 years, range 46-77; 15 White non-Hispanic/Latino, 3 unknown/not reported; body weight not tabulated). One patient in the 900 mg cohort received 380 mg due to a grade 3 rash DLT. BI-1607 serum concentrations were assayed by validated ELISA (LLOQ 150 ng/mL; BLQ handled via the M3 method in NONMEM 7.5), and FcgammaRIIB (CD32b) receptor occupancy was measured by flow cytometry on peripheral-blood CD19+ B cells. No covariates were retained in the final model."
  )

  ini({
    # Structural PK parameters (Supplementary Figure S4A parameter table).
    lcl <- log(0.264); label("Linear clearance (L/day)") # Fig S4A: CL = 0.264 L/d (RSE 54.9%)
    lvc <- log(4.03); label("Central volume of distribution (L)") # Fig S4A: V1 = 4.03 L (RSE 26.6%)
    lq <- log(0.120); label("Intercompartmental clearance (L/day)") # Fig S4A: Q = 0.120 L/d (RSE 14.6%)
    lvp <- log(2.11); label("Peripheral volume of distribution (L)") # Fig S4A: V2 = 2.11 L (RSE 10.6%)
    lvmax <- log(13.3); label("Maximum rate of nonlinear elimination (mg/day)") # Fig S4A: VMAX = 13.3 mg/d (RSE 24.1%)
    lkm <- log(6100); label("BI-1607 serum concentration at half-maximal nonlinear elimination rate (ng/mL)") # Fig S4A & Results 'PK and RO': KM = 6100 ng/mL (RSE 28.5%)

    # Direct Emax CD32b (FcgammaRIIB) receptor occupancy PD parameters (Fig S4A).
    logitemax <- logit(0.808); label("Logit of maximum CD32b receptor occupancy fraction (unitless)") # Fig S4A & Results 'PK and RO': EMAX = 80.8% (RSE 8.2%), modeled on logit scale
    lec50 <- log(637); label("BI-1607 serum concentration at half-maximal CD32b receptor occupancy (ng/mL)") # Fig S4A & Results 'PK and RO': C50 = 637 ng/mL (RSE 51%)

    # IIV -- diagonal (Supplementary Figure S4A; Methods 'Statistical analyses').
    # CL and V1 modeled exponentially: omega^2 = log(CV^2 + 1).
    etalcl ~ 0.852541 # Fig S4A: CL IIV = 116% (RSE 57.4%); log(1.16^2 + 1)
    etalvc ~ 0.153278 # Fig S4A: V1 IIV = 40.7% (RSE 27.9%); log(0.407^2 + 1)
    # EMAX modeled additively in the logit domain (Fig S4A footnote 1):
    # reported IIV = 5.1% (RSE 34.7%) as CV% of EMAX -> delta-method
    # omega_logit = 0.051 / (1 - 0.808) = 0.265625; variance = 0.070557
    # (consistent with Fig S4B saturating IPRED range up to ~87% and Fig S4C 90% PI).
    etalogitemax ~ 0.070557 # Fig S4A: EMAX IIV = 5.1% (RSE 34.7%) on logit scale; (0.051 / (1 - 0.808))^2

    # Residual unexplained variability (Supplementary Figure S4A).
    expSd <- 0.241; label("Log-scale residual error SD on BI-1607 serum concentration (unitless)") # Fig S4A: RUV_BI-1607 (log ng/mL) = 0.241 (RSE 5.1%)
    addSd_RO <- 10.7; label("Additive residual error SD on CD32b receptor occupancy (%)") # Fig S4A: RUV_RO (%) = 10.7 (RSE 7.7%)
  })

  model({
    # 1. Individual PK and PD parameters
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    vmax <- exp(lvmax)
    km <- exp(lkm)
    emax <- 100 * expit(logitemax + etalogitemax)
    ec50 <- exp(lec50)

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Serum concentration in ng/mL (central amount in mg / vc in L = mg/L = 1000 ng/mL)
    Cc <- (central / vc) * 1000
    Cc_pos <- max(Cc, 0)

    # 4. ODE system (two-compartment with parallel linear and Michaelis-Menten elimination)
    d/dt(central) <- -kel * central - vmax * Cc_pos / (km + Cc_pos) - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Direct Emax CD32b (FcgammaRIIB) receptor occupancy (%)
    RO <- emax * Cc_pos / (ec50 + Cc_pos)

    # 6. Observations and residual error
    Cc ~ lnorm(expSd)
    RO ~ add(addSd_RO)
  })
}
