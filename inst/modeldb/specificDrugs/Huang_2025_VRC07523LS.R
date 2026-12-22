Huang_2025_VRC07523LS <- function() {
  description <- "Two-compartment population PK model for VRC07-523LS (HIV-1 broadly neutralizing monoclonal antibody) in healthy adults after IV or SC administration (Huang 2025)"
  reference <- paste(
    "Huang Y, Zhang L, Gelderblom H, Seaton KE, Yates NL, Paez CA, Karuna ST,",
    "Andrew P, Gamble T, Robinson ST, Ledgerwood JE, Hyrien O, Walsh SR,",
    "Gay CL, Gwira JA, Spiegel H, Sobieszczyk ME, Mannheimer SB, Edupuganti S,",
    "Caskey M, Siegel M, Kelley CF, Baden LR, Yu C, Gao F, Goepfert P,",
    "McElrath MJ, De Rosa S, Cohen MS, Corey L, Gilbert PB, Koup RA,",
    "Tomaras GD. Fixed dosing versus weight-based dosing of HIV-1",
    "prophylactic monoclonal antibodies in adults: a post-hoc, cross-protocol",
    "pharmacokinetics modelling study. EBioMedicine. 2025;117:105804.",
    "doi:10.1016/j.ebiom.2025.105804.",
    sep = " "
  )
  vignette <- "Huang_2025_hiv1_mabs"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot       = list(analyte = "VRC07-523LS", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "VRC07-523LS", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "VRC07-523LS", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Time-fixed at baseline. Power-scaled relative to the VRC07-523LS study population median body weight of 71.0 kg on CL, Vc, and Vp: TV_theta = beta_theta * (WT / 71.0)^beta_BW (Huang 2025 Methods, Population pharmacokinetic models).",
      source_name        = "BW"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description        = "Female sex indicator (1 = female, 0 = male)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (male)",
      notes              = "Screened by comparing weight-adjusted individual-level EBE distributions between females and males (Huang 2025 Methods and Supplementary Fig. S6); no statistically significant sex effect after body-weight adjustment, so excluded from the final popPK model.",
      source_name        = "Sex"
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 251L,
    n_studies      = 5L,
    age_range      = "18-50 years",
    age_median     = "28 years (females); 26 years (males)",
    weight_range   = "44-114 kg",
    weight_median  = "71.0 kg overall (68 kg females; 75 kg males)",
    sex_female_pct = 55.0,
    ethnicity      = "Hispanic 8.8%, Non-Hispanic 81.3%, Unknown 10.0% (Table 1; excludes VRC 605 where ethnicity was unavailable)",
    disease_state  = "Healthy HIV-1-uninfected adults at low risk of HIV-1 acquisition",
    dose_range     = "1-40 mg/kg IV or 2.5-20 mg/kg SC, or 1.4 g fixed IV or SC; single or repeat administrations every 12-16 weeks across five phase 1 trials",
    regions        = "USA (74.5%), South Africa (13.1%), Zimbabwe (6.0%), Kenya (3.6%), Switzerland (2.8%)",
    route_counts   = "IV n = 160, SC n = 91 (VRC 605, HVTN 127/HPTN 087, HVTN 130/HPTN 089, HVTN 136/HPTN 092, HVTN 140/HPTN 101)",
    notes          = "Baseline demographics from Huang 2025 Table 1 (n = 138 females, n = 113 males) and trial schema from Supplementary Table S1-A through S1-F. Serum concentrations quantified by ELISA (LLoQ 1.1 ug/mL) or BAMA (LLoQ 0.046 ug/mL)."
  )

  ini({
    # Structural PK parameters -- Huang 2025 Supplementary Table S2 (Monolix SAEM final estimates).
    # Population-typical values at the VRC07-523LS median body weight of 71.0 kg (Methods).
    # Bioavailability F is logit-normally distributed; all other parameters are log-normally distributed.
    logitfdepot <- log(0.56 / (1 - 0.56)); label("SC bioavailability relative to IV (fraction)")  # Table S2: F = 0.56 (95% CI 0.52-0.61, RSE 3.82%)
    lka         <- log(0.22);              label("SC absorption rate constant (1/day)")           # Table S2: Ka = 0.22 1/day (95% CI 0.20-0.24, RSE 4.67%)
    lcl         <- log(0.12);              label("Clearance from central compartment at WT = 71.0 kg (L/day)")  # Table S2: CL = 0.12 L/day (95% CI 0.11-0.12, RSE 1.54%)
    lvc         <- log(2.47);              label("Central volume of distribution at WT = 71.0 kg (L)")          # Table S2: VC = 2.47 L (95% CI 2.31-2.62, RSE 3.12%)
    lq          <- log(0.45);              label("Intercompartmental clearance (L/day)")          # Table S2: Q = 0.45 L/day (95% CI 0.41-0.48, RSE 4.26%)
    lvp         <- log(4.29);              label("Peripheral volume of distribution at WT = 71.0 kg (L)")       # Table S2: VP = 4.29 L (95% CI 4.08-4.49, RSE 2.45%)

    # Body-weight power exponents -- Huang 2025 Results and Supplementary Table S2.
    e_wt_cl <- 0.62; label("Body-weight power exponent on CL (unitless)")  # Table S2: betaCL = 0.62 (95% CI 0.48-0.76, RSE 11.63%)
    e_wt_vc <- 0.67; label("Body-weight power exponent on Vc (unitless)")  # Table S2: betaVC = 0.67 (95% CI 0.42-0.92, RSE 19.21%)
    e_wt_vp <- 0.63; label("Body-weight power exponent on Vp (unitless)")  # Table S2: betaVP = 0.63 (95% CI 0.41-0.84, RSE 17.2%)

    # Inter-individual variability -- diagonal variance-covariance matrix (Methods).
    # Table S2 reports Monolix random-effect SDs (omega); internal variances are omega^2.
    etalogitfdepot ~ 0.75^2  # Table S2: 'omegaF' SD = 0.75 (95% CI 0.60-0.90, RSE 10.18%) on logit scale
    etalka         ~ 0.22^2  # Table S2: 'omegaKa' SD = 0.22 (95% CI 0.14-0.29, RSE 18.09%) on log scale
    etalcl         ~ 0.21^2  # Table S2: 'omegaCL' SD = 0.21 (95% CI 0.19-0.23, RSE 5.51%) on log scale
    etalvc         ~ 0.30^2  # Table S2: 'omegaVC' SD = 0.30 (95% CI 0.25-0.35, RSE 8.83%) on log scale
    etalq          ~ 0.35^2  # Table S2: 'omegaQ' SD = 0.35 (95% CI 0.27-0.43, RSE 11.77%) on log scale
    etalvp         ~ 0.27^2  # Table S2: 'omegaVP' SD = 0.27 (95% CI 0.24-0.31, RSE 6.46%) on log scale

    # Combined additive + proportional residual error -- Huang 2025 Methods and Table S2.
    addSd  <- 0.15; label("Additive residual error (ug/mL)")        # Table S2: sigma (constant) = 0.15 ug/mL (95% CI 0.11-0.20, RSE 14.99%)
    propSd <- 0.19; label("Proportional residual error (fraction)") # Table S2: sigma (proportional) = 0.19 (95% CI 0.18-0.20, RSE 1.96%)
  })

  model({
    # Individual PK parameters with body-weight power scaling relative to MBW = 71.0 kg.
    fdepot <- expit(logitfdepot + etalogitfdepot)
    ka     <- exp(lka + etalka)
    cl     <- exp(lcl + etalcl) * (WT / 71.0)^e_wt_cl
    vc     <- exp(lvc + etalvc) * (WT / 71.0)^e_wt_vc
    q      <- exp(lq  + etalq)
    vp     <- exp(lvp + etalvp) * (WT / 71.0)^e_wt_vp

    # Micro-constants
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # Two-compartment ODE system with first-order SC depot absorption
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                               k12 * central - k21 * peripheral1

    # SC bioavailability applied to depot compartment; IV doses enter central directly
    f(depot) <- fdepot

    # Serum concentration: dose in mg, vc in L -> mg/L = ug/mL
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
