Huang_2025_PGDM1400LS <- function() {
  description <- "Two-compartment population PK model for PGDM1400LS (HIV-1 broadly neutralizing monoclonal antibody) in healthy adults after IV or SC administration (Huang 2025)"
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
    depot       = list(analyte = "PGDM1400LS", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "PGDM1400LS", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "PGDM1400LS", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Time-fixed at baseline. Power-scaled relative to the PGDM1400LS study population median body weight of 67.4 kg on CL, Vc, and Vp: TV_theta = beta_theta * (WT / 67.4)^beta_BW (Huang 2025 Methods, Population pharmacokinetic models).",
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
    n_subjects     = 95L,
    n_studies      = 1L,
    age_range      = "18-48 years",
    age_median     = "32 years (females); 24 years (males)",
    weight_range   = "44-111 kg",
    weight_median  = "67.4 kg overall (70 kg females; 63 kg males)",
    sex_female_pct = 50.5,
    ethnicity      = "Hispanic 6.3%, Non-Hispanic 93.7% (Table 1)",
    disease_state  = "Healthy HIV-1-uninfected adults at low risk of HIV-1 acquisition",
    dose_range     = "5, 20, or 40 mg/kg IV or 20 or 40 mg/kg SC single dose (Part A); 20 or 40 mg/kg IV, 20 mg/kg SC, or 1.4 g fixed IV or SC at Months 0 and 4 (Part B)",
    regions        = "USA (40.0%), South Africa (34.7%), Zimbabwe (15.8%), Kenya (9.5%)",
    route_counts   = "IV n = 57, SC n = 38 (HVTN 140/HPTN 101, NCT05184452)",
    notes          = "Baseline demographics from Huang 2025 Table 1 (n = 48 females, n = 47 males) and trial schema from Supplementary Table S1-A and S1-B. Serum concentrations quantified by BAMA (LLoQ 0.078 ug/mL)."
  )

  ini({
    # Structural PK parameters -- Huang 2025 Supplementary Table S2 (Monolix SAEM final estimates).
    # Population-typical values at the PGDM1400LS median body weight of 67.4 kg (Methods).
    # Bioavailability F is logit-normally distributed; all other parameters are log-normally distributed.
    logitfdepot <- log(0.77 / (1 - 0.77)); label("SC bioavailability relative to IV (fraction)")  # Table S2: F = 0.77 (95% CI 0.70-0.84, RSE 4.59%)
    lka         <- log(0.26);              label("SC absorption rate constant (1/day)")           # Table S2: Ka = 0.26 1/day (95% CI 0.23-0.30, RSE 6.13%)
    lcl         <- log(0.068);             label("Clearance from central compartment at WT = 67.4 kg (L/day)")  # Table S2: CL = 0.068 L/day (95% CI 0.065-0.071, RSE 2.21%)
    lvc         <- log(2.44);              label("Central volume of distribution at WT = 67.4 kg (L)")          # Table S2: VC = 2.44 L (95% CI 2.34-2.55, RSE 2.10%)
    lq          <- log(0.45);              label("Intercompartmental clearance (L/day)")          # Table S2: Q = 0.45 L/day (95% CI 0.39-0.51, RSE 7.16%)
    lvp         <- log(2.58);              label("Peripheral volume of distribution at WT = 67.4 kg (L)")       # Table S2: VP = 2.58 L (95% CI 2.39-2.77, RSE 3.76%)

    # Body-weight power exponents -- Huang 2025 Results and Supplementary Table S2.
    e_wt_cl <- 0.41; label("Body-weight power exponent on CL (unitless)")  # Table S2: betaCL = 0.41 (95% CI 0.20-0.62, RSE 26.16%)
    e_wt_vc <- 0.48; label("Body-weight power exponent on Vc (unitless)")  # Table S2: betaVC = 0.48 (95% CI 0.26-0.70, RSE 23.64%)
    e_wt_vp <- 0.66; label("Body-weight power exponent on Vp (unitless)")  # Table S2: betaVP = 0.66 (95% CI 0.30-1.01, RSE 27.56%)

    # Inter-individual variability -- diagonal variance-covariance matrix (Methods).
    # Table S2 reports Monolix random-effect SDs (omega); internal variances are omega^2.
    etalogitfdepot ~ 1.02^2  # Table S2: 'omegaF' SD = 1.02 (95% CI 0.69-1.36, RSE 16.68%) on logit scale
    etalka         ~ 0.22^2  # Table S2: 'omegaKa' SD = 0.22 (95% CI 0.099-0.34, RSE 28.29%) on log scale
    etalcl         ~ 0.18^2  # Table S2: 'omegaCL' SD = 0.18 (95% CI 0.15-0.21, RSE 9.06%) on log scale
    etalvc         ~ 0.11^2  # Table S2: 'omegaVC' SD = 0.11 (95% CI 0.074-0.14, RSE 16.16%) on log scale
    etalq          ~ 0.21^2  # Table S2: 'omegaQ' SD = 0.21 (95% CI 0.009-0.41, RSE 48.69%) on log scale
    etalvp         ~ 0.19^2  # Table S2: 'omegaVP' SD = 0.19 (95% CI 0.11-0.27, RSE 22.51%) on log scale

    # Combined additive + proportional residual error -- Huang 2025 Methods and Table S2.
    addSd  <- 2.80; label("Additive residual error (ug/mL)")        # Table S2: sigma (constant) = 2.80 ug/mL (95% CI 2.12-3.48, RSE 12.41%)
    propSd <- 0.14; label("Proportional residual error (fraction)") # Table S2: sigma (proportional) = 0.14 (95% CI 0.13-0.16, RSE 4.82%)
  })

  model({
    # Individual PK parameters with body-weight power scaling relative to MBW = 67.4 kg.
    fdepot <- expit(logitfdepot + etalogitfdepot)
    ka     <- exp(lka + etalka)
    cl     <- exp(lcl + etalcl) * (WT / 67.4)^e_wt_cl
    vc     <- exp(lvc + etalvc) * (WT / 67.4)^e_wt_vc
    q      <- exp(lq  + etalq)
    vp     <- exp(lvp + etalvp) * (WT / 67.4)^e_wt_vp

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
