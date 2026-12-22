Huang_2025_PGT121414LS <- function() {
  description <- "Two-compartment population PK model for PGT121.414.LS (HIV-1 broadly neutralizing monoclonal antibody) in healthy adults after IV or SC administration (Huang 2025)"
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
    depot       = list(analyte = "PGT121.414.LS", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "PGT121.414.LS", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "PGT121.414.LS", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Time-fixed at baseline. Power-scaled relative to the PGT121.414.LS study population median body weight of 68.8 kg on CL, Vc, and Vp: TV_theta = beta_theta * (WT / 68.8)^beta_BW (Huang 2025 Methods, Population pharmacokinetic models).",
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
    n_subjects     = 113L,
    n_studies      = 2L,
    age_range      = "18-48 years",
    age_median     = "32 years (females); 26 years (males)",
    weight_range   = "44-111 kg",
    weight_median  = "68.8 kg overall (70 kg females; 65 kg males)",
    sex_female_pct = 50.4,
    ethnicity      = "Hispanic 8.0%, Non-Hispanic 91.2%, Unknown 0.9% (Table 1)",
    disease_state  = "Healthy HIV-1-uninfected adults at low risk of HIV-1 acquisition",
    dose_range     = "3, 10, or 30 mg/kg IV or 5 mg/kg SC single dose (HVTN 136); 20 mg/kg IV or 5 mg/kg SC at Months 0, 4, and 8 (HVTN 136); 20 or 40 mg/kg IV, 20 mg/kg SC, or 1.4 g fixed IV or SC at Months 0 and 4 (HVTN 140)",
    regions        = "USA (49.6%), South Africa (29.2%), Zimbabwe (13.3%), Kenya (8.0%)",
    route_counts   = "IV n = 68, SC n = 45 (HVTN 140/HPTN 101, NCT05184452; HVTN 136/HPTN 092, NCT04212091)",
    notes          = "Baseline demographics from Huang 2025 Table 1 (n = 57 females, n = 56 males) and trial schema from Supplementary Table S1-A, S1-B, and S1-C. Serum concentrations quantified by BAMA (LLoQ 0.195 ug/mL)."
  )

  ini({
    # Structural PK parameters -- Huang 2025 Supplementary Table S2 (Monolix SAEM final estimates).
    # Population-typical values at the PGT121.414.LS median body weight of 68.8 kg (Methods).
    # Bioavailability F is logit-normally distributed; all other parameters are log-normally distributed.
    logitfdepot <- log(0.81 / (1 - 0.81)); label("SC bioavailability relative to IV (fraction)")  # Table S2: F = 0.81 (95% CI 0.75-0.87, RSE 3.97%)
    lka         <- log(0.25);              label("SC absorption rate constant (1/day)")           # Table S2: Ka = 0.25 1/day (95% CI 0.23-0.27, RSE 4.27%)
    lcl         <- log(0.051);             label("Clearance from central compartment at WT = 68.8 kg (L/day)")  # Table S2: CL = 0.051 L/day (95% CI 0.049-0.053, RSE 2.08%)
    lvc         <- log(1.91);              label("Central volume of distribution at WT = 68.8 kg (L)")          # Table S2: VC = 1.91 L (95% CI 1.79-2.04, RSE 3.36%)
    lq          <- log(0.47);              label("Intercompartmental clearance (L/day)")          # Table S2: Q = 0.47 L/day (95% CI 0.41-0.53, RSE 6.46%)
    lvp         <- log(2.80);              label("Peripheral volume of distribution at WT = 68.8 kg (L)")       # Table S2: VP = 2.80 L (95% CI 2.65-2.96, RSE 2.82%)

    # Body-weight power exponents -- Huang 2025 Results and Supplementary Table S2.
    e_wt_cl <- 0.56; label("Body-weight power exponent on CL (unitless)")  # Table S2: betaCL = 0.56 (95% CI 0.37-0.75, RSE 17.51%)
    e_wt_vc <- 0.94; label("Body-weight power exponent on Vc (unitless)")  # Table S2: betaVC = 0.94 (95% CI 0.63-1.25, RSE 16.72%)
    e_wt_vp <- 0.66; label("Body-weight power exponent on Vp (unitless)")  # Table S2: betaVP = 0.66 (95% CI 0.40-0.93, RSE 20.22%)

    # Inter-individual variability -- diagonal variance-covariance matrix (Methods).
    # Table S2 reports Monolix random-effect SDs (omega); internal variances are omega^2.
    etalogitfdepot ~ 1.00^2  # Table S2: 'omegaF' SD = 1.00 (95% CI 0.70-1.31, RSE 15.49%) on logit scale
    etalka         ~ 0.11^2  # Table S2: 'omegaKa' SD = 0.11 (95% CI 0.024-0.20, RSE 40.17%) on log scale
    etalcl         ~ 0.19^2  # Table S2: 'omegaCL' SD = 0.19 (95% CI 0.16-0.21, RSE 7.57%) on log scale
    etalvc         ~ 0.30^2  # Table S2: 'omegaVC' SD = 0.30 (95% CI 0.25-0.34, RSE 8.15%) on log scale
    etalq          ~ 0.43^2  # Table S2: 'omegaQ' SD = 0.43 (95% CI 0.32-0.55, RSE 13.55%) on log scale
    etalvp         ~ 0.20^2  # Table S2: 'omegaVP' SD = 0.20 (95% CI 0.16-0.25, RSE 11.15%) on log scale

    # Combined additive + proportional residual error -- Huang 2025 Methods and Table S2.
    addSd  <- 1.44; label("Additive residual error (ug/mL)")        # Table S2: sigma (constant) = 1.44 ug/mL (95% CI 1.13-1.75, RSE 11.01%)
    propSd <- 0.13; label("Proportional residual error (fraction)") # Table S2: sigma (proportional) = 0.13 (95% CI 0.12-0.14, RSE 3.07%)
  })

  model({
    # Individual PK parameters with body-weight power scaling relative to MBW = 68.8 kg.
    fdepot <- expit(logitfdepot + etalogitfdepot)
    ka     <- exp(lka + etalka)
    cl     <- exp(lcl + etalcl) * (WT / 68.8)^e_wt_cl
    vc     <- exp(lvc + etalvc) * (WT / 68.8)^e_wt_vc
    q      <- exp(lq  + etalq)
    vp     <- exp(lvp + etalvp) * (WT / 68.8)^e_wt_vp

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
