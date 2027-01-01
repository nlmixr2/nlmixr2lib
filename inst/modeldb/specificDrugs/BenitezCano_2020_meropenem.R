BenitezCano_2020_meropenem <- function() {
  description <- paste(
    "Three-compartment plasma-plus-epithelial-lining-fluid (ELF) IV population",
    "PK model for continuous-infusion meropenem in 31 critically ill adult ICU",
    "patients with nosocomial pneumonia (Benitez-Cano 2020). Fitted",
    "nonparametrically (Pmetrics NPAG) to 151 plasma and 30 urea-corrected",
    "bronchoalveolar-lavage ELF concentrations from patients randomized to 1 g",
    "or 2 g every 8 h by 8-h continuous infusion after a 2 g 15-min loading",
    "dose. First-order elimination from the central compartment and asymmetric",
    "first-order rate-constant exchange with peripheral and ELF compartments;",
    "no covariates were retained in the final model. The NPAG discrete joint",
    "density is approximated by independent log-normal marginals anchored at",
    "the published medians with variances matched to SD/mean. Assay variance",
    "polynomial coefficients and multiplicative process noise gamma were not",
    "reported, so residual error terms are carried as zero.",
    sep = " "
  )
  reference <- paste(
    "Benitez-Cano A, Luque S, Sorli L, Carazo J, Ramos I, Campillo N,",
    "Curull V, Sanchez-Font A, Vilaplana C, Horcajada JP, Adalia R,",
    "Bermejo S, Samso E, Hope W, Grau S.",
    "Intrapulmonary concentrations of meropenem administered by continuous",
    "infusion in critically ill patients with nosocomial pneumonia: a",
    "randomized pharmacokinetic trial.",
    "Crit Care. 2020;24(1):55. doi:10.1186/s13054-020-2763-4.",
    "PMID: 32066497. PMCID: PMC7026992.",
    sep = " "
  )
  vignette <- "BenitezCano_2020_meropenem"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list()

  # Benitez-Cano 2020 Methods ('Population pharmacokinetic model') and Results
  # ('Population pharmacokinetic model'): candidate covariates were screened by
  # stepwise linear regression and individually tested in the population model,
  # but none improved goodness-of-fit and none were retained in the final model.
  # Fluid overload (12.5% in 1 g/8 h vs 40% in 2 g/8 h) was also screened and
  # not retained; septic shock (25% vs 20%) was screened alongside sepsis.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened; not retained (Methods). Overall median 72 (IQR 22) years; Table 1: 64.0 (IQR 20.0) in 1 g/8 h vs 75.0 (IQR 14.0) in 2 g/8 h."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Screened as gender; not retained (Methods). Table 1: 12/16 (75%) male in 1 g/8 h and 13/15 (86.7%) male in 2 g/8 h (overall 6/31 = 19.4% female)."
    ),
    WT = list(
      description = "Actual body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened as ABW; not retained (Methods). Table 1: median 74.0 (IQR 14.8) kg in 1 g/8 h vs 70.0 (IQR 15.0) kg in 2 g/8 h. All volumes and clearances are absolute, not weight-scaled."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened; showed a relationship with estimated CL but did not improve goodness-of-fit and was not retained (Results). Table 1: median 26.8 (IQR 3.8) in 1 g/8 h vs 25.5 (IQR 6.4) in 2 g/8 h; BMI > 30 was an exclusion criterion."
    ),
    APACHE_II = list(
      description = "APACHE II severity score at ICU admission",
      units = "(score)",
      type = "continuous",
      notes = "Screened; not retained (Methods). Overall median 15 (IQR 8); Table 1: 13.0 (IQR 10.8) in 1 g/8 h vs 15.0 (IQR 6.0) in 2 g/8 h."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened; showed a relationship with estimated CL but did not improve goodness-of-fit and was not retained (Methods, Results). Not summarised separately in Table 1."
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate by the CKD-EPI equation",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Screened as GFR (CKD-EPI); showed a relationship with estimated CL but did not improve goodness-of-fit and was not retained (Methods, Results). Table 1: median 103.0 (IQR 33.0) in 1 g/8 h vs 85.0 (IQR 30.0) in 2 g/8 h. Inclusion required GFR >= 50 mL/min/1.73 m^2."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/dL",
      type = "continuous",
      notes = "Screened; not retained (Methods). Table 1: median 2.9 (IQR 0.9) g/dL in 1 g/8 h vs 2.8 (IQR 0.6) g/dL in 2 g/8 h."
    ),
    TPRO = list(
      description = "Total serum protein",
      units = "g/dL",
      type = "continuous",
      notes = "Screened; not retained (Methods). Table 1: median 5.2 (IQR 1.4) g/dL in 1 g/8 h vs 5.1 (IQR 1.0) g/dL in 2 g/8 h."
    ),
    BUN = list(
      description = "Serum urea",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened as serum urea; not retained (Methods). Measured for BAL urea dilution correction (LOQ 3 mg/dL in plasma); baseline summary not tabulated in Table 1."
    ),
    CRP = list(
      description = "C-reactive protein",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened; not retained (Methods). Table 1: median 15.0 (IQR 26.9) mg/dL in 1 g/8 h vs 17.5 (IQR 14.1) mg/dL in 2 g/8 h."
    ),
    PROCALCITONIN = list(
      description = "Serum procalcitonin",
      units = "ng/mL",
      type = "continuous",
      notes = "Screened as PCT; not retained (Methods). Table 1: median 0.8 (IQR 2.1) ng/mL in 1 g/8 h vs 0.9 (IQR 3.6) ng/mL in 2 g/8 h."
    ),
    DIS_SEPSIS = list(
      description = "Presence of sepsis / septic shock at treatment onset",
      units = "(binary)",
      type = "binary",
      notes = "Septic shock was screened and not retained (Methods). Table 1: septic shock in 4/16 (25%) of 1 g/8 h vs 3/15 (20%) of 2 g/8 h; sepsis in 10/16 (62.5%) vs 12/15 (80%)."
    ),
    MECH_VENT = list(
      description = "Mechanical ventilation at treatment onset",
      units = "(binary)",
      type = "binary",
      notes = "Screened; not retained (Methods). Table 1: 4/16 (25%) in 1 g/8 h vs 4/15 (26.7%) in 2 g/8 h."
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "meropenem",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "meropenem",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    elf = list(
      analyte = "meropenem",
      units = "mg",
      specimen = "epithelial lining fluid",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 31L,
    n_studies = 1L,
    n_concentrations = 181L,
    age_median = "72 years (IQR 22); 64.0 (20.0) in 1 g/8 h vs 75.0 (14.0) in 2 g/8 h",
    weight_median = "74.0 kg (IQR 14.8) in 1 g/8 h; 70.0 kg (IQR 15.0) in 2 g/8 h",
    sex_female_pct = 19.4,
    race_ethnicity = "Not reported (single-center Spanish surgical ICU cohort)",
    disease_state = paste(
      "Critically ill adults with nosocomial pneumonia (23 hospital-acquired,",
      "8 ventilator-associated) and risk factors for multidrug-resistant",
      "pathogens; median APACHE II score 15 (IQR 8), median SOFA score 5,",
      "septic shock in 7/31 (22.6%), mechanical ventilation in 8/31 (25.8%).",
      "Excluded: GFR < 50 mL/min/1.73 m^2, Child-Pugh C cirrhosis, BMI > 30.",
      sep = " "
    ),
    renal_function = paste(
      "Conserved renal function (inclusion CKD-EPI GFR >= 50 mL/min/1.73 m^2):",
      "median 103.0 (IQR 33.0) mL/min/1.73 m^2 in 1 g/8 h vs 85.0 (IQR 30.0)",
      "in 2 g/8 h; GFR > 120 in 5/31 patients (Table 1).",
      sep = " "
    ),
    dose_range = paste(
      "2 g IV loading dose over 15 min followed by continuous infusion of",
      "1 g/8 h (3 g/day, n = 16) or 2 g/8 h (6 g/day, n = 15), each dose",
      "infused over 8 h every 8 h via central venous catheter.",
      sep = " "
    ),
    co_medication = "All patients received empirical nebulized colistimethate sodium (3 MIU/8 h).",
    regions = "Spain (tertiary surgical ICU, Parc de Salut Mar, Barcelona; January 2017 - February 2019)",
    notes = paste(
      "Demographics from Benitez-Cano 2020 Table 1 and Fig. 1 (EudraCT",
      "2016-002796-10). 31 patients enrolled and randomized (16 to 1 g/8 h,",
      "15 to 2 g/8 h); 1 patient in the 1 g/8 h group was excluded from BAL",
      "analysis due to sample processing problems, leaving 30 patients with",
      "ELF data. 151 plasma concentrations (pre-infusion and 1.5, 3, 6, 8 h on",
      "day 3-4 at steady state) and 30 simultaneous 6 h BAL-derived ELF",
      "concentrations (urea-corrected: MER_ELF = MER_BAL * Urea_SER / Urea_BAL)",
      "by HPLC (LOQ 0.5 mg/L plasma, 0.03 mg/L BAL). Fluid overload (12.5% vs",
      "40%) was also screened as a covariate and not retained. Fitted with",
      "Pmetrics NPAG; protein binding 2% in plasma (fu = 0.98) and negligible",
      "in ELF (fu = 1) for Monte Carlo PTA simulations.",
      sep = " "
    )
  )

  ini({
    # Structural parameters -- Benitez-Cano 2020 Table 2, 'Median' column of the
    # Pmetrics NPAG nonparametric population distribution (Table 2 lists Median
    # first, followed by Mean, 95% credibility limits, and SD). Under the
    # log-normal parameterization exp(theta + eta), exp(theta) is the population
    # median; anchoring at the Median column reproduces Figure 3A/C population
    # predicted concentrations exactly (plasma 11.14 and 22.28 mg/L; ELF 4.21
    # and 8.42 mg/L for 1 g/8 h and 2 g/8 h CI) as well as Figure 6 simulated
    # median ELF plateaus (~4, 8, 12 mg/L for 1, 2, 3 g/8 h) and Figure 7 VPC
    # 50th percentiles. Compartment 3 (K13/K31) is ELF and compartment 2
    # (K12/K21) is peripheral1: only K13/K31 yields the reported ~30-38%
    # ELF/plasma penetration ratio ((18.539 * 10.143) / (25.614 * 19.424) =
    # 0.378), whereas K12/K21 would yield 1.834 (183%).
    lcl <- log(11.219)
    label("Total meropenem clearance CL (L/h)") # Table 2: CL median 11.219 (mean 12.464, 95% CL 8.539-15.589, SD 5.570) L/h

    lvc <- log(10.143)
    label("Central compartment volume of distribution V (L)") # Table 2: V median 10.143 (mean 12.500, 95% CL 8.385-17.194, SD 6.929) L

    lk12 <- log(26.696)
    label("Central-to-peripheral first-order transfer rate constant K12 (1/h)") # Table 2: K12 median 26.696 (mean 22.987, 95% CL 23.706-27.897, SD 8.072) 1/h

    lk21 <- log(7.601)
    label("Peripheral-to-central first-order transfer rate constant K21 (1/h)") # Table 2: K21 median 7.601 (mean 11.721, 95% CL 3.853-21.014, SD 9.730) 1/h

    lk_central_elf <- log(18.539)
    label("Central-to-ELF first-order transfer rate constant, paper K13 (1/h)") # Table 2: K13 median 18.539 (mean 17.317, 95% CL 13.124-21.815, SD 5.611) 1/h

    lk_elf_central <- log(25.614)
    label("ELF-to-central first-order transfer rate constant, paper K31 (1/h)") # Table 2: K31 median 25.614 (mean 24.451, 95% CL 23.575-28.602, SD 5.892) 1/h

    lv_elf <- log(19.424)
    label("Epithelial lining fluid compartment volume VELF (L)") # Table 2: VELF median 19.424 (mean 25.319, 95% CL 19.321-28.525, SD 10.735) L

    # Interindividual variability -- Pmetrics NPAG estimates a discrete joint
    # support-point density; Table 2 reports only marginal Median, Mean, 95% CL,
    # and SD without covariances. Each marginal is approximated as an
    # independent log-normal random effect with omega^2 = log(1 + (SD/mean)^2):
    #   CL   : SD 5.570  / mean 12.464 -> CV 44.69% -> omega^2 = 0.182078
    #   V    : SD 6.929  / mean 12.500 -> CV 55.43% -> omega^2 = 0.267941
    #   K12  : SD 8.072  / mean 22.987 -> CV 35.12% -> omega^2 = 0.116280
    #   K21  : SD 9.730  / mean 11.721 -> CV 83.01% -> omega^2 = 0.524209
    #   K13  : SD 5.611  / mean 17.317 -> CV 32.40% -> omega^2 = 0.099834
    #   K31  : SD 5.892  / mean 24.451 -> CV 24.10% -> omega^2 = 0.056444
    #   VELF : SD 10.735 / mean 25.319 -> CV 42.40% -> omega^2 = 0.165317
    etalcl            ~ 0.182078 # Table 2 CL: SD 5.570, mean 12.464 -> log(1 + (5.570/12.464)^2)
    etalvc            ~ 0.267941 # Table 2 V: SD 6.929, mean 12.500 -> log(1 + (6.929/12.500)^2)
    etalk12           ~ 0.116280 # Table 2 K12: SD 8.072, mean 22.987 -> log(1 + (8.072/22.987)^2)
    etalk21           ~ 0.524209 # Table 2 K21: SD 9.730, mean 11.721 -> log(1 + (9.730/11.721)^2)
    etalk_central_elf ~ 0.099834 # Table 2 K13: SD 5.611, mean 17.317 -> log(1 + (5.611/17.317)^2)
    etalk_elf_central ~ 0.056444 # Table 2 K31: SD 5.892, mean 24.451 -> log(1 + (5.892/24.451)^2)
    etalv_elf          ~ 0.165317 # Table 2 VELF: SD 10.735, mean 25.319 -> log(1 + (10.735/25.319)^2)

    # Residual error -- Methods ('Population pharmacokinetic model'): 'Data were
    # weighted using the inverse of the estimated assay variance, and additional
    # process noise was modeled using gamma as a multiplicative error term.'
    # Neither the assay-error polynomial coefficients nor the fitted gamma value
    # are reported in the article (no supplement exists). Carried as zero rather
    # than invented from the bioanalytical precision bound (<= 15%).
    propSd <- fixed(0)
    label("Proportional residual SD on plasma Cc; 0, not reported in source (fraction)") # Methods: assay variance polynomial and gamma not reported
    propSd_Celf <- fixed(0)
    label("Proportional residual SD on ELF Celf; 0, not reported in source (fraction)") # Methods: assay variance polynomial and gamma not reported
  })

  model({
    # 1. Individual parameters (no covariates retained in the final model)
    cl            <- exp(lcl            + etalcl)
    vc            <- exp(lvc            + etalvc)
    k12           <- exp(lk12           + etalk12)
    k21           <- exp(lk21           + etalk21)
    k_central_elf <- exp(lk_central_elf + etalk_central_elf)
    k_elf_central <- exp(lk_elf_central + etalk_elf_central)
    v_elf          <- exp(lv_elf          + etalv_elf)

    # 2. Micro-constants
    kel <- cl / vc

    # 3. Three-compartment linear mammillary ODE system (Results, 'Population
    #    pharmacokinetic model'): zero-order IV infusion into central (supplied
    #    on dosing rows), first-order elimination from central, and first-order
    #    intercompartmental rate constants between central, peripheral1
    #    (K12/K21), and elf (K13/K31).
    d/dt(central)     <- -(kel + k12 + k_central_elf) * central +
      k21 * peripheral1 + k_elf_central * elf
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(elf)         <- k_central_elf * central - k_elf_central * elf

    # 4. Observations: dose in mg, volumes in L -> concentrations in mg/L.
    #    Plasma is total meropenem (fu = 0.98 used in PTA calculations); ELF
    #    concentrations are urea-corrected BAL and treated as unbound (fu = 1).
    Cc   <- central / vc
    Celf <- elf / v_elf

    Cc   ~ prop(propSd)
    Celf ~ prop(propSd_Celf)
  })
}
