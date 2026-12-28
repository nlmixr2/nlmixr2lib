Wu_2018_silver_nanorod_rat <- function() {
  description <- paste(
    "Preclinical (rat, Sprague-Dawley). Two-compartment intravenous bolus PK",
    "model for whole-blood silver (Ag) after a single intravenous injection of",
    "gold-core/silver-shell nanorods (Au@Ag NRs, 73.4 nm length x 34.6 nm",
    "diameter, 7.7 nm Ag shell; 0.6 mg Ag and 0.34 mg Au per rat). Linear",
    "first-order elimination from the central compartment and bidirectional",
    "distribution to a peripheral compartment, algebraically back-solved from",
    "the published WinNonLin macro-parameters (Table 2: AUC = 383.31 h*mg/L,",
    "first half-life = 0.032 h, second half-life = 193 h, Cmax = 44.61 mg/L,",
    "MRT = 277 h) anchored to the stated 0.6 mg Ag dose (Section 2.5); the",
    "printed Vss = 288.85 mL is inconsistent by a 1.50x factor with 0.6 mg and",
    "implies a 0.400 mg software input (see vignette Assumptions and",
    "deviations). Typical-value model: no inter-individual variability or",
    "residual error was reported."
  )
  reference <- paste(
    "Wu M, Chen L, Li R, Dan M, Liu H, Wang X, Wu X, Liu Y, Xu L, Xie L.",
    "Bio-distribution and bio-availability of silver and gold in rat tissues",
    "with silver/gold nanorod administration. RSC Adv. 2018;8(22):12260-12268.",
    "doi:10.1039/c8ra00044a. PMID: 35539402; PMCID: PMC9079266."
  )
  vignette <- "Wu_2018_silver_nanorod_rat"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "silver (from gold-core/silver-shell nanorods)",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "silver (from gold-core/silver-shell nanorods)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 16L,
    n_studies = 1L,
    age_range = "6-8 weeks",
    weight_mean = "143.4 +/- 5.8 g (male), 149.4 +/- 8.2 g (female)",
    sex_female_pct = 50,
    disease_state = "Healthy (specific pathogen-free)",
    dose_range = "Single IV bolus of 500 uL Au@Ag NRs in deionized water containing 0.6 mg Ag and 0.34 mg Au (1.7e-3 nmol NRs) per rat (~4 mg Ag/kg)",
    regions = "China (Experimental Animal Center of National Institutes for Food and Drug Control, Beijing)",
    notes = paste(
      "Section 2.5 (Animal experiment) and Section 3.4 (Table 2). The full study",
      "included 32 treated Sprague-Dawley rats (16 IV, 16 SC; 8 males and 8",
      "females per route) plus 8 untreated blank controls (4 male, 4 female).",
      "Within the IV arm (n = 16), blood was sampled across two staggered cohorts",
      "of n = 8 (4 male, 4 female) each: day 0-1 (3, 10, 30 min; 1, 2, 4, 8, 16,",
      "24 h) and day 2-14 (2, 4, 7, 14 days). Only whole-blood Ag after IV",
      "administration was adequately fitted by a two-compartment model in",
      "WinNonLin; IV Au and SC Ag/Au were poorly fitted by compartmental models."
    )
  )

  ini({
    # Structural PK parameters algebraically back-solved from the bi-exponential
    # WinNonLin two-compartment IV bolus fit C(t) = R1*exp(-lambda1*t) +
    # R2*exp(-lambda2*t) (Section 2.8 and Table 2: AUC = 383.31 h*mg/L,
    # t1/2,lambda1 = 0.032 h, t1/2,lambda2 = 193 h, Cmax = 44.61 mg/L,
    # MRT = 277 h), anchored to the stated 0.6 mg Ag IV bolus dose (Section 2.5).
    # Solving alpha = ln(2)/0.032 = 21.66085 /h, beta = ln(2)/193 = 0.00359144 /h,
    # R1 + R2 = 44.61 mg/L, R1/alpha + R2/beta = 383.31 h*mg/L yields
    # R1 = 43.24054 mg/L, R2 = 1.36946 mg/L, predicted MRT = 276.99 h,
    # and dose-invariant micro-constants k10 = 0.116381 /h, k12 = 20.87962 /h,
    # k21 = 0.668439 /h. Anchoring to 0.6 mg Ag (600 ug) gives Vss = 433.58 mL
    # vs Table 2 printed Vss = 288.85 mL (see vignette Assumptions and deviations).
    lcl <- log(1.565313); label("Clearance from central compartment, CL (mL/h)") # Back-solved from Table 2 AUC = 383.31 (SE 210.63) h*mg/L and Section 2.5 Dose = 0.6 mg Ag: CL = 600 / 383.31
    lvc <- log(13.44990); label("Central compartment volume of distribution, Vc (mL)") # Back-solved from Table 2 Cmax = 44.61 (SE 7.40) mg/L and Section 2.5 Dose = 0.6 mg Ag: Vc = 600 / 44.61
    lq <- log(280.8288); label("Intercompartmental clearance between central and peripheral compartments, Q (mL/h)") # Back-solved from Table 2 macro-parameters anchored to Section 2.5 Dose = 0.6 mg Ag: Q = k12 * Vc
    lvp <- log(420.1265); label("Peripheral compartment volume of distribution, Vp (mL)") # Back-solved from Table 2 macro-parameters anchored to Section 2.5 Dose = 0.6 mg Ag: Vp = Q / k21

    # No between-subject variability or residual error was reported in Wu 2018
    # (WinNonLin pooled fit; Table 2 lists parameter estimates and SEs only).
    # propSd is set to 0 so the model returns deterministic typical-value predictions.
    propSd <- fixed(0); label("Proportional residual error; 0 - not reported by the source (fraction)") # Not reported in Table 2 or text
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    # Micro-constants (1/h): (mL/h) / mL = 1/h
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment IV bolus ODE system (Section 2.8); states in mg Ag
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Whole-blood Ag concentration: (mg / mL) * 1000 mL/L = mg/L (= ug/mL)
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
