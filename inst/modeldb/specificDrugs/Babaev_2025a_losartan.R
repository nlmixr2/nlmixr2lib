Babaev_2025a_losartan <- function() {
  description <- paste(
    "Mechanistic four-compartment pharmacokinetic and exposure-response",
    "pharmacodynamic model for oral losartan potassium and its active",
    "CYP2C9 metabolite carboxylosartan (E-3174) in humans across six",
    "CYP2C9 diplotypes (*1/*1, *1/*2, *1/*3, *2/*2, *2/*3, and *3/*3).",
    "Oral losartan enters the stomach and empties into the small intestine",
    "through a half-wave-rectified sinusoidal rate law representing",
    "migrating motor complex open-close cycles of the gastric pyloric",
    "valve, then absorbs first-order into a two-compartment losartan",
    "disposition system. After an onset delay T, losartan is converted",
    "first-order to E-3174 in the central compartment at a CYP2C9",
    "allele-additive rate constant (arithmetic mean of homozygous rates",
    "for heterozygotes). Cumulative E-3174 exposure drives a sigmoidal",
    "Emax model for AT1-receptor blocking activity (kblock). Adapted from",
    "Karatza and Karalis (2020) and recalibrated deterministically in",
    "BioUML (SRES) to digitized 50 mg oral clinical data from Yasar et",
    "al. (2002); no inter-individual variability or residual error is",
    "reported. Downstream blood pressure simulations in Section 3.4 used",
    "an external cardiorenal model (Kutumova et al. 2021, 2022;",
    "BioModels MODEL2202160001) driven by kblock and are not encoded here.",
    sep = " "
  )
  reference <- paste(
    "Babaev D, Kutumova E, Kolpakov F. (2025). Mathematical modeling of",
    "pharmacokinetics and pharmacodynamics of losartan in relation to",
    "CYP2C9 allele variants. Front Syst Biol 5:1504077.",
    "doi:10.3389/fsysb.2025.1504077. PMID: 40810118. PMCID: PMC12342004.",
    "BioModels: MODEL2412180002. PK structure adapted from Karatza E,",
    "Karalis V (2020) Eur J Pharm Sci 141:105107 (MODEL2412180001);",
    "clinical PK data digitized from Yasar U et al. (2002) Clin Pharmacol",
    "Ther 71(1):89-98.",
    sep = " "
  )
  vignette <- "Babaev_2025a_losartan"
  units <- list(time = "h", dosing = "mg", concentration = "nmol/L")
  dosing <- c("stomach")
  paper_specific_compartments <- c("central_e3174", "auc_central_e3174")
  paper_specific_parameters <- c("tper_pylorus")

  covariateData <- list(
    CYP2C9_S1_COUNT = list(
      description = "CYP2C9*1 (wild-type) allele count",
      units = "(count)",
      type = "continuous",
      notes = paste(
        "0, 1, or 2 alleles per subject; CYP2C9_S1_COUNT + CYP2C9_S2_COUNT +",
        "CYP2C9_S3_COUNT = 2. Heterozygote conversion rates are the arithmetic",
        "mean of the two constituent homozygote rates (Section 3.3).",
        "Reference as the source reports it: 2 (CYP2C9*1/*1 homozygous wild-type; km = 1.056 1/h)."
      ),
      source_name = "CYP2C9 genotype"
    ),
    CYP2C9_S2_COUNT = list(
      description = "CYP2C9*2 (rs1799853, Arg144Cys) reduced-function allele count",
      units = "(count)",
      type = "continuous",
      notes = paste(
        "0, 1, or 2 alleles per subject; CYP2C9_S1_COUNT + CYP2C9_S2_COUNT +",
        "CYP2C9_S3_COUNT = 2. Homozygous *2/*2 km = 0.823 1/h (Section 3.1).",
        "Reference as the source reports it: 0 (no *2 allele)."
      ),
      source_name = "CYP2C9 genotype"
    ),
    CYP2C9_S3_COUNT = list(
      description = "CYP2C9*3 (rs1057910, Ile359Leu) reduced-function allele count",
      units = "(count)",
      type = "continuous",
      notes = paste(
        "0, 1, or 2 alleles per subject; CYP2C9_S1_COUNT + CYP2C9_S2_COUNT +",
        "CYP2C9_S3_COUNT = 2. Homozygous *3/*3 km = 0.025 1/h (Section 3.1).",
        "Reference as the source reports it: 0 (no *3 allele)."
      ),
      source_name = "CYP2C9 genotype"
    )
  )

  compartmentData <- list(
    stomach = list(
      analyte = "losartan",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    gut_lumen = list(
      analyte = "losartan",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "losartan",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "losartan",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    central_e3174 = list(
      analyte = "E-3174",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    auc_central = list(
      analyte = "losartan",
      units = "nmol*h/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    auc_central_e3174 = list(
      analyte = "E-3174",
      units = "nmol*h/L",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 22L,
    n_studies = 1L,
    age_range = "not reported in Babaev 2025",
    weight_range = "not reported in Babaev 2025",
    sex_female_pct = NA_real_,
    disease_state = paste(
      "Healthy CYP2C9-genotyped subjects from Yasar et al. (2002) for PK",
      "calibration and verification; Emax AT1-receptor blockade curve",
      "anchored to clinical antihypertensive dosing in arterial hypertension",
      "(Gradman et al. 1995; Kutumova et al. 2022)."
    ),
    dose_range = paste(
      "50 mg single oral dose of losartan potassium for PK calibration and",
      "verification; 25, 50, and 100 mg oral doses for Emax kblock fitting."
    ),
    genotypes = paste(
      "Training homozygotes (n = 10): CYP2C9*1/*1 (n = 6), *2/*2 (n = 3),",
      "*3/*3 (n = 1) (Figure 3, Table 5). Verification heterozygotes",
      "(n = 12): *1/*2 (n = 3), *1/*3 (n = 5), *2/*3 (n = 4) (Table 6)."
    ),
    notes = paste(
      "Deterministic typical-individual ODE model optimized in BioUML",
      "(version 2023.3) with SRES against digitized mean plasma profiles",
      "(Supplementary Table S7; 0-24 h sampling). No inter-individual",
      "variability or residual error model was estimated. Section 3.4 also",
      "passed genotype-specific kblock values into 100 virtual hypertensive",
      "patients from an external cardiorenal model (Kutumova et al. 2022)",
      "and compared blood pressure reductions with Sinitsina et al. (2023)",
      "(n = 81: 55 *1/*1 and 26 *2/*3 carriers)."
    )
  )

  ini({
    # Gastric emptying and oral absorption (Supplementary Table S8; Section 3.1)
    lkst <- log(6.645); label("Sinusoidal gastric pyloric valve emptying amplitude (1/h)")  # Suppl. Table S8, row 'a (h-1)', Fitted value = 6.645
    tper_pylorus <- fixed(3.95); label("Sinusoidal gastric pyloric valve cycle period, from Karatza 2020 (h)")  # Section 3.1: b = 3.95 h retained from Karatza and Karalis (2020)
    lka <- log(5.127); label("Losartan absorption rate constant from small intestine to blood (1/h)")  # Suppl. Table S8, row 'ka (h-1)', Fitted value = 5.127

    # Parent losartan disposition (Supplementary Table S8)
    lcl <- log(30.401); label("Apparent clearance of losartan (L/h)")  # Suppl. Table S8, row 'CLp (L/h)', Fitted value = 30.401
    lvc <- log(56.175); label("Apparent central volume of distribution of losartan (L)")  # Suppl. Table S8, row 'Vp1 (L)', Fitted value = 56.175
    lvp <- log(135.63); label("Apparent peripheral volume of distribution of losartan (L)")  # Suppl. Table S8, row 'Vp2 (L)', Fitted value = 135.63
    lq <- log(217.103); label("Apparent inter-compartmental clearance of losartan (L/h)")  # Suppl. Table S8, row 'Q (L/h)', Fitted value = 217.103

    # Active metabolite E-3174 disposition and CYP2C9 conversion (Suppl. Table S8; Section 3.1)
    lcl_e3174 <- log(16.456); label("Apparent clearance of E-3174 (L/h)")  # Suppl. Table S8, row 'CLm (L/h)', Fitted value = 16.456
    lvc_e3174 <- log(57.598); label("Apparent central volume of distribution of E-3174 (L)")  # Suppl. Table S8, row 'Vm (L)', Fitted value = 57.598
    ltlag_e3174 <- log(0.819); label("Delay time for CYP2C9 conversion of losartan to E-3174 (h)")  # Suppl. Table S8, row 'T (h)', Fitted value = 0.819
    lkmet_cyp2c9_s1 <- log(1.056); label("Homozygous CYP2C9*1/*1 losartan-to-E-3174 conversion rate constant (1/h)")  # Section 3.1: km(CYP2C9*1/CYP2C9*1) = 1.056 h-1
    lkmet_cyp2c9_s2 <- log(0.823); label("Homozygous CYP2C9*2/*2 losartan-to-E-3174 conversion rate constant (1/h)")  # Section 3.1: km(CYP2C9*2/CYP2C9*2) = 0.823 h-1
    lkmet_cyp2c9_s3 <- log(0.025); label("Homozygous CYP2C9*3/*3 losartan-to-E-3174 conversion rate constant (1/h)")  # Section 3.1: km(CYP2C9*3/CYP2C9*3) = 0.025 h-1

    # Dose unit conversion (Supplementary Table S3)
    mw_losartan_k <- fixed(461.01); label("Molecular weight of losartan potassium (g/mol)")  # Suppl. Table S3: MW of losartan potassium = 461.01 g/mol

    # Exposure-response PD Emax model for AT1-receptor blockade (Section 2.3; Suppl. Table S6)
    lemax <- log(0.955); label("Maximum AT1-receptor blocking activity Emax (unitless)")  # Suppl. Table S6, row 'Emax (unitless)' = 0.955
    lauc50 <- log(2741.565); label("E-3174 AUC producing half-maximal AT1-receptor blockade (nmol*h/L)")  # Suppl. Table S6, row 'ED50 (nmol*h/L)' = 2741.565
    hill <- 6.785; label("Hill sigmoidicity exponent for AT1-receptor blockade (unitless)")  # Suppl. Table S6, row 'alpha (unitless)' = 6.785

    # Residual error (deterministic typical-individual model; no RUV reported)
    propSd <- fixed(0); label("Proportional residual error; not reported by source (fraction)")  # Deterministic BioUML model; no residual error estimated
  })

  model({
    # 1. Structural PK and PD parameters (no IIV in deterministic source model)
    kst <- exp(lkst)
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    cl_e3174 <- exp(lcl_e3174)
    vc_e3174 <- exp(lvc_e3174)
    tlag_e3174 <- exp(ltlag_e3174)
    emax <- exp(lemax)
    auc50 <- exp(lauc50)

    # CYP2C9 allele-additive metabolic conversion rate (Section 3.1 & 3.3):
    # homozygotes take their fitted km; heterozygotes take the arithmetic mean.
    kmet <- 0.5 * (
      CYP2C9_S1_COUNT * exp(lkmet_cyp2c9_s1) +
        CYP2C9_S2_COUNT * exp(lkmet_cyp2c9_s2) +
        CYP2C9_S3_COUNT * exp(lkmet_cyp2c9_s3)
    )

    # 2. Micro-constants (Supplementary Table S3)
    kel <- cl / vc
    kel_e3174 <- cl_e3174 / vc_e3174
    k12 <- q / vc
    k21 <- q / vp

    # 3. Discrete CYP2C9 onset event and sinusoidal pyloric valve rate
    # (Supplementary Tables S1 and S3)
    mtime(t_cyp2c9) <- tlag_e3174
    start_cyp2c9 <- (t >= t_cyp2c9)
    rate_pylorus <- max(
      0,
      kst * sin(2 * 3.141592653589793 / tper_pylorus * t)
    ) * stomach

    # 4. ODE system (amounts in nmol; dose in mg converted via f(stomach))
    # Source BioUML uses pmol with Cp = L_cc / (Vp1 * 1000); scaling states
    # by 1e-3 to nmol gives Cc = central / vc directly in nmol/L (= nM).
    d/dt(stomach) <- -rate_pylorus
    d/dt(gut_lumen) <- rate_pylorus - ka * gut_lumen
    d/dt(central) <- ka * gut_lumen - kel * central - k12 * central +
      k21 * peripheral1 - kmet * central * start_cyp2c9
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_e3174) <- kmet * central * start_cyp2c9 -
      kel_e3174 * central_e3174

    # 5. Oral dose conversion from mg losartan potassium to nmol
    f(stomach) <- 1e6 / mw_losartan_k

    # 6. Plasma concentrations (nmol/L = nM), cumulative AUCs, and Emax kblock
    Cc <- central / vc
    Cc_e3174 <- central_e3174 / vc_e3174

    d/dt(auc_central) <- Cc
    d/dt(auc_central_e3174) <- Cc_e3174

    kblock <- emax * auc_central_e3174^hill /
      (auc50^hill + auc_central_e3174^hill)

    Cc ~ prop(propSd)
  })
}
