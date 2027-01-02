Li_2024_RBD1016_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, HBV transgenic). Semi-mechanistic PK/PD model of the GalNAc-conjugated",
    "siRNA RBD1016 targeting the hepatitis B virus X gene: first-order subcutaneous absorption into a",
    "one-compartment plasma space, linear plasma clearance, ASGPR receptor binding (zero-order",
    "receptor synthesis, first-order degradation, second-order association and first-order",
    "dissociation) with internalisation of the ASGPR-siRNA complex into a liver compartment and",
    "first-order elimination from liver. Liver RBD1016 stimulates the degradation of liver HBV",
    "X-gene mRNA (indirect response, Emax), and the mRNA ratio to baseline raised to a power drives",
    "the synthesis of serum HBsAg (indirect response). Naive-pooled fit to mean data: no",
    "between-subject variability; residual-error magnitudes are not reported.",
    sep = " "
  )
  reference <- paste(
    "Li Q, Geng T, Li H, Zheng S, Svedlund S, Gan L, Egnell AC, Gao S, Chen R, Hu P.",
    "Analysis of the pharmacokinetics and efficacy of RBD1016 - A GalNAc-siRNA targeting",
    "Hepatitis B Virus X gene using semi-mechanistic PK/PD model. Heliyon. 2024;10(11):e31924.",
    "doi:10.1016/j.heliyon.2024.e31924",
    sep = " "
  )
  vignette <- "Li_2024_RBD1016"
  units <- list(time = "h", dosing = "nmol", concentration = "nmol/L")

  # HBsAg is a serum viral-protein biomarker specific to this paper's PD chain.
  paper_specific_compartments <- c("hbsag")

  compartmentData <- list(
    depot = list(analyte = "RBD1016", units = "nmol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "RBD1016", units = "nmol", specimen = "plasma", verified = TRUE),
    target = list(
      analyte = "free asialoglycoprotein receptor (ASGPR)",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    complex = list(
      analyte = "RBD1016 - ASGPR complex",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    liver = list(analyte = "RBD1016", units = "nmol", specimen = "tissue", verified = TRUE),
    mrna_liver = list(
      analyte = "HBV X-gene mRNA",
      units = "percent of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    hbsag = list(
      analyte = "hepatitis B surface antigen (HBsAg)",
      units = "IU/mL",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse (HBV transgenic, C57B/6N-Tg(1.28HBV)/Vst)",
    n_subjects = 76L,
    n_studies = 3L,
    weight_range = "Not reported",
    sex_female_pct = NA_real_,
    disease_state = "HBV transgenic mice (HBV replication model; not infected hepatocytes)",
    dose_range = "Single SC dose: 3 mg/kg (PK-PD and plasma PK studies); 0.1, 0.3, 1, 3 and 9 mg/kg (PD dose-ranging study)",
    regions = "China (preclinical studies)",
    notes = paste(
      "Li 2024 Methods 'PK and HBsAg data collection' and Table S1: a single-dose PK-PD study",
      "(21 mice, 3 per sacrifice time at days 2, 8, 15, 29, 57, 85 after 3 mg/kg SC, liver RBD1016,",
      "liver X-gene mRNA, serum HBsAg), a single-dose PD study (48 mice, 8 per group, half female,",
      "PBS or 0.1-9 mg/kg SC, serum HBsAg to day 85) and a separate plasma PK study (3 mg/kg SC,",
      "one mouse per time 0.25-10 h). The plasma and liver PK and the liver mRNA were fit to the",
      "3 mg/kg mean data (naive pooled); HBsAg was fit to all five single-dose groups.",
      "The subject count (76 = 21 + 48 + 7) includes the vehicle-control mice; body weights were",
      "not reported.",
      sep = " "
    )
  )

  paper_specific_parameters <- c("pow_mrna_hbsag")

  ini({
    # PK - Li 2024 Table 1, 'Mice Estimate (RSE%)' column
    lka <- log(2.10); label("Subcutaneous absorption rate constant Ka (1/h)") # Table 1 'Ka' mice = 2.10 (RSE 1.5%)
    lcl <- log(0.09); label("Plasma RBD1016 clearance CL (L/h)") # Table 1 'CL' mice = 0.09 (RSE 0.5%)
    lvc <- log(0.00267); label("Central (plasma) volume of distribution V (L)") # Table 1 'V' mice = 0.00267 (RSE 1.6%)
    lv_liver <- fixed(log(0.8)); label("Liver weight Vliver (g)") # Table 1 'Vliver' mice = 0.8 (Fixed), from the paper's ref. 11

    # ASGPR binding and uptake - Li 2024 Table 1, mice column
    lkon <- fixed(log(0.53)); label("Association rate constant for GalNAc to ASGPR Kon (1/(nM*h))") # Table 1 'Kon' mice = 0.53 (Fixed), Ayyar 2021
    lkoff <- fixed(log(1.32)); label("Dissociation rate constant for GalNAc to ASGPR Koff (1/h)") # Table 1 'Koff' mice = 1.32 (Fixed), Ayyar 2021
    lkdeg <- fixed(log(0.044)); label("Degradation rate constant for ASGPR Kdeg (1/h)") # Table 1 'Kdeg' mice = 0.044 (Fixed), Bon 2017; Discussion rounds it to 0.04
    lkint <- fixed(log(2.4)); label("Internalisation rate constant for bound ASGPR Kint (1/h)") # Table 1 'Kint' mice = 2.4 (Fixed), Ayyar 2021
    lrbase_target <- fixed(log(647)); label("Baseline ASGPR concentration R0 (nM)") # Table 1 'R0' mice = 647 (Fixed); Methods Equation 3 text 'assumed to be 647 nM'
    lkel_liver <- log(0.00101); label("First-order elimination rate constant of RBD1016 from liver Ke_liver (1/h)") # Table 1 'Ke_liver' mice = 0.00101 (RSE 4.7%); Results: liver half-life 28.9 days

    # PD - Li 2024 Table 1, mice column
    lkout_mrna <- log(0.0129); label("Degradation rate constant for target X-gene mRNA Kout_mRNA (1/h)") # Table 1 'Kout_mRNA' = 0.0129 (RSE 96.3%)
    lemax <- log(65.6); label("Maximal stimulation of target mRNA degradation Smax_mRNA (unitless)") # Table 1 'Smax_mRNA' = 65.6 (RSE 117%)
    lec50 <- log(6.62); label("Liver RBD1016 concentration at half-maximal stimulation SC50_Cliver (nmol/g)") # Table 1 'SC50_Cliver' = 6.62 (RSE 58.7%), unit printed as nM; see vignette
    lrbase_mrna <- fixed(log(100)); label("Baseline liver X-gene mRNA mRNA0, relative to vehicle control (%)") # Table 1 'mRNA0' = 100 (Fixed)
    lkout_hbsag <- log(0.0431); label("Degradation rate constant for serum HBsAg Kout_HBsAg (1/h)") # Table 1 'Kout_HBsAg' = 0.0431 (RSE 26.6%)
    pow_mrna_hbsag <- 2.29; label("Power of the mRNA ratio to baseline on HBsAg synthesis beta (unitless)") # Table 1 'beta' = 2.29 (RSE 23.8%)
    lrbase_hbsag <- log(85400); label("Baseline serum HBsAg HBsAg0 (IU/mL)") # Not tabulated: digitised by the maintainers from the t = 0 value of the model-prediction lines of Fig. 4 (five panels, 8.3e4-8.6e4, geometric mean 8.54e4)

    # Residual error: Methods 'Statistical model' gives Cobs = Cpred*(1 + eps1) + eps2 for every
    # output, but no sigma value is reported anywhere in the paper or its supplement.
    propSd <- fixed(0); label("Proportional residual error, plasma RBD1016; magnitude not reported (fraction)") # not reported
    addSd <- fixed(0); label("Additive residual error, plasma RBD1016; magnitude not reported (nM)") # not reported
    propSd_Cliver <- fixed(0); label("Proportional residual error, liver RBD1016; magnitude not reported (fraction)") # not reported
    addSd_Cliver <- fixed(0); label("Additive residual error, liver RBD1016; magnitude not reported (nmol/g)") # not reported
    propSd_mrna_liver <- fixed(0); label("Proportional residual error, liver X-gene mRNA; magnitude not reported (fraction)") # not reported
    addSd_mrna_liver <- fixed(0); label("Additive residual error, liver X-gene mRNA; magnitude not reported (%)") # not reported
    propSd_hbsag <- fixed(0); label("Proportional residual error, serum HBsAg; magnitude not reported (fraction)") # not reported
    addSd_hbsag <- fixed(0); label("Additive residual error, serum HBsAg; magnitude not reported (IU/mL)") # not reported
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    v_liver <- exp(lv_liver)
    kon <- exp(lkon)
    koff <- exp(lkoff)
    kdeg <- exp(lkdeg)
    kint <- exp(lkint)
    rbase_target <- exp(lrbase_target)
    kel_liver <- exp(lkel_liver)
    kout_mrna <- exp(lkout_mrna)
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    rbase_mrna <- exp(lrbase_mrna)
    kout_hbsag <- exp(lkout_hbsag)
    rbase_hbsag <- exp(lrbase_hbsag)

    # Ksyn = Kdeg x R0 (Methods, below Equation 4)
    ksyn <- kdeg * rbase_target
    # Kin_mRNA = Kout_mRNA x mRNA0 and Kin_HBsAg = Kout_HBsAg x HBsAg0 (Methods, below Equation 7)
    kin_mrna <- kout_mrna * rbase_mrna
    kin_hbsag <- kout_hbsag * rbase_hbsag

    # Equations 2-5 are written for concentrations in the plasma volume V (the free receptor R and
    # the complex RC included); the states here are the matching amounts (concentration x V), so
    # binding flux kon*Cc*R*V = kon*Cc*target. Equations 3-4 as printed omit the factor R from the
    # association term; Equation 2 carries it, and only Kon*Cplasma*R is dimensionally a rate.
    Cc <- central / vc
    bind <- kon * Cc * target
    unbind <- koff * complex

    # Equation 1: the dose is entered in nmol (mg/kg x body weight / MW 15479.38 g/mol); F is not
    # reported and is taken as 1.
    d/dt(depot) <- -ka * depot
    # Equation 2 (x V)
    d/dt(central) <- ka * depot - cl * Cc - bind + unbind
    # Equation 3 (x V)
    d/dt(target) <- ksyn * vc - kdeg * target - bind + unbind
    # Equation 4 (x V)
    d/dt(complex) <- bind - unbind - kint * complex
    # Equation 5 (x Vliver): dCliver/dt = Kint*RC*V/Vliver - Ke_liver*Cliver
    d/dt(liver) <- kint * complex - kel_liver * liver

    target(0) <- rbase_target * vc

    # Liver concentration (nmol/g); the paper's mice liver data and Fig. 2B are in nmol/g
    Cliver <- liver / v_liver

    # Equation 6: liver RBD1016 stimulates degradation of the target mRNA
    d/dt(mrna_liver) <- kin_mrna - kout_mrna * (1 + emax * Cliver / (Cliver + ec50)) * mrna_liver
    mrna_liver(0) <- rbase_mrna

    # Equation 7: HBsAg synthesis scales with (mRNA / mRNA0)^beta
    d/dt(hbsag) <- kin_hbsag * (mrna_liver / rbase_mrna)^pow_mrna_hbsag - kout_hbsag * hbsag
    hbsag(0) <- rbase_hbsag

    Cc ~ add(addSd) + prop(propSd) + combined2()
    Cliver ~ add(addSd_Cliver) + prop(propSd_Cliver) + combined2()
    mrna_liver ~ add(addSd_mrna_liver) + prop(propSd_mrna_liver) + combined2()
    hbsag ~ add(addSd_hbsag) + prop(propSd_hbsag) + combined2()
  })
}
