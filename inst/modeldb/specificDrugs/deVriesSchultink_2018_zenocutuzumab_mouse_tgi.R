deVriesSchultink_2018_zenocutuzumab_mouse_tgi <- function() {
  description <- paste(
    "Preclinical (mouse, female CB.17 SCID bearing subcutaneous JIMT-1 human breast",
    "carcinoma xenografts). Sequential PK-PD tumor-growth-inhibition model for",
    "zenocutuzumab (MCLA-128), a HER2/HER3 bispecific IgG1 monoclonal antibody:",
    "two-compartment parallel linear and Michaelis-Menten PK scaled allometrically",
    "from cynomolgus monkeys to a 0.02 kg mouse (fixed from Table 1) drives an",
    "indirect-response inhibition of exponentially accelerating zero-order tumor",
    "growth plus direct Emax stimulation of first-order tumor cell death",
    "(de Vries Schultink 2018)."
  )
  reference <- paste(
    "de Vries Schultink AHM, Doornbos RP, Bakker ABH, Bol K, Throsby M, Geuijen C,",
    "Maussang D, Schellens JHM, Beijnen JH, Huitema ADR. Translational PK-PD modeling",
    "analysis of MCLA-128, a HER2/HER3 bispecific monoclonal antibody, to predict",
    "clinical efficacious exposure and dose. Invest New Drugs. 2018;36(6):1006-1015.",
    "doi:10.1007/s10637-018-0593-x."
  )
  vignette <- "deVriesSchultink_2018_zenocutuzumab"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "zenocutuzumab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "zenocutuzumab",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    effect = list(
      analyte = "indirect drug-effect modulator on tumor growth rate (relative, 1 at baseline)",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    ),
    tumor = list(
      analyte = "JIMT-1 breast carcinoma xenograft tumor volume",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (female CB.17 SCID, JIMT-1 human breast carcinoma xenograft)",
    n_subjects = 30L,
    n_studies = 1L,
    age_range = "8-12 weeks at tumor implantation",
    weight_median = "0.02 kg (assumed standard mouse weight for allometric PK scaling)",
    sex_female_pct = 100,
    disease_state = paste(
      "Subcutaneous JIMT-1 human breast carcinoma xenograft (5 x 10^6 cells in right flank);",
      "treatment started 8 days after implantation at tumor volumes of 108-172 mm^3."
    ),
    dose_range = paste(
      "Weekly intraperitoneal injections for 4 weeks (4 doses total): vehicle (PBS, n = 10),",
      "2.5 mg/kg (0.05 mg/mouse, n = 10), or 25 mg/kg (0.50 mg/mouse, n = 10). Model doses",
      "directly into central compartment with scaled IV PK (no PK sampling in mice)."
    ),
    regions = "Charles River Discovery Services, North Carolina, USA",
    notes = paste(
      "Tumor size measured twice weekly by caliper; volume = 0.5 * width^2 * length (mm^3).",
      "Mice euthanized on day 68 or at tumor volume 800 mm^3 (Methods 'Data (2)').",
      "PK parameters are allometrically scaled from cynomolgus monkeys to a 0.02 kg mouse",
      "and held fixed (Table 1 'Scaled parameters mice'). In Table 2, the printed units of",
      "KG ('hr-1') and KD ('mm3/h') are transposed relative to their definitions (zero-order",
      "growth rate in mm^3/h and first-order dying rate in 1/h), confirmed by reproducing",
      "Figures 4 and 5."
    )
  )

  ini({
    # Mouse PK parameters scaled allometrically from cynomolgus monkey PK to a
    # 0.02 kg mouse and held fixed during PD estimation (Table 1, 'Scaled parameters mice').
    lcl   <- fixed(log(2.75e-5)); label("Mouse linear clearance CL, scaled to 0.02 kg (L/h)")               # Table 1: Scaled CL = 2.75e-5 L/h
    lvc   <- fixed(log(9.06e-4)); label("Mouse central volume V1, scaled to 0.02 kg (L)")                   # Table 1: Scaled V1 = 9.06e-4 L
    lq    <- fixed(log(6.88e-5)); label("Mouse intercompartmental clearance Q, scaled to 0.02 kg (L/h)")    # Table 1: Scaled Q = 6.88e-5 L/h
    lvp   <- fixed(log(1.00e-3)); label("Mouse peripheral volume V2, scaled to 0.02 kg (L)")                # Table 1: Scaled V2 = 1.00e-3 L
    lvmax <- fixed(log(1.10e-3)); label("Mouse maximum nonlinear clearance rate Vmax, scaled to 0.02 kg (mg/h)") # Table 1: Scaled Vmax = 1.10e-3 mg/h
    lkm   <- fixed(log(0.219));   label("Michaelis-Menten constant Km, unscaled from cynomolgus monkey (mg/L)")  # Table 1: Km = 0.219 mg/L

    # Tumor growth inhibition PD parameters (Table 2 and Figure 2).
    # Note: Table 2 prints swapped units for KG ('hr-1') and KD ('mm3/h');
    # dimensional analysis and Figures 4-5 confirm KG is mm^3/h and KD is 1/h.
    lrbase <- log(177);           label("Baseline tumor volume Base (mm^3)")                                # Table 2: Base = 177 mm^3 (RSE 6.7%)
    lkgrow     <- log(0.338);         label("Zero-order tumor growth rate KG (mm^3/h)")                         # Table 2: KG = 0.338 (RSE 22.2%; unit printed as hr^-1, confirmed mm^3/h)
    lkkill_max  <- log(0.004);         label("Maximum first-order drug-induced tumor dying rate KD (1/h)")       # Table 2: KD = 0.004 (RSE 15.9%; unit printed as mm^3/h, confirmed 1/h)
    lkout  <- log(0.143);         label("Indirect-response turnover rate constant Kio for drug effect on KG (1/h)") # Table 2: Kio = 0.143 h^-1 (RSE 18.3%)
    imax   <- fixed(1);           label("Maximum fractional inhibition Emax of Kio (fraction)")             # Figure 2 caption: Emax = 1 (fixed)
    lec50  <- log(2.60);          label("MCLA-128 concentration at 50% of maximum inhibition of Kio, EC50 (mg/L)") # Table 2: EC50 = 2.60 mg/L (RSE 47.7%)
    lkc50  <- log(0.0102 / 1000); label("MCLA-128 concentration at 50% of maximum effect on KD, EC50_KD (mg/L)")   # Table 2: EC50_KD = 0.0102 ug/L = 1.02e-5 mg/L (RSE 25.1%)
    lkprog <- log(0.172 / 168);   label("Exponential tumor growth progression rate lambda (1/h)")           # Table 2: Progression factor = 0.172 week^-1 = 0.172/168 h^-1 (RSE 23%)

    # Between-subject variability on PD parameters (Table 2 reports %CV;
    # converted via omega^2 = log(1 + CV^2)).
    etalrbase ~ log(1 + 0.206^2) # Table 2: BSV Baseline = 20.6% CV (shrinkage 16.8%)
    etalkgrow     ~ log(1 + 0.551^2) # Table 2: BSV KG = 55.1% CV (shrinkage 1.10%)
    etalkkill_max  ~ log(1 + 0.355^2) # Table 2: BSV KD = 35.5% CV (shrinkage 24.8%)

    # Proportional residual error on tumor volume (Table 2: 25.6% CV, RSE 7.4%, shrinkage 5.9%).
    propSd <- 0.256; label("Proportional residual error on tumor volume (fraction)") # Table 2: Proportional residual error tumor compartment = 25.6% CV
  })

  model({
    # Fixed mouse PK parameters (0.02 kg allometric scale)
    cl   <- exp(lcl)
    vc   <- exp(lvc)
    q    <- exp(lq)
    vp   <- exp(lvp)
    vmax <- exp(lvmax)
    km   <- exp(lkm)

    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # Individual PD parameters
    rbase <- exp(lrbase + etalrbase)
    kgrow     <- exp(lkgrow     + etalkgrow)
    kkill_max  <- exp(lkkill_max  + etalkkill_max)
    kout  <- exp(lkout)
    kin   <- kout
    ec50  <- exp(lec50)
    kc50  <- exp(lkc50)
    kprog <- exp(lkprog)

    Cc <- central / vc

    # Two-compartment mouse PK with parallel linear and Michaelis-Menten elimination
    d/dt(central)     <- -kel * central - vmax * Cc / (km + Cc) - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                                          k12 * central - k21 * peripheral1

    # Indirect-response compartment inhibiting tumor growth rate KG (Figure 2; Init = 1)
    effect(0)    <- 1
    d/dt(effect) <- kin * (1 - imax * Cc / (ec50 + Cc)) - kout * effect

    # Tumor volume compartment with exponentially accelerating zero-order growth
    # inhibited by effect and direct Emax stimulation of first-order death (Figure 2 & Results)
    tumor(0)    <- rbase
    d/dt(tumor) <- kgrow * exp(kprog * time) * effect - kkill_max * (Cc / (kc50 + Cc)) * tumor

    tumor ~ prop(propSd)
  })
}
