Hagemann_2022_leap2 <- function() {
  description <- paste(
    "One-compartment pharmacokinetic model for exogenous and endogenous",
    "liver-expressed antimicrobial peptide 2 (LEAP2) in healthy lean young",
    "men (Hagemann 2022), fitted in Monolix 2019R1 using SAEM to intensive",
    "intravenous infusion and wash-out plasma LEAP2 profiles (n = 8).",
    "Combines constant zero-order endogenous LEAP2 production (kin) and",
    "exogenous IV infusion input into a single central compartment with",
    "linear first-order elimination (CL, Vc). Typical-value model: the",
    "source paper reports structural parameter means and SEMs without",
    "inter-individual variability or residual-error parameter estimates."
  )
  reference <- paste(
    "Hagemann CA, Jensen MS, Holm S, Gasbjerg LS, Byberg S, Skov-Jeppesen K,",
    "Hartmann B, Holst JJ, Dela F, Vilsboll T, Christensen MB, Holst B, Knop FK.",
    "LEAP2 reduces postprandial glucose excursions and ad libitum food intake in healthy men.",
    "Cell Rep Med. 2022;3(4):100582. doi:10.1016/j.xcrm.2022.100582."
  )
  vignette <- "Hagemann_2022_leap2"
  dosing <- "central"

  # Encoded natively in the source's molar and minute units (kin in nmol/min,
  # CL in L/min, Vc in L, Cc in nmol/L) so no molecular-weight conversion
  # enters ini() or model(). Figures 2A and S1A display LEAP2 in ng/mL;
  # conversion using the paper's stated equivalence (25 pmol/kg/min =
  # 115 ng/kg/min, i.e., 4.60 ng/pmol) is performed in the validation vignette.
  units <- list(time = "min", dosing = "nmol", concentration = "nmol/L")

  compartmentData <- list(
    central = list(
      analyte  = "LEAP2",
      units    = "nmol",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 8L,
    n_studies      = 1L,
    age_range      = "18-25 years (inclusion criteria; full crossover cohort n = 20 median 23, IQR 20-25 years)",
    weight_range   = "full crossover cohort n = 20 median 80.3 kg (IQR 74.9-88.2 kg); PK substudy n = 8 not tabulated separately",
    sex_female_pct = 0,
    race_ethnicity = c(White = 100),
    disease_state  = "healthy lean young men",
    dose_range     = "IV LEAP2 infusion: 10 min loading at ~101 pmol/kg/min followed by 110 min maintenance at ~25 pmol/kg/min (120 min infusion + 150 min wash-out)",
    regions        = "Denmark (Copenhagen University Hospital - Herlev and Gentofte)",
    notes          = paste(
      "Eight healthy young Caucasian men recruited from the 20-subject",
      "randomized, double-blind, placebo-controlled crossover trial (Table 1;",
      "inclusion BMI 20-30 kg/m^2, full cohort median BMI 23.1 [IQR 22.3-25.0]",
      "kg/m^2, fasting glucose 5.2 [5.0-5.3] mmol/L, HbA1c 32 [29-33] mmol/mol).",
      "PK substudy conducted May-June 2021 (STAR Methods, 'Pharmacokinetic",
      "parameters of LEAP2 in healthy men'; Document S1 Figure S1). Plasma",
      "LEAP2 was assayed by an in-house N-terminal radioimmunoassay (detection",
      "range 5-500 pmol/L, intra- and inter-assay CV < 12%). Parameters were",
      "estimated in Monolix 2019R1 (SAEM); IIV variances and residual error",
      "were not reported in the publication."
    )
  )

  ini({
    # Structural parameters (Results, 'Pharmacokinetic parameters of exogenous
    # LEAP2 in healthy men'). Reported as mean +/- SEM: CL = 0.86 +/- 0.17 L/min,
    # V = 14 +/- 5.3 L, kin = 1.9 +/- 0.14 nmol/min (derived t1/2 = 9.1 +/- 2.5 min).
    lcl  <- log(0.86); label("Metabolic clearance rate of LEAP2 (L/min)")           # Results, 'Pharmacokinetic parameters of exogenous LEAP2 in healthy men': 0.86 +/- 0.17 L/min
    lvc  <- log(14);   label("Volume of distribution of LEAP2 (L)")                 # Results, 'Pharmacokinetic parameters of exogenous LEAP2 in healthy men': 14 +/- 5.3 L
    lkin <- log(1.9);  label("Endogenous zero-order production rate of LEAP2 (nmol/min)") # Results, 'Pharmacokinetic parameters of exogenous LEAP2 in healthy men': 1.9 +/- 0.14 nmol/min

    # Residual error not reported in the source publication; set to zero for
    # deterministic typical-value simulation.
    propSd <- fixed(0); label("Proportional residual error; not reported in source (fraction)") # Not reported in Hagemann 2022; set to 0 for typical-value simulation
  })

  model({
    # 1. Structural parameters (typical values; IIV not reported in source)
    cl  <- exp(lcl)
    vc  <- exp(lvc)
    kin <- exp(lkin)

    # 2. Micro-constant
    kel <- cl / vc

    # 3. One-compartment ODE with constant endogenous production and linear
    #    first-order elimination (STAR Methods, 'Quantification and statistical
    #    analysis'). Initialised at endogenous steady state (kin / kel).
    central(0)    <- kin / kel
    d/dt(central) <- kin - kel * central

    # 4. Observation (plasma LEAP2 concentration in nmol/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
