Magnard_2021_PF03446962_qe_human <- function() {
  description <- paste(
    "Predicted (first-in-human projection). Two-compartment mechanistic",
    "target-mediated drug disposition (TMDD) population PK model under",
    "the quasi-equilibrium (QE) approximation for IV PF-03446962 (fully",
    "human anti-ALK1 IgG2 monoclonal antibody) scaled from cynomolgus",
    "monkey (Magnard_2021_PF03446962_qe_cyno) to a 70 kg human for Simulx",
    "prediction of Phase I PK (Goff et al. 2016) and first-in-human MABEL",
    "(Magnard 2021 PAGE 29 Abstr 9613). Selected final translational model:",
    "central volume is set to 40 mL/kg, linear rate constants are scaled by",
    "(70/4)^(-0.25), baseline receptor R0 (1.27 nM) and IIV CVs are carried",
    "from monkey, and kint (18 /day), kdeg (5 /day), and KD (2.9 nM) are",
    "set to human experimental values; all parameters are held constant (no",
    "human data were fitted). Doses in nmol/kg (1 mg/kg = 6.667 nmol/kg at",
    "150 kDa IgG2 MW), Cc is free plasma PF-03446962 in nM, and",
    "free_target_frac is free ALK1 relative to baseline R0 used to evaluate",
    "MABEL (predicted ~0.005 mg/kg). Residual error not reported and held",
    "at zero.",
    sep = " "
  )
  reference <- paste(
    "Magnard C, Traynard P, Twarogowska M, Ayral G.",
    "Simulation of first-in-human using an allometrically scaled population",
    "mechanistic TMDD model with preclinical monkey data, using the MonolixSuite.",
    "PAGE 29 (2021) Abstr 9613 [www.page-meeting.org/?abstract=9613].",
    sep = " "
  )
  vignette <- "Magnard_2021_PF03446962"
  units <- list(time = "day", dosing = "nmol/kg", concentration = "nM")

  compartmentData <- list(
    central = list(
      analyte = "PF-03446962 (total central: free + ALK1-bound)",
      units = "nmol/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "PF-03446962 (free ligand in tissue)",
      units = "nmol/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    target_total = list(
      analyte = "ALK1 receptor (total: free + PF-03446962-bound)",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human (predicted from cynomolgus monkey)",
    n_subjects = NA_integer_,
    n_studies = 0L,
    weight_median = "70 kg (nominal human body weight used for allometric scaling)",
    disease_state = "Advanced solid tumors (Phase I comparison cohort, Goff et al. 2016; no human data were fitted)",
    dose_range = "PK validation: 0.5-15 mg/kg IV infusion (8 dose levels, Goff et al. 2016); MABEL simulation: 0.005-3 mg/kg IV",
    regions = "not applicable",
    notes = paste(
      "Mechanistic translational projection from cynomolgus monkey (4 kg) to",
      "human (70 kg), validated against averaged Phase I serum PK data (8",
      "dose levels, n = 6 per group) from Goff et al. (2016) Clin Cancer Res",
      "22(9):2146-2154, and used to predict human MABEL (0.005 mg/kg).",
      "Parameters from poster 'Parameter scaling' table, 'TMDD QE' column.",
      "Doses are encoded in nmol/kg (1 mg/kg = 6.667 nmol/kg at 150 kDa IgG2",
      "MW) so central / (vc / 1000) yields nM directly.",
      sep = " "
    )
  )

  ini({
    # Human-scaled structural PK and target parameters (Poster: 'Parameter scaling' table, 'TMDD QE' column).
    # All values are projected / experimental rather than estimated from human data, so wrapped in fixed().
    lvc <- fixed(log(40)); label("Apparent central volume of distribution V/F; typical IgG value (mL/kg)") # Poster 'Parameter scaling' table, TMDD QE: V/F = 40 mL/kg (typical value for IgGs)
    lkel <- fixed(log(0.075)); label("First-order linear elimination rate constant k; allometrically scaled (1/day)") # Poster 'Parameter scaling' table, TMDD QE: k = 0.075 /day (= 0.153 * (70/4)^(-0.25))
    lk12 <- fixed(log(0.413)); label("Central-to-peripheral rate constant k12; allometrically scaled (1/day)") # Poster 'Parameter scaling' table, TMDD QE: k12 = 0.413 /day (= 0.846 * (70/4)^(-0.25))
    lk21 <- fixed(log(0.207)); label("Peripheral-to-central rate constant k21; allometrically scaled (1/day)") # Poster 'Parameter scaling' table, TMDD QE: k21 = 0.207 /day (= 0.424 * (70/4)^(-0.25))
    lrbase_target <- fixed(log(1.27)); label("Baseline free ALK1 receptor concentration R0; assumed identical to monkey (nM)") # Poster 'Parameter scaling' table, TMDD QE: R0 = 1.27 nM (assumed identical)
    lkint <- fixed(log(18)); label("Drug-receptor complex internalization rate constant kint; human experimental value (1/day)") # Poster 'Parameter scaling' table, TMDD QE: kint = 18 /day (human experimental value)
    lkdeg <- fixed(log(5)); label("Free ALK1 receptor degradation rate constant kdeg; human experimental value (1/day)") # Poster 'Parameter scaling' table, TMDD QE: kdeg = 5 /day (human experimental value)
    lkd <- fixed(log(2.9)); label("Equilibrium dissociation constant KD; human experimental value (nM)") # Poster 'Parameter scaling' table, TMDD QE: KD = 2.9 nM (human experimental value)

    # Inter-individual variability carried unchanged from monkey TMDD-QE fit (Poster 'Parameter scaling' table, 'TMDD QE' CV column).
    # No IIV on kint or KD (poster CV = '-').
    etalvc ~ fixed(log(0.173^2 + 1)) # Poster 'Parameter scaling' table, TMDD QE: 'V/F' CV = 17.3%
    etalkel ~ fixed(log(0.147^2 + 1)) # Poster 'Parameter scaling' table, TMDD QE: 'k' CV = 14.7%
    etalk12 ~ fixed(log(0.204^2 + 1)) # Poster 'Parameter scaling' table, TMDD QE: 'k12' CV = 20.4%
    etalk21 ~ fixed(log(0.156^2 + 1)) # Poster 'Parameter scaling' table, TMDD QE: 'k21' CV = 15.6%
    etalrbase_target ~ fixed(log(0.301^2 + 1)) # Poster 'Parameter scaling' table, TMDD QE: 'R0' CV = 30.1%
    etalkdeg ~ fixed(log(0.373^2 + 1)) # Poster 'Parameter scaling' table, TMDD QE: 'kdeg' CV = 37.3%

    # Residual error: not reported in the PAGE abstract or poster.
    propSd <- fixed(0); label("Proportional residual error; not reported in source (fraction)") # Not reported in Magnard 2021 abstract or poster
  })
  model({
    vc <- exp(lvc + etalvc)
    kel <- exp(lkel + etalkel)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    rbase_target <- exp(lrbase_target + etalrbase_target)
    kint <- exp(lkint)
    kdeg <- exp(lkdeg + etalkdeg)
    kd <- exp(lkd)

    # Zero-order receptor synthesis rate at drug-free steady state (nM/day).
    ksyn <- kdeg * rbase_target

    # Initial condition: drug-free equilibrium total receptor concentration (nM).
    target_total(0) <- rbase_target

    # Quasi-equilibrium (QE) algebra (Monolix TMDD-QE library; Mager & Krzyzanski 2005).
    vc_l <- vc / 1000
    ligand_total <- central / vc_l
    ligand_unbound <- 0.5 * ((ligand_total - target_total - kd) + sqrt((ligand_total - target_total - kd)^2 + 4 * kd * ligand_total))
    target_unbound <- target_total * kd / (kd + ligand_unbound)
    cplx <- target_total * ligand_unbound / (kd + ligand_unbound)

    # Linear elimination and tissue distribution act on free ligand; complex
    # is eliminated by internalization at rate kint (Poster QE scheme).
    d/dt(central) <- -kel * ligand_unbound * vc_l - k12 * ligand_unbound * vc_l + k21 * peripheral1 - kint * cplx * vc_l
    d/dt(peripheral1) <- k12 * ligand_unbound * vc_l - k21 * peripheral1
    d/dt(target_total) <- ksyn - kdeg * target_unbound - kint * cplx

    # Derived free-receptor fraction relative to baseline (human MABEL readout).
    frac_target_unbound <- target_unbound / rbase_target

    # Observed plasma concentration is free PF-03446962 (nM).
    Cc <- ligand_unbound
    Cc ~ prop(propSd)
  })
}
