Magnard_2021_PF03446962_qe_cyno <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). Two-compartment mechanistic",
    "target-mediated drug disposition (TMDD) population PK model under",
    "the quasi-equilibrium (QE) approximation for IV PF-03446962 (fully",
    "human anti-ALK1 IgG2 monoclonal antibody) fitted in Monolix to",
    "single- and multiple-dose monkey data extracted from Luu et al. 2012",
    "(Magnard 2021 PAGE 29 Abstr 9613). Selected mechanistic model:",
    "complex internalization rate (kint = 14 /day via FACS) and binding",
    "affinity (KD = 2.4 nM via SPR) are held at monkey experimental",
    "values, while V/F, k, k12, k21, baseline ALK1 receptor R0, and kdeg",
    "are estimated with log-normal IIV (poster CV column). Doses in",
    "nmol/kg (1 mg/kg = 6.667 nmol/kg at 150 kDa IgG2 MW), Cc is free",
    "plasma PF-03446962 in nM, and free_target_frac gives free ALK1",
    "relative to baseline R0. Residual error was not reported and is held",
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
    species = "cynomolgus monkey",
    n_subjects = 14L,
    n_studies = 1L,
    weight_median = "4 kg (nominal monkey body weight used for allometric scaling)",
    disease_state = "healthy (preclinical)",
    dose_range = "Single IV infusion 5 mg/kg; multiple IV infusions 2, 10, and 50 mg/kg QW x 5 doses (Luu et al. 2012)",
    regions = "preclinical",
    notes = paste(
      "Dense PK profiles from 14 cynomolgus monkeys after single and multiple",
      "IV infusion doses of PF-03446962, extracted from Luu et al. (2012)",
      "J Pharmacol Exp Ther 341(3):702-708. Parameters from poster section",
      "'Modeling of the monkey data with Monolix' -> 'TMDD Quasi-equilibrium",
      "model' and 'Experimental values' box. Doses are encoded in nmol/kg",
      "(1 mg/kg = 6.667 nmol/kg at 150 kDa IgG2 MW) so central / (vc / 1000)",
      "yields nM directly.",
      sep = " "
    )
  )

  ini({
    # Structural PK and target parameters (Poster: 'TMDD Quasi-equilibrium model' & 'Experimental values')
    lvc <- log(22.2); label("Apparent central volume of distribution V/F (mL/kg)") # Poster monkey TMDD QE table: V/F = 22.2 mL/kg
    lkel <- log(0.153); label("First-order linear elimination rate constant k (1/day)") # Poster monkey TMDD QE table: k = 0.153 /day
    lk12 <- log(0.846); label("Central-to-peripheral distribution rate constant k12 (1/day)") # Poster monkey TMDD QE table: k12 = 0.846 /day
    lk21 <- log(0.424); label("Peripheral-to-central distribution rate constant k21 (1/day)") # Poster monkey TMDD QE table: k21 = 0.424 /day
    lrbase_target <- log(1.27); label("Baseline free ALK1 receptor concentration R0 (nM)") # Poster monkey TMDD QE table: R0 = 1.27 nM
    lkint <- fixed(log(14)); label("Drug-receptor complex internalization rate constant kint; FACS experimental value (1/day)") # Poster monkey TMDD QE table & Experimental values box: kint = 14 /day (fixed, internalization via FACS)
    lkdeg <- log(20.1); label("Free ALK1 receptor degradation rate constant kdeg (1/day)") # Poster monkey TMDD QE table: kdeg = 20.1 /day
    lkd <- fixed(log(2.4)); label("Equilibrium dissociation constant KD; SPR experimental value (nM)") # Poster monkey TMDD QE table & Experimental values box: KD = 2.4 nM (fixed, surface plasmon resonance)

    # Inter-individual variability: poster reports log-normal %CV; omega^2 = log(CV^2 + 1).
    # No IIV on experimental constants kint and KD (poster CV = '-').
    etalvc ~ log(0.173^2 + 1) # Poster monkey TMDD QE table: 'V/F' CV = 17.3%
    etalkel ~ log(0.147^2 + 1) # Poster monkey TMDD QE table: 'k' CV = 14.7%
    etalk12 ~ log(0.204^2 + 1) # Poster monkey TMDD QE table: 'k12' CV = 20.4%
    etalk21 ~ log(0.156^2 + 1) # Poster monkey TMDD QE table: 'k21' CV = 15.6%
    etalrbase_target ~ log(0.301^2 + 1) # Poster monkey TMDD QE table: 'R0' CV = 30.1%
    etalkdeg ~ log(0.373^2 + 1) # Poster monkey TMDD QE table: 'kdeg' CV = 37.3%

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
    # central holds total central ligand amount (nmol/kg, free + complex);
    # vc_l = vc / 1000 is central volume in L/kg, so ltot is in nmol/L (nM).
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

    # Derived free-receptor fraction relative to baseline (surrogate PD readout).
    frac_target_unbound <- target_unbound / rbase_target

    # Observed plasma concentration is free PF-03446962 (nM).
    Cc <- ligand_unbound
    Cc ~ prop(propSd)
  })
}
