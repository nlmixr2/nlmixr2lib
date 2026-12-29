Yang_2021_covalent_inhibitor <- function() {
  description <- paste(
    "Theoretical (deterministic mechanistic PK/PD; no clinical data fitted).",
    "One-compartment oral PK model with first-order absorption and irreversible",
    "target-mediated drug disposition (TMDD) coupled to a one-compartment",
    "pharmacological target turnover model for targeted covalent drugs (also",
    "applicable to protein degraders). Developed to quantify how target",
    "expression (Ctarget,baseline), target turnover half-life (kdeg), required",
    "trough inhibition, apparent covalent inactivation potency (kinact,app =",
    "kinact/KI), systemic nontarget-mediated clearance (CL), and hepatic",
    "first-pass bioavailability (Fpo) govern achieving a low human daily dose",
    "(<=10 mg/day), and applied in early discovery of the BTK inhibitor",
    "branebrutinib. Defaults represent the 70 kg reference human with MW = 500",
    "g/mol, moderate clearance (6 mL/min/kg = 25.2 L/h; hepatic ER = 0.3),",
    "Vd = 70 L (1 L/kg), ka = 0.5 1/h, Fpo = 1, Ctarget,baseline = 10 nM,",
    "kdeg = 0.01 1/h (turnover t1/2 = 69 h), and moderate inactivation potency",
    "kinact,app = 0.06 1/(nM*h). No IIV or residual error is reported."
  )
  reference <- paste(
    "Yang Z. Achieving a low human dose for targeted covalent drugs:",
    "Pharmacokinetic and pharmacodynamic considerations on target",
    "characteristics and drug attributes.",
    "Biopharm Drug Dispos. 2021;42(4):150-159.",
    "doi:10.1002/bdd.2263.",
    sep = " "
  )
  vignette <- "Yang_2021_covalent_inhibitor"
  units <- list(time = "h", dosing = "mg", concentration = "nM")

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "targeted covalent drug (generic)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "targeted covalent drug (generic)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    target = list(
      analyte = "free (unmodified) pharmacological target",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human (theoretical 70 kg reference adult; no subjects fitted)",
    n_subjects = NA_integer_,
    n_studies = 0L,
    weight_median = "70 kg",
    disease_state = paste(
      "not applicable (theoretical simulation framework motivated by",
      "Bruton's tyrosine kinase covalent inhibitors for autoimmune diseases)"
    ),
    dose_range = paste(
      "once-daily oral dosing (QD); doses solved to achieve 20-90% steady-state",
      "trough target inhibition (e.g., 1.5, 10, 50, and 165 mg QD in Figure 3;",
      "0.01 to >10^5 mg across parameter sweeps in Figures 2 and 4-8)"
    ),
    notes = paste(
      "Deterministic theoretical simulation paper conducted in SAAM II v2.3",
      "(Sections 2.1-2.2, pp. 151-153). No clinical or preclinical dataset is",
      "fitted in the main paper, so no demographic table, IIV, or residual",
      "error is reported. Reference human body weight = 70 kg and drug",
      "molecular weight = 500 g/mol. Swept simulation grid: Ctarget,baseline =",
      "10, 30, 100, 300, 1000 nM; target turnover t1/2 = 6, 12, 24, 48, 69,",
      "120 h; systemic nontarget-mediated CL = 2, 6, 10, 16 mL/min/kg (and",
      "1-18 mL/min/kg for ER 0.05-0.9 with hepatic blood flow Qh = 20",
      "mL/min/kg); kinact,app = 0.006, 0.06, 0.6, and 6 1/(nM*h); Fpo = 1.0",
      "(or 1 - CL/Qh per Eq. 10 when evaluating hepatic first-pass effect)."
    )
  )

  ini({
    # PK structural parameters for a 70 kg reference human (Section 2.2.2, p. 152)
    lka <- fixed(log(0.5))
    label("First-order oral absorption rate constant ka (1/h)") # Section 2.2.2, p. 152: ka = 0.5 h^-1

    # Swept CL values: 2, 6, 10, 16 mL/min/kg -> 8.4, 25.2, 42.0, 67.2 L/h (for 70 kg)
    # Default set to 6 mL/min/kg = 25.2 L/h (hepatic extraction ratio ER = 0.3, moderate CL)
    lcl <- fixed(log(25.2))
    label("Systemic nontarget-mediated drug clearance CL (L/h)") # Section 2.2.2, p. 152: CL = 6 mL/min/kg * 70 kg * 60/1000 = 25.2 L/h (ER = 0.3)

    lvc <- fixed(log(70))
    label("Drug volume of distribution Vd (L)") # Section 2.2.2, p. 152: Vd = 1 L/kg * 70 kg = 70 L

    lfdepot <- fixed(log(1))
    label("Oral bioavailability Fpo (fraction)") # Section 2.2.2, p. 152: Fpo = 100% (1.0) in base simulations; Eq. 10 uses Fpo = 1 - CL/Qh

    # Target turnover and irreversible inactivation parameters (Sections 2.2.1-2.2.2, pp. 151-153)
    lkdeg <- fixed(log(0.01))
    label("First-order target degradation rate constant kdeg (1/h)") # Section 2.2.1, p. 151: kdeg = 0.01 h^-1 (turnover t1/2 = ln(2)/0.01 = 69.3 h, reported as 69 h)

    lrbase_target <- fixed(log(10))
    label("Baseline free target concentration Ctarget,baseline (nM)") # Section 2.2.1, p. 151: baseline target concentration = 10 nM (swept 10-1000 nM)

    # Swept kinact,app values: 0.006, 0.06, 0.6, and 6 1/(nM*h)
    # Default set to 0.06 1/(nM*h) (moderate potency; used in Figure 3)
    lkirrev <- fixed(log(0.06))
    label("Apparent second-order target inactivation rate constant kinact,app (1/(nM*h))") # Section 2.2.2, p. 153: kinact,app = kinact/KI = 0.06 nM^-1 h^-1 (moderate potency)

    # Deterministic simulation model: no residual error reported in source
    propSd <- fixed(0)
    label("Proportional residual error on plasma drug Cc; not published (fraction)") # Deterministic SAAM II simulation; no residual error reported
  })

  model({
    # Physical constant for mg/L -> nM conversion (Section 2.2.2, p. 152):
    # MW = 500 g/mol -> 1 mg/L = (1e6 / 500) = 2000 nmol/L = 2000 nM
    mw <- 500

    # Structural PK and PD parameters
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    fdepot <- exp(lfdepot)
    kdeg <- exp(lkdeg)
    rbase_target <- exp(lrbase_target)
    kirrev <- exp(lkirrev)

    # Micro-constant for systemic nontarget-mediated elimination
    kel <- cl / vc

    # Initial condition (Eq. 9, p. 151): free target starts at drug-free steady state
    target(0) <- rbase_target

    # ODE system (Eqs. 1, 2, and 6, p. 151)
    # Eq. 1: drug amount at the oral absorption site (mg)
    d/dt(depot) <- -ka * depot

    # Eq. 2 (amount form, mg): central drug removed by linear systemic CL and
    # irreversible covalent binding to target (-kirrev * target * central).
    # Scaling Eq. 2 from nmol/h to mg/h by MW / 1e6 leaves all rate terms invariant.
    d/dt(central) <- ka * depot - kel * central - kirrev * target * central

    # Eq. 6 (concentration form, nM): zero-order target production (Eq. 4:
    # Rproduction/Vtarget = kdeg * Ctarget,baseline), first-order degradation,
    # and irreversible drug-mediated inactivation (-kirrev * Cp * target).
    # Cp = (central / vc) * (1e6 / mw) is written inline to ensure state evaluation.
    d/dt(target) <- kdeg * rbase_target - kdeg * target -
      kirrev * ((central / vc) * (1e6 / mw)) * target

    # Oral bioavailability (Eq. 7, p. 151)
    f(depot) <- fdepot

    # Observables: plasma drug concentration (nM) and percent target inhibition (%)
    Cc <- (central / vc) * (1e6 / mw)
    targetInhib <- 100 * (1 - target / rbase_target)

    Cc ~ prop(propSd)
  })
}
