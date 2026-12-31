Li_2019_enasidenib <- function() {
  description <- "Semi-mechanistic population PK/PD model of oral enasidenib and its induction of CYP3A in adults with IDH2-mutant advanced hematologic malignancies (mainly relapsed or refractory acute myeloid leukemia). Enasidenib PK is one-compartment with first-order absorption and elimination (apparent CL/F and V/F, time in days). Plasma enasidenib stimulates the zero-order production of a relative CYP3A enzyme pool through an Emax function (enzyme turnover with production equal to the first-order turnover constant, so the drug-free enzyme amount is 1), and the CYP3A pool drives formation of the plasma 4beta-hydroxycholesterol/cholesterol concentration ratio, which is eliminated first order (the Ngaimisi 2014 CYP3A-marker model). The enzyme turnover and ratio formation rate constants are fixed to the Ngaimisi 2014 values. Both outputs carry log-normal residual error."
  reference <- paste(
    "Li Y, Connarn JN, Chen J, Tong Z, Palmisano M, Zhou S.",
    "Modeling and simulation of the endogenous CYP3A induction marker",
    "4beta-hydroxycholesterol during enasidenib treatment.",
    "Clin Pharmacol. 2019;11:39-50. doi:10.2147/CPAA.S192687.",
    "Fixed CYP3A turnover and 4beta-hydroxycholesterol/cholesterol formation",
    "rate constants from Ngaimisi E, Minzi O, Mugusi S, et al.",
    "J Antimicrob Chemother. 2014;69(12):3311-3319. doi:10.1093/jac/dku286.",
    sep = " "
  )
  vignette <- "Li_2019_enasidenib"
  paper_specific_parameters <- c("lkform_ratio_4bhc_chol")
  units <- list(time = "day", dosing = "mg", concentration = "ng/mL")
  dosing <- "depot"

  # The 4beta-hydroxycholesterol/cholesterol RATIO is the modelled state; the
  # register's hydroxycholesterol_4beta and total_cholesterol states carry the
  # two concentrations separately, which this model never resolves.
  paper_specific_compartments <- c("ratio_4bhc_chol")

  compartmentData <- list(
    depot = list(analyte = "enasidenib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "enasidenib", units = "mg", specimen = "plasma", verified = TRUE),
    enzyme = list(
      analyte = "CYP3A enzyme amount relative to the drug-free baseline",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    ),
    ratio_4bhc_chol = list(
      analyte = "4beta-hydroxycholesterol / cholesterol plasma concentration ratio",
      units = "(unitless)",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 298L,
    n_studies = 1L,
    age_range = "(not reported)",
    weight_range = "(not reported)",
    sex_female_pct = NA_real_,
    race_ethnicity = "(not reported)",
    disease_state = "Advanced hematologic malignancies with an IDH2 mutation, mainly relapsed or refractory acute myeloid leukemia (study AG221-C-001).",
    dose_range = "Oral enasidenib 50-650 mg once daily or 30-150 mg twice daily (Phase I dose escalation); 100 mg once daily in the Phase I and II expansion portions; continuous dosing in 28-day cycles.",
    regions = "United States and France (Table S1 ethics committees).",
    notes = "Phase I/II, multicenter, open-label, three-part study AG221-C-001. PK: 298 subjects, 6,600 enasidenib plasma concentrations (Phase I dose escalation, Phase I expansion, Phase II expansion). PD: 36 subjects from the Phase I portions with 268 4beta-hydroxycholesterol and/or cholesterol records (Table 1; 15 of 36 at 100 mg QD). Demographics are not reported in the paper."
  )

  ini({
    # Enasidenib PK -- Table 2 'Population pharmacokinetic estimates' (Mean column)
    lka <- log(22.10)
    label("Absorption rate constant Ka (1/day)") # Table 2 Ka 22.10 1/day
    lvc <- log(97.7)
    label("Apparent central volume of distribution V/F (L)") # Table 2 V/F 97.7 L
    lcl <- log(9.39)
    label("Apparent clearance CL/F (L/day)") # Table 2 CL/F 9.39 L/day

    # CYP3A induction and 4beta-hydroxycholesterol/cholesterol ratio -- Table 3
    lkout_enzyme <- fixed(log(0.238))
    label("First-order CYP3A turnover rate constant KO; production Kin = KO (1/day)") # Table 3 KO 0.238 (fixed), from Ngaimisi 2014
    lemax <- log(7.36)
    label("Maximum enasidenib stimulation of CYP3A production Emax (unitless)") # Table 3 Emax 7.36
    lec50 <- log(31400)
    label("Enasidenib concentration giving half of Emax, EC50 (ng/mL)") # Table 3 EC50 31,400 ng/mL
    lkform_ratio_4bhc_chol <- fixed(log(4.28e-6))
    label("Formation rate constant of the 4beta-hydroxycholesterol/cholesterol ratio KF (1/day)") # Table 3 'KF (1/day) x 10^6' 4.28 (fixed), from Ngaimisi 2014
    lkout_ratio_4bhc_chol <- log(0.0369)
    label("Elimination rate constant of the 4beta-hydroxycholesterol/cholesterol ratio K (1/day)") # Table 3 'K (1/day) x 10^2' 3.69
    lrbase_ratio_4bhc_chol <- fixed(log(4.52e-5))
    label("Initial (pre-dose) 4beta-hydroxycholesterol/cholesterol ratio (unitless)") # Discussion: baseline ratio about 4.52e-5 in R/R AML; initial condition not stated, see vignette

    # Between-subject variability (variances on the log scale)
    etalka ~ 1.88 # Table 2 omega^2 (Ka) 1.88
    etalvc ~ 0.309 # Table 2 omega^2 (V/F) 0.309
    etalcl ~ 0.321 # Table 2 omega^2 (CL/F) 0.321
    etalkform_ratio_4bhc_chol ~ 0.18 # Table 3 omega^2 (KF) 0.18
    etalkout_ratio_4bhc_chol ~ 0.0887 # Table 3 omega^2 (K) 0.0887
    etalkout_enzyme ~ 4.01 # Table 3 omega^2 (KO) 4.01

    # Residual error: ln(C) = ln(Cm) + eps (Methods); variances from the tables
    expSd <- sqrt(0.164)
    label("Log-scale residual SD, enasidenib plasma concentration (unitless)") # Table 2 delta^2 (sigma^2) 0.164
    expSd_ratio_4bhc_chol <- sqrt(0.0651)
    label("Log-scale residual SD, 4beta-hydroxycholesterol/cholesterol ratio (unitless)") # Table 3 delta^2 (sigma^2) 0.0651
  })
  model({
    # Individual parameters
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    cl <- exp(lcl + etalcl)
    kout_enzyme <- exp(lkout_enzyme + etalkout_enzyme)
    kin_enzyme <- kout_enzyme # Kin = KO: unit CYP3A amount at drug-free equilibrium
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    kform_ratio_4bhc_chol <- exp(lkform_ratio_4bhc_chol + etalkform_ratio_4bhc_chol)
    kout_ratio_4bhc_chol <- exp(lkout_ratio_4bhc_chol + etalkout_ratio_4bhc_chol)
    rbase_ratio_4bhc_chol <- exp(lrbase_ratio_4bhc_chol)

    kel <- cl / vc

    # Enasidenib plasma concentration; mg/L x 1000 = ng/mL
    Cc <- central / vc * 1000

    # Equations 2-5
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    d/dt(enzyme) <- kin_enzyme * (1 + emax * Cc / (ec50 + Cc)) - kout_enzyme * enzyme
    d/dt(ratio_4bhc_chol) <- kform_ratio_4bhc_chol * enzyme - kout_ratio_4bhc_chol * ratio_4bhc_chol

    enzyme(0) <- 1
    ratio_4bhc_chol(0) <- rbase_ratio_4bhc_chol

    Cc ~ lnorm(expSd)
    ratio_4bhc_chol ~ lnorm(expSd_ratio_4bhc_chol)
  })
}
