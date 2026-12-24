Tam_2011_cmaxDependentKill <- function() {
  description <- paste(
    "Methodology reference. Theoretical (illustrative; no data fitted).",
    "Hypothetical antimicrobial with one-compartment i.v. bolus PK",
    "(V = 20 L, half-life 1 h) driving a sigmoid Emax kill-rate function",
    "Kk * C^H / (C50^H + C^H) against a pathogen growing at Kg = 1.0 1/h.",
    "This is the Tam 2011 Figure 3 profile: concentration-dependent killing",
    "where Cmax/MIC is the most important index (Kk = 40 1/h, C50 = 100 mg/L,",
    "H = 4); the kill rate rises steeply above about 75 mg/L, so at 6000 mg",
    "daily the least fractionated regimen has the highest average kill",
    "rate. The state `cumkill` integrates the instantaneous kill rate, so the",
    "paper's dosing intensity (average kill rate) over a dosing interval tau",
    "is the change in cumkill over that interval divided by tau. There is no",
    "molecule and there are no patients; the two sibling profiles are",
    "Tam_2011_aucDependentKill and Tam_2011_timeDependentKill.",
    sep = " "
  )
  reference <- paste(
    "Tam VH, Nikolaou M. A novel approach to pharmacodynamic assessment of",
    "antimicrobial agents: new insights to dosing regimen design.",
    "PLoS Comput Biol. 2011;7(1):e1001043. doi:10.1371/journal.pcbi.1001043.",
    sep = " "
  )
  vignette <- "Tam_2011_antimicrobial_dosing_intensity"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # `cumkill` is the running integral of the instantaneous kill rate (unitless
  # count of e-fold kills); it is the integrand of the paper's dosing-intensity
  # equation, not an amount of drug, and has no canonical register entry.
  paper_specific_compartments <- c("cumkill")

  compartmentData <- list(
    central = list(analyte = "hypothetical antimicrobial", units = "mg", specimen = "serum", verified = TRUE),
    cumkill = list(
      analyte = "integrated kill rate (dimensionless)",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "None (methodology paper; hypothetical antimicrobial and pathogen, no subjects, no data fitted).",
    n_subjects = 0L,
    n_studies = 0L,
    disease_state = "N/A (theoretical illustration of dose-fractionation pharmacodynamics).",
    dose_range = paste(
      "6000 mg daily as 6000 mg q24h, 3000 mg q12h or 1500 mg q6h i.v. bolus",
      "(Methods, Basic assumptions; Table 1); the Figure 3 response surface",
      "sweeps the daily dose and dosing interval."
    ),
    regions = "N/A",
    scope_note = paste(
      "Filed under inst/modeldb/pharmacodynamics/ (not specificDrugs/) by the",
      "maintainers' decision: the paper is a methodology reference about the",
      "average kill rate as a measure of dosing intensity, illustrated with a",
      "hypothetical drug whose constants the authors chose. All values are",
      "therefore fixed()."
    ),
    notes = paste(
      "Three pharmacodynamic profiles share one structure and differ only in",
      "(Kk, C50, H) (Figures 2-4); each is packaged as its own file. The",
      "paper's supporting experiments (levofloxacin, gentamicin, amikacin,",
      "meropenem hollow-fibre studies, Table 2) are cited summaries, not",
      "models fitted in this paper."
    )
  )

  ini({
    # ---- Hypothetical-drug PK (Methods, Basic assumptions) ----
    lvc <- fixed(log(20)); label("Volume of distribution V (L)")  # Methods 'Basic assumptions': volume of distribution 20 liters
    lkel <- fixed(log(log(2) / 1)); label("Elimination rate constant kel = ln(2) / t1/2 (1/h)")  # Methods 'Basic assumptions': elimination half-life of 1 hour

    # ---- Pathogen growth (Methods, Basic assumptions) ----
    lkgrow <- fixed(log(1.0)); label("Growth rate of the target pathogen Kg (1/h)")  # Methods 'Basic assumptions': growth rate (Kg) of 1.0 h-1

    # ---- Sigmoid Emax kill function (Equation 1; Figure 3 caption) ----
    lkkill <- fixed(log(40)); label("Maximum kill rate Kk (1/h)")  # Figure 3 caption: Kk = 40.0 h-1
    lkc50 <- fixed(log(100)); label("Concentration for 50% of the maximum kill rate C50 (mg/L)")  # Figure 3 caption: C50 = 100.0 mg/l
    hill <- fixed(4); label("Sigmoidicity of the kill function H (unitless)")  # Figure 3 caption: H = 4.0
  })

  model({
    vc <- exp(lvc)
    kel <- exp(lkel)
    kgrow <- exp(lkgrow)
    kmax <- exp(lkkill)
    kc50 <- exp(lkc50)

    d/dt(central) <- -kel * central
    Cc <- central / vc

    # Equation 1 integrand: instantaneous kill rate at concentration C(t).
    kill <- kmax * Cc^hill / (kc50^hill + Cc^hill)
    # Kill rate in excess of growth; positive when killing outpaces growth.
    netkill <- kill - kgrow

    # Running integral of the kill rate. Equation 1:
    # D = (cumkill(t0 + tau) - cumkill(t0)) / tau.
    d/dt(cumkill) <- kill
  })
}
