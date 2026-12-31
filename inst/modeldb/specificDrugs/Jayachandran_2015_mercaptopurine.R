Jayachandran_2015_mercaptopurine <- function() {
  description <- paste0(
    "Semi-mechanistic population pharmacokinetic model of oral 6-mercaptopurine ",
    "(6-MP) metabolism in humans. Three ODEs track 6-MP amount in the gut and ",
    "plasma and the active metabolite 6-thioguanine-nucleotide (6-TGN) ",
    "concentration in red blood cells; 6-MP is converted to 6-TGN by a single ",
    "Michaelis-Menten pathway whose maximum conversion rate reflects the ",
    "patient's relative TPMT enzyme activity. Fit by a Bayesian population ",
    "approach with a 5-parameter prior covariance matrix; the authors' ",
    "sensitivity analysis identifies the conversion rate kcm as the sole ",
    "sensitive, patient-estimable parameter, so inter-individual variability is ",
    "carried on kcm. Time in days."
  )
  reference <- paste(
    "Jayachandran D, LaInez-Aguirre J, Rundell A, Vik T, Hannemann R,",
    "Reklaitis G, Ramkrishna D.",
    "Model-Based Individualized Treatment of Chemotherapeutics:",
    "Bayesian Population Modeling and Dose Optimization.",
    "PLoS One. 2015;10(7):e0133244.",
    "doi:10.1371/journal.pone.0133244.",
    sep = " "
  )
  vignette <- "Jayachandran_2015_mercaptopurine"

  paper_specific_parameters <- c("stoich_central_rbc_tgn")
  units <- list(time = "day", dosing = "pmol", concentration = "pmol/8e8 RBCs")
  dosing <- "depot"

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. Read from the paper's Table 1 glossary (verified = TRUE).
  compartmentData <- list(
    depot = list(
      analyte = "6-mercaptopurine",
      units = "pmol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "6-mercaptopurine",
      units = "pmol",
      specimen = "plasma",
      verified = TRUE
    ),
    rbc_tgn = list(
      analyte = "6-thioguanine nucleotide",
      units = "pmol/8e8 RBCs",
      specimen = "blood cell",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 31L,
    n_studies = 2L,
    age_range = "patients undergoing 6-mercaptopurine therapy (D1, D2 cohorts)",
    disease_state = paste(
      "Acute lymphoblastic leukemia, inflammatory bowel disease, and other",
      "indications treated with 6-mercaptopurine."
    ),
    dose_range = paste(
      "Oral 6-mercaptopurine maintenance dosing; optimized toward a target 6-TGN",
      "concentration of 300 pmol/8e8 RBCs (therapeutic window 235-400)."
    ),
    notes = paste(
      "Prior parameter statistics (Table 2) were estimated by maximum likelihood",
      "from 6-TGN time courses in two literature cohorts: D1 (23 patients, up to",
      "four samples over 8 weeks) and D2 (8 patients over 20 weeks). A third",
      "cohort D3 (102 paired TPMT-activity / 6-TGN measurements) was used only to",
      "set the TPMT-activity-group priors for the first 35 days of treatment and",
      "is not part of the structural PK fit. The published model is a Bayesian",
      "population model; the prior means are the typical values and the prior",
      "variance of kcm (the sole sensitive parameter per the Sobol' sensitivity",
      "analysis, Table 3) is carried here as inter-individual variability."
    )
  )

  ini({
    # 6-MP metabolism model (Jayachandran 2015 Table 2 prior means). All rates
    # per day; 6-MP amounts in pmol; 6-TGN in pmol/8e8 RBCs. Only kcm carries
    # inter-individual variability (Table 3 sensitivity analysis); the remaining
    # parameters are fixed at the population (prior) mean.
    lka <- fixed(log(4.2))
    label("6-MP gut absorption rate (1/day)") # Table 2 kab = 4.2 /day
    lkel <- fixed(log(3.8))
    label("6-MP plasma elimination rate (1/day)") # Table 2 kel = 3.8 /day
    lvmax_central_rbc_tgn <- fixed(log(39.4))
    label("Maximum 6-MP to 6-TGN conversion rate (pmol/day)") # Table 2 kcm = 39.4
    km_tgn <- fixed(15.11)
    label("Michaelis-Menten constant for 6-TGN conversion (pmol)") # Table 2 K = 15.11
    kel_rbc_tgn <- fixed(0.08)
    label("6-TGN elimination rate from RBCs (1/day)") # Table 2 kme = 0.08
    stoich_central_rbc_tgn <- fixed(1)
    label("Stoichiometric coefficient for 6-TGN conversion (unitless)") # 1:1 conversion, not tabulated (see vignette)

    # Inter-individual variability on the conversion rate kcm. Table 2 reports a
    # natural-scale prior variance Var(kcm) = 382 at mean 39.4; converted to the
    # log scale by the log-normal moment relation omega^2 = ln(1 + Var/mean^2) =
    # ln(1 + 382/39.4^2) = 0.22.
    etalvmax_central_rbc_tgn ~ 0.22 # Table 2 'kcm' prior Var = 382 -> log-scale omega^2 = 0.22

    # Additive residual error on the 6-TGN observation. The paper assumes
    # additive, normally distributed measurement error (Eqs 3-4) but reports no
    # numeric sigma, so it is held at zero (see vignette Assumptions and
    # deviations).
    addSd <- fixed(0)
    label("Additive residual error on 6-TGN, sigma not reported (pmol/8e8 cells)")
  })

  model({
    ka <- exp(lka)
    kel <- exp(lkel)
    vmax_central_rbc_tgn <- exp(lvmax_central_rbc_tgn + etalvmax_central_rbc_tgn)

    # 6-MP metabolism (Eq 7). 6-MP is absorbed from the gut into plasma,
    # eliminated by hepatic clearance, and converted intracellularly
    # (Michaelis-Menten) into the active metabolite 6-TGN, which is eliminated
    # from red cells. The TPMT effect (Eqs 8-9, kcm = kcm_max*(1 - e/emax)) is
    # absorbed into the estimated kcm; see vignette.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - vmax_central_rbc_tgn * central / (km_tgn + central)
    d/dt(rbc_tgn) <- stoich_central_rbc_tgn * vmax_central_rbc_tgn * central / (km_tgn + central) - kel_rbc_tgn * rbc_tgn

    # Observed variable: 6-TGN concentration in peripheral red cells (Table 1,
    # xm; the fitted output in Figs 5, 8, 9).
    rbc_tgn ~ add(addSd)
  })
}
