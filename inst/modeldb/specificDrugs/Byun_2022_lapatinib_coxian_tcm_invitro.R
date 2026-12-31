Byun_2022_lapatinib_coxian_tcm_invitro <- function() {
  description <- paste(
    "In vitro (SK-BR-3 human breast adenocarcinoma 3D spheroids). Coxian",
    "transit-compartment model of lapatinib growth inhibition (Byun 2022",
    "'Coxian TCM' with logistic growth, n = 5 damaged-cell compartments):",
    "proliferating cells grow logistically towards a spheroid-volume ceiling,",
    "lapatinib moves them at a rate linear in the medium concentration into a",
    "chain of five damaged-cell compartments in which a damaged cell passes to",
    "the next compartment with probability ptransit and otherwise dies",
    "directly. Growth, ceiling, transit and potency are fixed from the",
    "four-compartment logistic TCM fit; only ptransit was estimated.",
    "Lapatinib concentration is constant over the 72-h exposure: dose the",
    "nominal concentration (uM) once into the non-eliminated central (medium)",
    "state. Time is in hours and spheroid volume in mm^3. Sibling model:",
    "Byun_2022_lapatinib_logistic_tcm_invitro."
  )
  reference <- paste(
    "Byun JH, Yoon IS, Lee SY, Cho HJ, Jung IH. Extended transit compartment",
    "model to describe tumor delay using Coxian distribution. Sci Rep.",
    "2022;12:10086. doi:10.1038/s41598-022-13836-4"
  )
  vignette <- "Byun_2022_coxian_transit_tumor_delay"
  paper_specific_parameters <- c(
    "ptransit"
  )

  units <- list(time = "h", dosing = "uM (nominal medium concentration)", concentration = "uM")
  dosing <- "central"

  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "lapatinib", units = "uM", specimen = "culture medium", verified = TRUE),
    cycling_cells = list(
      analyte = "proliferating SK-BR-3 spheroid cells u",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells1 = list(analyte = "damaged spheroid cells y1", units = "mm^3", specimen = "tumor", verified = TRUE),
    damaged_cells2 = list(analyte = "damaged spheroid cells y2", units = "mm^3", specimen = "tumor", verified = TRUE),
    damaged_cells3 = list(analyte = "damaged spheroid cells y3", units = "mm^3", specimen = "tumor", verified = TRUE),
    damaged_cells4 = list(analyte = "damaged spheroid cells y4", units = "mm^3", specimen = "tumor", verified = TRUE),
    damaged_cells5 = list(analyte = "damaged spheroid cells y5", units = "mm^3", specimen = "tumor", verified = TRUE)
  )

  population <- list(
    species = "in vitro (SK-BR-3 human breast adenocarcinoma 3D spheroids)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "HER2-positive breast adenocarcinoma cell line grown as 3D spheroids (AggreWell400, 2.4e5 cells per well, 96 h before treatment)",
    dose_range = "lapatinib 0 (control), 5 and 10 uM fitted; 20 uM measured but not fitted",
    cell_line = "SK-BR-3 (Korean Cell Line Bank)",
    culture = "RPMI 1640 with 10% heat-inactivated FBS and 1% penicillin-streptomycin, 37 C",
    notes = paste(
      "Same spheroid data as Byun_2022_lapatinib_logistic_tcm_invitro. All",
      "parameters other than ptransit are the logistic-TCM estimates",
      "(Results: 'In Coxian TCM, all parameters are the same, and p is",
      "estimated by 0.9')."
    )
  )

  ini({
    # Fixed from the logistic TCM fit (Byun 2022 Results, lapatinib
    # paragraph). Time unit h and eta per uM per h follow from the 0-72 h
    # design and the uM concentrations.
    ltumor_exp_growth <- fixed(log(0.12)); label("Logistic growth rate constant lambda0 (1/h)") # Results: lambda0 = 0.12
    ltsmax <- fixed(log(0.0066)); label("Spheroid-volume ceiling of logistic growth umax (mm^3)") # Results: umax = 0.0066
    ldamage_transit <- fixed(log(0.1682)); label("Damaged-cell transit rate constant k1 (1/h)") # Results: k1 = 0.1682
    ldrug_slope <- fixed(log(0.0035)); label("Second-order lapatinib potency eta (1/uM/h)") # Results: eta = 0.0035

    # Coxian continuation probability, the only Coxian-specific estimate.
    ptransit <- 0.9; label("Probability that a damaged cell transits to the next compartment rather than dying, p (fraction)") # Results: p = 0.9

    # Initial spheroid volume is not printed; mean 0-h volume of the 5 and
    # 10 uM groups in Supplementary Information 2 (5.952e-3 and 5.984e-3).
    lrbase_tumor <- fixed(log(0.00597)); label("Spheroid volume at the start of exposure (mm^3)") # Supplementary Information 2: 0-h means

    # Least-squares fit (lsqnonlin); no residual-error model reported.
    addSd_tumor_vol <- fixed(0); label("Additive residual error on spheroid volume; not reported (mm^3)")
  })

  model({
    tumorExpGrowth <- exp(ltumor_exp_growth)
    tsmax <- exp(ltsmax)
    damageTransit <- exp(ldamage_transit)
    drugSlope <- exp(ldrug_slope)
    rbase_tumor <- exp(lrbase_tumor)

    # Constant medium concentration (no elimination).
    d/dt(central) <- 0
    Cc <- central

    # Coxian TCM (Eq. 5) with logistic kin = lambda0 * (1 - w / umax) * u.
    tumor_vol <- cycling_cells + damaged_cells1 + damaged_cells2 + damaged_cells3 +
      damaged_cells4 + damaged_cells5
    kill <- drugSlope * Cc * cycling_cells

    cycling_cells(0) <- rbase_tumor
    d/dt(cycling_cells) <- tumorExpGrowth * (1 - tumor_vol / tsmax) * cycling_cells - kill
    d/dt(damaged_cells1) <- kill - damageTransit * damaged_cells1
    d/dt(damaged_cells2) <- ptransit * damageTransit * damaged_cells1 - damageTransit * damaged_cells2
    d/dt(damaged_cells3) <- ptransit * damageTransit * damaged_cells2 - damageTransit * damaged_cells3
    d/dt(damaged_cells4) <- ptransit * damageTransit * damaged_cells3 - damageTransit * damaged_cells4
    d/dt(damaged_cells5) <- ptransit * damageTransit * damaged_cells4 - damageTransit * damaged_cells5

    tumor_vol ~ add(addSd_tumor_vol)
  })
}
