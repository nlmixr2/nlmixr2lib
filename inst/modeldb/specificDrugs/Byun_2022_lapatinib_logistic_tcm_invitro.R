Byun_2022_lapatinib_logistic_tcm_invitro <- function() {
  description <- paste(
    "In vitro (SK-BR-3 human breast adenocarcinoma 3D spheroids). Logistic",
    "transit-compartment model of lapatinib growth inhibition (Byun 2022",
    "'logistic TCM'): proliferating cells grow logistically towards a",
    "spheroid-volume ceiling, lapatinib moves them at a rate linear in the",
    "medium concentration into a chain of four damaged-cell compartments",
    "(Erlang residence time, rate k1), and the spheroid volume is the sum of",
    "all states. Lapatinib concentration is constant over the 72-h exposure:",
    "dose the nominal concentration (uM) once into the non-eliminated central",
    "(medium) state. Time is in hours and spheroid volume in mm^3. Sibling",
    "model: Byun_2022_lapatinib_coxian_tcm_invitro (Coxian chain, n = 5)."
  )
  reference <- paste(
    "Byun JH, Yoon IS, Lee SY, Cho HJ, Jung IH. Extended transit compartment",
    "model to describe tumor delay using Coxian distribution. Sci Rep.",
    "2022;12:10086. doi:10.1038/s41598-022-13836-4"
  )
  vignette <- "Byun_2022_coxian_transit_tumor_delay"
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
    damaged_cells4 = list(analyte = "damaged spheroid cells y4", units = "mm^3", specimen = "tumor", verified = TRUE)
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
      "Spheroid volume 0.5 x long x short^2 by inverted microscopy at 0, 1, 2,",
      "3, 6, 24, 48 and 72 h, n = 30 spheroids per group. lambda0 and the",
      "ceiling were fitted to control data, then k1 and eta to the 5 and 10 uM",
      "data (MATLAB lsqnonlin)."
    )
  )

  ini({
    # Byun 2022 Results (lapatinib paragraph). Time unit h and eta per uM per
    # h follow from the 0-72 h design and the uM concentrations.
    ltumor_exp_growth <- log(0.12); label("Logistic growth rate constant lambda0 (1/h)") # Results: lambda0 = 0.12 (control fit)
    ltsmax <- log(0.0066); label("Spheroid-volume ceiling of logistic growth umax (mm^3)") # Results: umax = 0.0066 (control fit)
    ldamage_transit <- log(0.1682); label("Damaged-cell transit rate constant k1 (1/h)") # Results: k1 = 0.1682 (5 and 10 uM fit)
    ldrug_slope <- log(0.0035); label("Second-order lapatinib potency eta (1/uM/h)") # Results: eta = 0.0035 (5 and 10 uM fit)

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

    # Constant medium concentration (no elimination; Results: 'Drug
    # concentration does not change as time elapses').
    d/dt(central) <- 0
    Cc <- central

    # kin = lambda0 * (1 - w / umax) * u, w = u + y1 + ... + yn (Results);
    # kout = eta * C * u.
    tumor_vol <- cycling_cells + damaged_cells1 + damaged_cells2 + damaged_cells3 + damaged_cells4
    kill <- drugSlope * Cc * cycling_cells

    cycling_cells(0) <- rbase_tumor
    d/dt(cycling_cells) <- tumorExpGrowth * (1 - tumor_vol / tsmax) * cycling_cells - kill
    d/dt(damaged_cells1) <- kill - damageTransit * damaged_cells1
    d/dt(damaged_cells2) <- damageTransit * (damaged_cells1 - damaged_cells2)
    d/dt(damaged_cells3) <- damageTransit * (damaged_cells2 - damaged_cells3)
    d/dt(damaged_cells4) <- damageTransit * (damaged_cells3 - damaged_cells4)

    tumor_vol ~ add(addSd_tumor_vol)
  })
}
