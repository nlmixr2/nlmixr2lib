Gombos_2026_doxorubicin_liposomal_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Semi-mechanistic tumour-growth-inhibition model of",
    "pegylated liposomal doxorubicin (PLD) in orthotopic Brca1-/-;p53-/-",
    "triple-negative mammary tumours in female FVB/N mice (Gombos 2026), the",
    "'digital twin' behind the paper's algorithm-assisted therapy design.",
    "Living tumour volume grows exponentially, becomes necrotic at a",
    "constant rate and is killed by the drug through a saturable (Emax)",
    "function of the central drug level; necrotic and killed cells form a",
    "dead-tumour volume that washes out first order. The drug follows a",
    "two-compartment amount model in mg/kg with IV bolus doses into the",
    "central compartment. The observation is total (living + dead) tumour",
    "volume in mm^3; time is in days. The paper fits each mouse by",
    "mixed-effect modelling but prints only three individual parameter sets",
    "(Supplementary Table II) and no population estimates: ini() carries",
    "mouse G2-22, the tumour-triggered control whose whole treatment course",
    "the paper simulates in Figure 3d, with no between-animal variability.",
    sep = " "
  )
  reference <- paste(
    "Gombos B, Lener V, Drexler DA, Czako B, Ferenci T, Kovacs L, Kiss D,",
    "Szabo P, Tovari J, Szakacs G, Furedi A. Algorithm-assisted",
    "individualized therapy design improves survival in a mouse model of",
    "triple-negative breast cancer. NPJ Precis Oncol. 2026;10:84.",
    "doi:10.1038/s41698-025-01245-5. Model equations and parameter values in",
    "Supplementary Material 1 (Eqs. 1-4, Supplementary Tables I-II).",
    sep = " "
  )
  vignette <- "Gombos_2026_doxorubicin_liposomal_mouse"
  units <- list(
    time = "day",
    dosing = "mg/kg",
    concentration = "mm^3 (tumour volume)"
  )
  dosing <- "central"

  compartmentData <- list(
    tumor = list(
      analyte = "living tumour cells (x1)",
      units = "mm^3",
      specimen = "not applicable",
      verified = TRUE
    ),
    damaged_cells1 = list(
      analyte = "dead (necrotic and drug-killed) tumour cells (x2)",
      units = "mm^3",
      specimen = "not applicable",
      verified = TRUE
    ),
    central = list(
      analyte = "doxorubicin (pegylated liposomal formulation)",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "doxorubicin (pegylated liposomal formulation)",
      units = "mg/kg",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse (FVB/N, orthotopic Brca1-/-;p53-/- mammary tumour)",
    n_subjects = 49L,
    n_studies = 2L,
    sex_female_pct = 100,
    weight_range = "approximately 20-30 g (body-mass panels of Figures 2-3 and Supplementary Figures 1-4)",
    disease_state = paste(
      "Triple-negative breast cancer model: tumour pieces from",
      "Brca1-/-;p53-/- FVB/N mammary tumours transplanted orthotopically into",
      "the mammary fat pad of wild-type female FVB/N mice."
    ),
    dose_range = paste(
      "PLD (Caelyx) by tail-vein IV injection. Standard therapy: a single",
      "0.5, 1, 4 or 6 mg/kg dose (pilot) or 4 or 6 mg/kg (main study) when",
      "the tumour reached about 200 mm^3; then individualised schedules",
      "(PDPK or MPC algorithms) or 6 mg/kg repeated at each relapse",
      "(tumour-triggered control)."
    ),
    regions = "Hungary (National Institute of Oncology, Budapest)",
    notes = paste(
      "Main study 49 tumour-engrafted mice (7 tumour-triggered controls; 20",
      "at 6 mg/kg and 22 at 4 mg/kg standard therapy, each split into PDPK",
      "and MPC arms; Figure 3b); pilot study 46 mice (Methods, 'Animal",
      "experiments'). PK identified from healthy non-tumour-bearing FVB/N",
      "mice given 0.6 or 6 mg/kg (3 mice per dose, serum doxorubicin by",
      "LC-MS/MS at 5, 30, 60, 1440 and 7200 min; Figure 3c). Tumour volume",
      "by calipers three times a week. Parameters identified per mouse by",
      "mixed-effect modelling from the measurements up to the start of",
      "individualised therapy (Methods, 'Testing redefined AATD protocols')."
    )
  )

  ini({
    # Mouse G2-22 (tumour-triggered MTD control), Supplementary Table II.
    # Rate parameters are in 1/day; drug levels are amounts per body weight.
    lkgrow <- log(0.2687)
    label("Tumour growth rate a (1/day)") # Suppl. Table II, G2-22: a = 0.2687 1/day
    lemax <- log(2.7602)
    label("Maximal drug killing rate b (1/day)") # Suppl. Table II, G2-22: b = 2.7602 1/day (Suppl. Table I gives 1/day; the Suppl. Material 1 text says kg/(mg*day), see vignette)
    lkdeath <- log(0.0001)
    label("Necrotic rate of living tumour n (1/day)") # Suppl. Table II, G2-22: n = 0.0001 1/day
    lkout_damaged_cells1 <- log(0.0559)
    label("Washout rate of dead tumour cells w (1/day)") # Suppl. Table II, G2-22: w = 0.0559 1/day
    led50 <- log(0.6405)
    label("Central drug level giving half-maximal killing ED50 (mg/kg)") # Suppl. Table II, G2-22: ED50 = 0.6405 mg/kg
    lkel <- log(0.6818)
    label("Elimination rate constant of the drug c (1/day)") # Suppl. Table II, G2-22: c = 0.6818 1/day ('clearance of the drug', Suppl. Table I)
    lk12 <- log(44.3349)
    label("Central-to-peripheral rate constant k1 (1/day)") # Suppl. Table II, G2-22: k1 = 44.3349 1/day
    lk21 <- log(44.3659)
    label("Peripheral-to-central rate constant k2 (1/day)") # Suppl. Table II, G2-22: k2 = 44.3659 1/day
    lrbase <- log(67.3450)
    label("Initial living tumour volume x1(0) (mm^3)") # Suppl. Table II, G2-22: x1(0) = 67.3450 mm^3; the only estimated initial condition (Suppl. Material 1)
  })
  model({
    kgrow <- exp(lkgrow)
    emax <- exp(lemax)
    kdeath <- exp(lkdeath)
    kout_damaged_cells1 <- exp(lkout_damaged_cells1)
    ed50 <- exp(led50)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    rbase <- exp(lrbase)

    # Saturable drug kill of living tumour (Suppl. Material 1, Eqs. 1-2).
    kill <- emax * central / (ed50 + central)

    # x2(0), x3(0) and x4(0) are zero (Suppl. Material 1); only x1(0) is set.
    tumor(0) <- rbase
    d/dt(tumor) <- (kgrow - kdeath) * tumor - kill * tumor
    d/dt(damaged_cells1) <- kdeath * tumor + kill * tumor - kout_damaged_cells1 * damaged_cells1
    # Eq. 3 also carries a drug-consumption term -bk * x1 * x3 / (ED50 + x3);
    # the paper fixes bk = 0 for every mouse, so the term is omitted.
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Measured output y = x1 + x2 (Suppl. Material 1).
    tumor_vol <- tumor + damaged_cells1
  })
}
