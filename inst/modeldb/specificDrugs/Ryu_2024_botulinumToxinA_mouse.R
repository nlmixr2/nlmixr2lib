Ryu_2024_botulinumToxinA_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Kinetic-pharmacodynamic (K-PD) indirect-response",
    "model of botulinum neurotoxin type A (BoNT/A, NEWLUX) neuromuscular",
    "blockade in female ICR mice, jointly describing compound muscle action",
    "potential (CMAP, % of baseline) and digit abduction score (DAS, 0-4",
    "scale) after single intramuscular gastrocnemius doses of 0.4-40 U/kg",
    "(8-800 mU for a 20 g mouse) (Ryu 2024). A virtual K-PD compartment",
    "(depot_kpd) empties at first-order rate KDE to generate a virtual",
    "infusion rate (KDE * depot_kpd) that inhibits CMAP production and",
    "stimulates DAS production via parallel Emax indirect-response states.",
    "One of three independent species-specific fits (mouse, rat, human)",
    "reported in Ryu 2024.",
    sep = " "
  )
  reference <- paste(
    "Ryu H-j, Kwak S, Park M, Yun H-y. Model-based interspecies",
    "interpretation of botulinum neurotoxin type A on muscle-contraction",
    "inhibition. Biopharm Drug Dispos. 2024;45(4-6):190-200.",
    "doi:10.1002/bdd.2398.",
    "Parameter estimates from Table 1 (Mice column); structure from",
    "Figure 1 and Equations 1-3; study design from Table S1.",
    sep = " "
  )
  vignette <- "Ryu_2024_botulinumToxinA"
  units <- list(
    time = "day",
    dosing = "mU",
    concentration = "%",
    outcome = "CMAP (% of baseline) and DAS (0-4 score)"
  )
  dosing <- "depot_kpd"

  covariateData <- list()

  compartmentData <- list(
    depot_kpd = list(
      analyte = "botulinum neurotoxin type A",
      units = "mU",
      specimen = "administration site",
      verified = TRUE
    ),
    cmap = list(
      analyte = "compound muscle action potential",
      units = "%",
      specimen = "not applicable",
      verified = TRUE
    ),
    digit_abduction_score = list(
      analyte = "digit abduction score",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (ICR, female)",
    n_subjects = 25L,
    n_studies = 1L,
    age_range = "6 weeks at dosing",
    weight_median = "0.02 kg (20 g, Figure 7)",
    sex_female_pct = 100,
    disease_state = "healthy (neuromuscular blockade study; baseline CMAP amplitude > 40 mV)",
    dose_range = "0.4, 1.2, 4, 12, and 40 U/kg (8, 24, 80, 240, and 800 mU for a 20 g mouse) single IM injection into right gastrocnemius",
    notes = paste(
      "Methods 2.1 and Table S1: 5 dose groups of n = 5 female ICR mice each",
      "(0.4 U/kg CMAP only; 1.2, 4, and 12 U/kg CMAP + DAS; 40 U/kg DAS",
      "only). Measurements at days 0, 1, 3, 7 and weekly until recovery (up",
      "to day 91 for CMAP and day 63 for DAS). Table S3 final OFV = 3188.97.",
      "No covariates were retained in the species-specific NONMEM model.",
      sep = " "
    )
  )

  paper_specific_compartments <- c("cmap", "digit_abduction_score")

  ini({
    # Virtual K-PD compartment (Ryu 2024 Table 1, Mice column; Equation 1).
    lkel <- log(0.0886)
    label("First-order degradation rate constant KDE in the virtual PK compartment (1/day)") # Table 1 Mice 'KDE (day^-1)' = 0.0886 (RSE 3.8%)

    # CMAP indirect-response compartment (Ryu 2024 Table 1, Mice column; Equation 2).
    # Table 1 prints '(mol)' for Emax_CMAP and '(U day^-1)' for EDK50_CMAP;
    # Emax is dimensionless and rodent doses / EDK50 are on the mU / mU/day
    # scale (amt [mU] = dose [U/kg] * BW [g]), confirmed against Figures 2 and 5.
    lemax_cmap <- log(1.04)
    label("Maximal fractional inhibition of CMAP production Emax_CMAP (unitless)") # Table 1 Mice 'Emax_CMAP' = 1.04 (RSE 1.2%)
    ledk50_cmap <- log(1.07)
    label("Virtual infusion rate producing 50% of maximal CMAP inhibition EDK50_CMAP (mU/day)") # Table 1 Mice 'EDK50_CMAP' = 1.07 (RSE 5.8%), mU/day scale
    lkin_cmap <- log(365)
    label("Zero-order CMAP production rate constant Kin_CMAP (%/day)") # Table 1 Mice 'Kin_CMAP' = 365 (RSE 11.8%)
    lrbase_cmap <- log(98.4)
    label("Baseline CMAP amplitude Base_CMAP (%)") # Table 1 Mice 'Base_CMAP' = 98.4 (RSE 1.0%)

    # DAS indirect-response compartment (Ryu 2024 Table 1, Mice column; Equation 3).
    lemax_digit_abduction_score <- log(3000)
    label("Maximal fractional stimulation of DAS production Emax_DAS (unitless)") # Table 1 Mice 'Emax_DAS' = 3000 (RSE 0.1%)
    ledk50_digit_abduction_score <- log(17.8)
    label("Virtual infusion rate producing 50% of maximal DAS stimulation EDK50_DAS (mU/day)") # Table 1 Mice 'EDK50_DAS' = 17.8 (RSE 20.3%), mU/day scale
    lkin_digit_abduction_score <- log(0.0054)
    label("Zero-order DAS production rate constant Kin_DAS (1/day)") # Table 1 Mice 'Kin_DAS' = 0.0054 (RSE 13.6%)
    lkout_digit_abduction_score <- log(2.76)
    label("First-order DAS elimination rate constant Kout_DAS (1/day)") # Table 1 Mice 'Kout_DAS' = 2.76 (RSE 17.3%)

    # Inter-individual variability (Ryu 2024 Table 1, Mice column).
    # Converted from %CV to log-normal variance via omega^2 = log(1 + CV^2).
    etalrbase_cmap ~ log(1 + 0.085^2) # Table 1 Mice 'Base_CMAP' IIV = 8.5% (RSE 14.9%)
    etalkin_digit_abduction_score ~ log(1 + 0.344^2) # Table 1 Mice 'Kin_DAS' IIV = 34.4% (RSE 14.9%)

    # Additive residual error SDs (Ryu 2024 Table 1, Mice column).
    addSd_cmap <- 7.11
    label("Additive residual error SD for CMAP (%)") # Table 1 Mice 'Additive error_CMAP' = 7.11 (RSE 3.8%)
    addSd_digit_abduction_score <- 0.379
    label("Additive residual error SD for DAS (unitless)") # Table 1 Mice 'Additive error_DAS' = 0.379 (RSE 4.1%)
  })

  model({
    # Individual parameters
    kel <- exp(lkel)

    emax_cmap <- exp(lemax_cmap)
    edk50_cmap <- exp(ledk50_cmap)
    kin_cmap <- exp(lkin_cmap)
    rbase_cmap <- exp(lrbase_cmap + etalrbase_cmap)
    kout_cmap <- kin_cmap / rbase_cmap

    emax_digit_abduction_score <- exp(lemax_digit_abduction_score)
    edk50_digit_abduction_score <- exp(ledk50_digit_abduction_score)
    kin_digit_abduction_score <- exp(lkin_digit_abduction_score + etalkin_digit_abduction_score)
    kout_digit_abduction_score <- exp(lkout_digit_abduction_score)

    # Equation 1: virtual PK compartment (depot_kpd, mU) and virtual infusion rate (mU/day)
    d/dt(depot_kpd) <- -kel * depot_kpd
    ir <- kel * depot_kpd

    # Equation 2: indirect-response inhibition of CMAP production
    cmap(0) <- rbase_cmap
    d/dt(cmap) <- kin_cmap * (1 - emax_cmap * ir / (edk50_cmap + ir)) - kout_cmap * cmap

    # Equation 3: indirect-response stimulation of DAS production
    digit_abduction_score(0) <- kin_digit_abduction_score / kout_digit_abduction_score
    d/dt(digit_abduction_score) <- kin_digit_abduction_score * (
      1 + emax_digit_abduction_score * ir / (edk50_digit_abduction_score + ir)
    ) - kout_digit_abduction_score * digit_abduction_score

    # Observations and additive residual error
    cmap ~ add(addSd_cmap)
    digit_abduction_score ~ add(addSd_digit_abduction_score)
  })
}
