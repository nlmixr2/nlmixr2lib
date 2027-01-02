Ryu_2024_botulinumToxinA_rat <- function() {
  description <- paste(
    "Preclinical (rat). Kinetic-pharmacodynamic (K-PD) indirect-response",
    "model of botulinum neurotoxin type A (BoNT/A, NEWLUX) neuromuscular",
    "blockade in female Sprague-Dawley rats, jointly describing compound",
    "muscle action potential (CMAP, % of baseline) and digit abduction score",
    "(DAS, 0-4 scale) after single intramuscular gastrocnemius doses of",
    "0.4-40 U/kg (80-8000 mU for a 200 g rat) (Ryu 2024). A virtual K-PD",
    "compartment (depot_kpd) empties at first-order rate KDE to generate a",
    "virtual infusion rate (KDE * depot_kpd) that inhibits CMAP production",
    "and stimulates DAS production via parallel Emax indirect-response",
    "states. One of three independent species-specific fits (mouse, rat,",
    "human) reported in Ryu 2024.",
    sep = " "
  )
  reference <- paste(
    "Ryu H-j, Kwak S, Park M, Yun H-y. Model-based interspecies",
    "interpretation of botulinum neurotoxin type A on muscle-contraction",
    "inhibition. Biopharm Drug Dispos. 2024;45(4-6):190-200.",
    "doi:10.1002/bdd.2398.",
    "Parameter estimates from Table 1 (Rats column); structure from",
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
    species = "rat (Sprague-Dawley, female)",
    n_subjects = 30L,
    n_studies = 1L,
    age_range = "6 weeks at dosing",
    weight_median = "0.20 kg (200 g, Figure 7)",
    sex_female_pct = 100,
    disease_state = "healthy (neuromuscular blockade study; baseline CMAP amplitude > 40 mV)",
    dose_range = "0.4, 1.2, 4, 12, and 40 U/kg (80, 240, 800, 2400, and 8000 mU for a 200 g rat) single IM injection into right gastrocnemius",
    notes = paste(
      "Methods 2.1 and Table S1: 5 dose groups of n = 6 female Sprague-Dawley",
      "rats each (all 5 dose levels evaluated for both CMAP and DAS).",
      "Measurements at days 0, 1, 3, 7 and weekly until recovery (up to day",
      "224 for CMAP and day 84 for DAS). Table S3 final OFV = 2225.96.",
      "No covariates were retained in the species-specific NONMEM model.",
      sep = " "
    )
  )

  paper_specific_compartments <- c("cmap", "digit_abduction_score")

  ini({
    # Virtual K-PD compartment (Ryu 2024 Table 1, Rats column; Equation 1).
    lkel <- log(0.0773)
    label("First-order degradation rate constant KDE in the virtual PK compartment (1/day)") # Table 1 Rats 'KDE (day^-1)' = 0.0773 (RSE 4.1%)

    # CMAP indirect-response compartment (Ryu 2024 Table 1, Rats column; Equation 2).
    # Table 1 prints '(mol)' for Emax_CMAP and '(U day^-1)' for EDK50_CMAP;
    # Emax is dimensionless and rodent doses / EDK50 are on the mU / mU/day
    # scale (amt [mU] = dose [U/kg] * BW [g]), confirmed against Figures 3 and 6.
    lemax_cmap <- log(0.94)
    label("Maximal fractional inhibition of CMAP production Emax_CMAP (unitless)") # Table 1 Rats 'Emax_CMAP' = 0.94 (RSE 1.3%)
    ledk50_cmap <- log(6.19)
    label("Virtual infusion rate producing 50% of maximal CMAP inhibition EDK50_CMAP (mU/day)") # Table 1 Rats 'EDK50_CMAP' = 6.19 (RSE 7.9%), mU/day scale
    lkin_cmap <- log(217)
    label("Zero-order CMAP production rate constant Kin_CMAP (%/day)") # Table 1 Rats 'Kin_CMAP' = 217 (RSE 5.4%)
    lrbase_cmap <- log(91.9)
    label("Baseline CMAP amplitude Base_CMAP (%)") # Table 1 Rats 'Base_CMAP' = 91.9 (RSE 1.6%)

    # DAS indirect-response compartment (Ryu 2024 Table 1, Rats column; Equation 3).
    lemax_digit_abduction_score <- log(2870)
    label("Maximal fractional stimulation of DAS production Emax_DAS (unitless)") # Table 1 Rats 'Emax_DAS' = 2870 (RSE 11.8%)
    ledk50_digit_abduction_score <- log(43.3)
    label("Virtual infusion rate producing 50% of maximal DAS stimulation EDK50_DAS (mU/day)") # Table 1 Rats 'EDK50_DAS' = 43.3 (RSE 17.0%), mU/day scale
    lkin_digit_abduction_score <- log(0.00289)
    label("Zero-order DAS production rate constant Kin_DAS (1/day)") # Table 1 Rats 'Kin_DAS' = 0.00289 (RSE 8.9%)
    lkout_digit_abduction_score <- log(2.04)
    label("First-order DAS elimination rate constant Kout_DAS (1/day)") # Table 1 Rats 'Kout_DAS' = 2.04 (RSE 21.8%)

    # Inter-individual variability (Ryu 2024 Table 1, Rats column).
    # Converted from %CV to log-normal variance via omega^2 = log(1 + CV^2).
    etalkel ~ log(1 + 0.124^2) # Table 1 Rats 'KDE' IIV = 12.4% (RSE 31.6%)
    etalrbase_cmap ~ log(1 + 0.076^2) # Table 1 Rats 'Base_CMAP' IIV = 7.6% (RSE 10.9%)

    # Additive residual error SDs (Ryu 2024 Table 1, Rats column).
    addSd_cmap <- 7.73
    label("Additive residual error SD for CMAP (%)") # Table 1 Rats 'Additive error_CMAP' = 7.73 (RSE 7.0%)
    addSd_digit_abduction_score <- 0.489
    label("Additive residual error SD for DAS (unitless)") # Table 1 Rats 'Additive error_DAS' = 0.489 (RSE 5.5%)
  })

  model({
    # Individual parameters
    kel <- exp(lkel + etalkel)

    emax_cmap <- exp(lemax_cmap)
    edk50_cmap <- exp(ledk50_cmap)
    kin_cmap <- exp(lkin_cmap)
    rbase_cmap <- exp(lrbase_cmap + etalrbase_cmap)
    kout_cmap <- kin_cmap / rbase_cmap

    emax_digit_abduction_score <- exp(lemax_digit_abduction_score)
    edk50_digit_abduction_score <- exp(ledk50_digit_abduction_score)
    kin_digit_abduction_score <- exp(lkin_digit_abduction_score)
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
