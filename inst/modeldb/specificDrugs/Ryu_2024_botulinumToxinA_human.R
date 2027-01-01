Ryu_2024_botulinumToxinA_human <- function() {
  description <- paste(
    "Kinetic-pharmacodynamic (K-PD) indirect-response model of botulinum",
    "neurotoxin type A (BoNT/A) neuromuscular blockade in healthy human",
    "volunteers, describing compound muscle action potential (CMAP, % of",
    "baseline) after a single intramuscular dose of 0.04 U/kg (3 U for a",
    "75 kg adult; literature data from Eleopra et al. 1998) (Ryu 2024).",
    "A virtual K-PD compartment (depot_kpd) empties at first-order rate",
    "KDE to generate a virtual infusion rate (KDE * depot_kpd) that",
    "inhibits CMAP production via an Emax indirect-response state. One of",
    "three independent species-specific fits (mouse, rat, human) reported",
    "in Ryu 2024.",
    sep = " "
  )
  reference <- paste(
    "Ryu H-j, Kwak S, Park M, Yun H-y. Model-based interspecies",
    "interpretation of botulinum neurotoxin type A on muscle-contraction",
    "inhibition. Biopharm Drug Dispos. 2024;45(4-6):190-200.",
    "doi:10.1002/bdd.2398.",
    "Parameter estimates from Table 1 (Humans column); structure from",
    "Figure 1 and Equations 1-2; human CMAP dataset from Eleopra et al.",
    "(1998) Neurosci Lett 256(3):135-138, doi:10.1016/s0304-3940(98)00775-7.",
    sep = " "
  )
  vignette <- "Ryu_2024_botulinumToxinA"
  units <- list(
    time = "day",
    dosing = "U",
    concentration = "%",
    outcome = "CMAP (% of baseline)"
  )
  dosing <- "depot_kpd"

  covariateData <- list()

  compartmentData <- list(
    depot_kpd = list(
      analyte = "botulinum neurotoxin type A",
      units = "U",
      specimen = "administration site",
      verified = TRUE
    ),
    cmap = list(
      analyte = "compound muscle action potential",
      units = "%",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 11L,
    n_studies = 1L,
    weight_median = "75 kg (Figure 7; 0.04 U/kg corresponds to 3 U total dose)",
    disease_state = "healthy volunteers (electrophysiological CMAP study from Eleopra et al. 1998)",
    dose_range = "0.04 U/kg (3 U total dose for a 75 kg adult) single IM injection",
    notes = paste(
      "Methods 2.2 and Table S1: n = 11 humans from Eleopra et al. (1998),",
      "with CMAP measured at days 0, 7, 14, 30, 45, 60, and 90 after a",
      "single 0.04 U/kg (3 U) BoNT/A injection; DAS is not applicable in",
      "humans. Table S3 final OFV = 460.39. No covariates were retained in",
      "the human NONMEM model.",
      sep = " "
    )
  )

  paper_specific_compartments <- c("cmap")

  ini({
    # Virtual K-PD compartment (Ryu 2024 Table 1, Humans column; Equation 1).
    lkel <- log(0.00925)
    label("First-order degradation rate constant KDE in the virtual PK compartment (1/day)") # Table 1 Humans 'KDE (day^-1)' = 0.00925 (RSE 28.2%)

    # CMAP indirect-response compartment (Ryu 2024 Table 1, Humans column; Equation 2).
    # Emax_CMAP is explicitly marked '1 FIX' with '-' bootstrap; Base_CMAP is
    # reported as '100 (0.0%)' with non-degenerate bootstrap CI (99.94-100.04)
    # and no FIX flag, so it is encoded as estimated.
    lemax <- fixed(log(1))
    label("Maximal fractional inhibition of CMAP production Emax_CMAP (unitless)") # Table 1 Humans 'Emax_CMAP' = 1 FIX
    ledk50 <- log(0.00938)
    label("Virtual infusion rate producing 50% of maximal CMAP inhibition EDK50_CMAP (U/day)") # Table 1 Humans 'EDK50_CMAP (U day^-1)' = 0.00938 (RSE 27.5%)
    lkin <- log(255)
    label("Zero-order CMAP production rate constant Kin_CMAP (%/day)") # Table 1 Humans 'Kin_CMAP' = 255 (RSE 1.8%)
    lrbase <- log(100)
    label("Baseline CMAP amplitude Base_CMAP (%)") # Table 1 Humans 'Base_CMAP' = 100 (RSE 0.0%, bootstrap 99.98 [99.94-100.04])

    # Inter-individual variability (Ryu 2024 Table 1, Humans column).
    # Converted from %CV to log-normal variance via omega^2 = log(1 + CV^2).
    etalkin ~ log(1 + 0.032^2) # Table 1 Humans 'Kin_CMAP' IIV = 3.2% (RSE 24.9%)

    # Additive residual error SD (Ryu 2024 Table 1, Humans column).
    addSd_cmap <- 12.1
    label("Additive residual error SD for CMAP (%)") # Table 1 Humans 'Additive error_CMAP' = 12.1 (RSE 12.7%)
  })

  model({
    # Individual parameters
    kel <- exp(lkel)
    emax <- exp(lemax)
    edk50 <- exp(ledk50)
    kin <- exp(lkin + etalkin)
    rbase <- exp(lrbase)
    kout <- kin / rbase

    # Equation 1: virtual PK compartment (depot_kpd, U) and virtual infusion rate (U/day)
    d/dt(depot_kpd) <- -kel * depot_kpd
    ir <- kel * depot_kpd

    # Equation 2: indirect-response inhibition of CMAP production
    cmap(0) <- rbase
    d/dt(cmap) <- kin * (1 - emax * ir / (edk50 + ir)) - kout * cmap

    # Observation and additive residual error
    cmap ~ add(addSd_cmap)
  })
}
