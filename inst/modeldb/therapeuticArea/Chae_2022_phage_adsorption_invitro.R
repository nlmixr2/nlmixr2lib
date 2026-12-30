Chae_2022_phage_adsorption_invitro <- function() {
  description <- paste(
    "In vitro (Pseudomonas aeruginosa 15-4). Mechanistic two-step",
    "reversible-then-irreversible bacteriophage adsorption kinetics ODE model",
    "for phage strains 1304a and 1172 mixed with Pseudomonas aeruginosa at",
    "1.0e8 CFU/mL (Chae 2022, PAGE 30 Abstr 10022, Section 2.2, Eqs. 10-11",
    "and Table 2). Two ODE states track free unadsorbed phage (P) and",
    "reversibly bound phage-bacteria complex (C) over 25 min, with shared",
    "reversible binding rate constant k and irreversible binding rate constant",
    "k'', and phage-specific reversible dissociation rate constant k' (1304a",
    "reference vs 1172 selected via STUDY_PHAGE1172). Initial phage is dosed",
    "as a bolus into P (amt = 1 for normalized unadsorbed fraction, or PFU/mL).",
    "Fitted in Monolix R2021a; IIV and residual error were not reported in the",
    "PAGE abstract or poster (typical-value model with residual error set to 0).",
    sep = " "
  )
  reference <- "Chae D, Cha JS, Kim K, Cho Y, Lee YJ, Chang R, Jang Y, Hyun Y, Lee KH, Yong D. Dynamical modeling of phage therapy using in vitro and in vivo preclinical data. PAGE 30 (2022) Abstr 10022 [www.page-meeting.org/?abstract=10022]."
  vignette <- "Chae_2022_phage_pseudomonas"

  units <- list(
    time = "min",
    dosing = "fraction",
    concentration = "fraction"
  )

  # Linear ODE system in (P, C): dose amt = 1 into P for normalized unadsorbed
  # phage fraction (matching Figure 2 y-axis), or amt = PFU/mL for titer.
  dosing <- c("P")

  covariateData <- list(
    STUDY_PHAGE1172 = list(
      description = "Binary bacteriophage strain indicator (1 = phage 1172; 0 = phage 1304a reference)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (phage 1304a)",
      notes = "Time-fixed per experiment. Selects reversible dissociation rate constant k' = 0.16 /min for phage 1172 vs 1.79 /min for phage 1304a (poster Table 2).",
      source_name = "1172"
    )
  )

  paper_specific_compartments <- c("P", "C")
  paper_specific_parameters <- c(
    "lb0_cfu",
    "lk_bind",
    "lk_diss_1304a",
    "lk_diss_1172",
    "lk_ads_irrev"
  )

  compartmentData <- list(
    P = list(
      analyte = "free (unadsorbed) bacteriophage (strain 1304a or 1172)",
      units = "fraction",
      specimen = "culture medium",
      verified = TRUE
    ),
    C = list(
      analyte = "reversibly bound phage-bacteria complex",
      units = "fraction",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (Pseudomonas aeruginosa strain 15-4)",
    disease_state = "carbapenem-resistant Pseudomonas aeruginosa strain 15-4",
    dose_range = "in vitro adsorption assays with bacterial density 1.0e8 CFU/mL mixed with phage 1304a (MOI = 0.1; 1.0e7 PFU/mL) or phage 1172 (MOI = 0.01; 1.0e6 PFU/mL), 3 replicates per strain over 0-25 min",
    n_studies = 1L,
    notes = paste(
      "Two-step Moldovan et al. (2007) reversible-then-irreversible phage",
      "adsorption model fit in Monolix R2021a to 3 replicate curves per phage",
      "strain (1304a and 1172; poster Section 2.2, Table 2, and Figure 2).",
      "IIV and residual error magnitudes were not reported.",
      sep = " "
    )
  )

  ini({
    # ---- Experimental bacterial density (Poster Section 2.2) ----
    lb0_cfu <- fixed(log(1e8))
    label("Constant bacterial density B0 in adsorption assay (CFU/mL)") # Poster Section 2.2: bacterial density of 1.0 x 10^8 CFU/mL

    # ---- Adsorption rate constants (Poster Table 2) ----
    lk_bind <- log(1.38e-8)
    label("Reversible phage binding rate constant k (mL/(CFU*min))") # Poster Table 2: k = 1.38 x 10^-8 mL/min (SE 0.036e-8, RSE 2.61%)
    lk_diss_1304a <- log(1.79)
    label("Reversible dissociation rate constant k', phage 1304a (1/min)") # Poster Table 2: k' 1304a = 1.79 /min (SE 0.094, RSE 5.27%)
    lk_diss_1172 <- log(0.16)
    label("Reversible dissociation rate constant k', phage 1172 (1/min)") # Poster Table 2: k' 1172 = 0.16 /min (SE 0.016, RSE 10.0%)
    lk_ads_irrev <- log(0.24)
    label("Irreversible phage binding rate constant k'' (1/min)") # Poster Table 2: k'' = 0.24 /min (SE 0.013, RSE 5.46%)

    # ---- Inter-replicate variability ----
    # Not reported in the PAGE 2022 abstract or poster; no eta declarations
    # are included (deterministic typical-value model). See vignette Errata.

    # ---- Residual error ----
    # Not reported in the PAGE 2022 abstract or poster; encoded as 0 (never a
    # class-typical placeholder). See vignette Errata.
    addSd <- fixed(0)
    label("Additive residual SD on unadsorbed phage fraction; not reported in source (fraction)") # Not reported in Chae 2022 PAGE abstract or poster; set to 0
  })

  model({
    # 1. Structural parameters
    b0_cfu <- exp(lb0_cfu)
    k_bind <- exp(lk_bind)
    k_diss <- exp(lk_diss_1304a) * (1 - STUDY_PHAGE1172) +
      exp(lk_diss_1172) * STUDY_PHAGE1172
    k_ads_irrev <- exp(lk_ads_irrev)

    # 2. Initial conditions (initial free phage supplied as a bolus into P)
    P(0) <- 0
    C(0) <- 0

    # 3. ODE system (Poster Eqs. 10-11)
    d/dt(P) <- -k_bind * P * b0_cfu + k_diss * C
    d/dt(C) <- k_bind * P * b0_cfu - (k_diss + k_ads_irrev) * C

    # 4. Observation and residual error
    P_free <- P
    P_free ~ add(addSd)
  })
}
