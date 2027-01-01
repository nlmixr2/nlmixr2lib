Daryaee_2016_PT119 <- function() {
  description <- "In vitro (Staphylococcus aureus RN4220). Mechanistic drug-target-kinetics pharmacodynamic model that couples slow-onset enzyme inhibition of the S. aureus FabI enoyl-ACP reductase (saFabI) to bacterial growth, used to predict the post-antibiotic effect (PAE) of a diphenyl-ether inhibitor from its drug-target residence time. The enzyme-substrate complex fraction es (ES in Scheme 1, normalised to total enzyme) relaxes to es = k4 / (beta * kappa) with kappa = k4 * (1 + (conc * pm_ki) / beta), where conc is the inhibitor concentration at the target (the free media concentration CP_PT119_UM, uM), k4 is the breakdown rate of the enzyme-substrate-inhibitor complex (1/h), beta = 1 + m with m = Km/[S], and pm_ki = pm/Ki combines a permeability factor with the inhibition constant. Only ES sustains growth, so the bacterial count bact (N, CFU/mL) follows dN/dt = (kgrowth - kkillmax * (1 - es)) * N (one-step uncompetitive inhibition; eqn 5 and ESI eqns S1-S14). Deterministic typical-value model: no between-subject variability and no residual error are reported (R-squared only). Default parameters are the in vitro PAE fit for PT119 (Table 2, output column); the other saFabI inhibitors (PT55, PT447, SKTS1) and the in vivo mouse fits (Table 4) are given in the validation vignette as switchable parameter sets."
  reference <- paste(
    "Daryaee F, Chang A, Schiebel J, Lu Y, Zhang Z, Kapilashrami K, Walker",
    "SG, Kisker C, Sotriffer CA, Fisher SL, Tonge PJ. Correlating",
    "drug-target kinetics and in vivo pharmacodynamics: long residence time",
    "inhibitors of the FabI enoyl-ACP reductase. Chem Sci.",
    "2016;7(9):5945-5954. doi:10.1039/c6sc01000h. PMID: 27547299. PMCID:",
    "PMC4988406. Model structure: Methods 'Mechanistic PK/PD model for saFabI",
    "inhibition', eqn 5, and Electronic Supplementary Information eqns",
    "S1-S14 (one-step uncompetitive inhibition). Default parameter estimates:",
    "Table 2, PT119 output column; kinetic inputs k4 and Kappi: Table 1 and",
    "Table 2. The original competitive two-step model this work modifies is",
    "Walkup GK et al., J Am Chem Soc 2015;137:7611-7618 (reference 12).",
    sep = " "
  )
  vignette <- "Daryaee_2016_saFabI"
  paper_specific_parameters <- c("pm_ki", "ratio_km_substrate")
  units <- list(
    time = "h",
    dosing = "none (inhibitor concentration supplied via the CP_PT119_UM covariate, uM)",
    concentration = "uM"
  )

  # es and bact are paper-mechanistic states (Scheme 1 ES complex fraction and
  # the bacterial count N of eqn 5); neither fits a canonical compartment name.
  paper_specific_compartments <- c("es", "bact")

  compartmentData <- list(
    es = list(
      analyte = "saFabI enzyme-substrate complex fraction (ES in Scheme 1, fraction of total enzyme able to sustain growth)",
      units = "(fraction)",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact = list(
      analyte = "Staphylococcus aureus RN4220 viable count (N)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CP_PT119_UM = list(
      description = "Free concentration of the saFabI inhibitor at the target site, supplied per record as the time-varying driver of enzyme engagement. For the in vitro post-antibiotic-effect assay this is the drug concentration in the growth medium during the 1 h exposure (and 0 after washout); for an in vivo application it is the free (unbound) plasma concentration. Enters the model only through [I]/Ki = CP_PT119_UM * pm_ki (eqns S9-S10), so a permeability factor pm relating medium to intracellular concentration is folded into the fitted pm_ki.",
      units = "umol/L",
      type = "continuous",
      source_name = "[I] (eqns S9-S14); the media or free plasma concentration of Methods 'Global fitting of in vitro and in vivo antibacterial activity'",
      reference_category = NULL,
      notes = paste(
        "Set to 0 for drug-free growth controls and after washout, at which kappa = k4 and es relaxes back to its uninhibited value 1/beta.",
        "The in vitro PAE experiments exposed cells for 1 h at 1x to 16x MIC (MIC of PT119 = 2 uM; Table 1) before a 1000-fold dilution; the dilution is a vertical offset on log10 CFU that cancels in the PAE calculation, so it is not modelled as a state reset."
      )
    )
  )

  population <- list(
    species = "in vitro (Staphylococcus aureus RN4220)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Staphylococcus aureus RN4220 (antibiotic-sensitive; post-antibiotic-effect assay). MRSA BAA 1762 was used for the in vivo thigh-infection studies that the in vivo parameter sets (Table 4) describe.",
    system = "Static post-antibiotic-effect (PAE) assay in cation-adjusted Mueller-Hinton broth at 37 C: log-phase cells diluted 100-fold into drug-containing medium, exposed 1 h, diluted 1000-fold into drug-free medium, and regrowth followed by viable counts (Methods 'Post-antibiotic effect').",
    disease_state = "not applicable (in vitro)",
    notes = paste(
      "Default parameters are the in vitro PAE global fit for PT119 (Table 2, output column); fits were obtained by non-linear regression in MATLAB to eqn 5 across 1x-16x MIC exposures (three replicates each).",
      "The inhibitor-specific kinetic inputs come from progress-curve and jump-dilution enzyme assays: residence time tR = 1.78 h (Table 1) gives the seed k4, and the apparent inhibition constant Kappi = 0.089 uM (Table 1).",
      "lambda (kgrowth) was an experimental value and epsilon (kkillmax) was set similar to lambda because the saFabI inhibitors are bacteriostatic; M = Km/[S] was seeded at unity. No between-subject variability or residual error was reported (R-squared 0.95-0.98)."
    )
  )

  ini({
    # ---- Design input ----------------------------------------------------
    # Starting viable count for the simulated window; set by the experiment,
    # not estimated. Default is the ~1e6 CFU/mL present at the start of the
    # 1 h drug exposure (log-phase culture diluted 100-fold; Methods
    # 'Post-antibiotic effect'). The model has no carrying capacity (eqn S14
    # is a pure exponential), so simulate only over the PAE window.
    linoculum <- fixed(log(1e6))
    label("Log starting bacterial count N0; design input (CFU/mL)")

    # Initial enzyme-substrate complex fraction [ES]0 (eqn S14). Default is the
    # uninhibited equilibrium 1/(1+M) = 1/1.45 = 0.690 for the default M below;
    # for a forward exposure+washout simulation leave it at this value and drive
    # engagement with CP_PT119_UM. To reproduce a post-antibiotic-effect
    # regrowth phase directly (eqn S14 with the drug washed out), set es0 to the
    # engaged complex fraction reached at washout. When M is changed, update es0
    # to 1/(1+M) for a drug-free start.
    rbase_enzyme_substrate_complex <- fixed(0.6896552)
    label("Initial ES complex fraction [ES]0; design input (fraction)")

    # ---- Drug-target kinetics (Table 2, PT119 output column) -------------
    # k4 is the breakdown rate of the enzyme-substrate-inhibitor complex
    # (= koff; residence time tR ~ 1/k4). Table reports min^-1; stored in
    # 1/h for consistency with lambda and epsilon (0.016 min^-1 * 60).
    koff <- 0.96
    label("Enzyme-substrate-inhibitor complex breakdown rate k4 (1/h)")           # Table 2 PT119 output k4 = 0.016 min^-1 * 60 = 0.96 1/h; input seed 0.009 min^-1 from tR = 1.78 h
    # The apparent inhibition constant Kappi (Table 2 PT119 output 0.098 uM;
    # Table 1 = 89 nM) enters the model only through the fitted pm/Ki combined
    # parameter below, so it is not a free ini() parameter of its own.
    pm_ki <- 0.041
    label("Permeability-to-affinity ratio pm/Ki (1/uM)")                          # Table 2 PT119 output 'pm/Kappi (uM^-1)' = 0.041
    ratio_km_substrate <- 0.45
    label("Substrate saturation ratio M = Km/[S], giving beta = 1 + M (unitless)") # Table 2 PT119 output 'M(Km/[S])' = 0.45; seeded at 1

    # ---- Bacterial dynamics (Table 2, PT119 output column) --------------
    # Reported in the paper as 'log10 h^-1' but used as natural-base rate
    # constants in eqn S14 ([N] = [N0] * exp(...)); reproduced as printed.
    kgrow <- 1.2
    label("Logarithmic bacterial growth rate lambda (1/h)")                       # Table 2 PT119 output 'lambda (kgrowth)' = 1.2
    kkill <- 2.1
    label("Maximum inhibitor-induced kill rate epsilon (1/h)")                    # Table 2 PT119 output 'epsilon (kkillmax)' = 2.1
  })

  model({
    # ---- Enzyme engagement (Scheme 1; eqns S5, S10) ---------------------
    # beta = 1 + Km/[S]; the inhibitor concentration at the target enters only
    # as [I]/Ki = conc * pm_ki (pm folded into pm_ki).
    beta <- 1 + ratio_km_substrate
    conc <- CP_PT119_UM
    iki <- conc * pm_ki
    # kappa = k4 * (1 + [I]/(beta*Ki)) (eqn S10). At conc = 0, kappa = k4 and
    # es relaxes to 1/beta (the uninhibited equilibrium).
    kappa <- koff * (1 + iki / beta)
    d/dt(es) <- koff / beta - kappa * es

    # ---- Bacterial growth (eqn 5 / S12-S14) ------------------------------
    # Only ES sustains growth; every other enzyme form (1 - es) drives kill.
    d/dt(bact) <- (kgrow - kkill * (1 - es)) * bact

    # ---- Initial conditions ----------------------------------------------
    # es starts at [ES]0 (default = uninhibited 1/beta); bact at the design N0.
    es(0) <- rbase_enzyme_substrate_complex
    bact(0) <- exp(linoculum)

    # ---- Output ----------------------------------------------------------
    # Deterministic model; log10 viable count is the reported readout
    # (Fig 4). No residual error was reported, so none is imposed.
    log_cfu <- log10(bact)
  })
}
