Bulitta_2010_colistin_URMC2 <- function() {
  description <- "In vitro (Pseudomonas aeruginosa URMC2; S-ADAPT fit). Mechanism-based population pharmacodynamic model for colistin static time-kill experiments against the clinical P. aeruginosa isolate URMC2, the second of two clinical strains used in Bulitta 2010 to externally qualify the structural model developed against PAO1. Identical structure to Bulitta_2010_colistin_PAO1 / _URMC1 -- three pre-existing subpopulations, lag compartment, saturable growth, first-order natural death, receptor-occupancy submodel with Hill-10 mapping to effective colistin, and a signal-molecule compartment producing the inoculum effect. Drug concentration Ccolistin (mg/L) and cation concentration Ccations (umol/L) are external time-varying covariates from the data. Random effects (eta) are NOT included -- URMC2 is reported in the S-ADAPT column of Table 1 without IIV."
  reference <- paste(
    "Bulitta JB, Yang JC, Yohonn L, Ly NS, Brown SV, D'Hondt RE, Jusko WJ, Forrest A, Tsuji BT. (2010).",
    "Attenuation of colistin bactericidal activity by high inoculum of Pseudomonas aeruginosa",
    "characterized by a new mechanism-based population pharmacodynamic model.",
    "Antimicrobial Agents and Chemotherapy 54(5):2051-2062.",
    "doi:10.1128/AAC.00881-09.",
    sep = " "
  )
  vignette <- "Bulitta_2010_colistin"
  units <- list(
    time = "h",
    dosing = "mg/L (colistin in broth)",
    concentration = "log10 CFU/mL (observation); mg/L (drug covariate); umol/L (cation covariate)"
  )

  depends <- c("CONC_COLISTIN_MGL", "CONC_DIVALENT_CATION_UM")
  paper_specific_compartments <- c("bact_slag", "bact_s", "bact_i", "bact_r", "signal")
  paper_specific_parameters <- c(
    "t12_kg_low_s",
    "t12_kg_low_i",
    "t12_kg_low_r",
    "log10_popmax",
    "log10_fr_i",
    "log10_fr_r",
    "log10_fr_sig",
    "log10_ic50_sig",
    "t12_kdeg",
    "kdiss_cation",
    "kdiss_colistin"
  )

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  compartmentData <- list(
    bact_slag = list(
      analyte = "Pseudomonas aeruginosa URMC2",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    bact_s = list(
      analyte = "Pseudomonas aeruginosa URMC2",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    bact_i = list(
      analyte = "Pseudomonas aeruginosa URMC2",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    bact_r = list(
      analyte = "Pseudomonas aeruginosa URMC2",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    signal = list(analyte = "signal molecule", units = NA_character_, specimen = "not applicable", verified = FALSE)
  )

  covariateData <- list(
    CONC_COLISTIN_MGL = list(
      description = "Colistin concentration in growth medium",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Static concentration in supplemented LB broth held constant over the 24 h experiment. URMC2 was studied at 9 colistin concentrations up to 64 mg/L (64x the LB-broth MIC of 1 mg/L). In-vitro experimental input -- not in data-raw/registers/covariates/.",
      source_name = "Ccolistin (Bulitta 2010 Methods, Time-kill experiments)"
    ),
    CONC_DIVALENT_CATION_UM = list(
      description = "Sum of Mg2+ and Ca2+ molar concentration in the growth medium",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Default 1138 umol/L recovers the published LB-broth supplemented condition (0.514 mmol/L Mg2+ + 0.624 mmol/L Ca2+ per Bulitta 2010 Table 1 footnote f).",
      source_name = "Ccations (Bulitta 2010 Methods + Table 1 footnote f)"
    )
  )

  population <- list(
    species = "in vitro (Pseudomonas aeruginosa, URMC2 clinical isolate)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Pseudomonas aeruginosa URMC2 (clinical isolate from the University of Rochester Medical Center; LB-broth MIC 1.0 mg/L, MHB MIC 0.5 mg/L; four-fold more colistin-susceptible than PAO1)",
    system = "Static time-kill experiments at 37 C in supplemented cation-adjusted LB broth (25 mg/L Ca2+, 12.5 mg/L Mg2+); 20 mL cultures in constant shaking water bath",
    medium = "Supplemented LB broth (cation-adjusted)",
    duration = "24 h with sampling at 0, 0.5, 1, 2, 4, 6, 8, and 24 h",
    inoculum_range = "10^6, 10^8, and 10^9 CFU/mL",
    mic_values = c(colistin_LB_broth = "1.0 mg/L", colistin_MHB = "0.5 mg/L"),
    regimens = "9 colistin concentrations up to 64 mg/L (64x MIC in LB broth) at each initial inoculum; antibiotic-free growth controls; viable counts in duplicate.",
    notes = "In-vitro pharmacodynamic study; no human or animal subjects. URMC2 is the second of two clinical P. aeruginosa isolates packaged separately from PAO1 (NONMEM primary fit) and URMC1 (sibling S-ADAPT fit) so users can simulate either clinical strain by name. Random effects are not reported for the URMC strains."
  )

  ini({
    # =============================================================
    # Bacterial growth -- URMC2 / S-ADAPT (Bulitta 2010 Table 1)
    # =============================================================
    t12_kg_low_s <- 17.0
    label("Susceptible-population low-density growth half-life; t1/2(kg,low CFU)_S (min)")  # Bulitta 2010 Table 1, Strain URMC2
    t12_kg_low_i <- 24.8
    label("Intermediate-population low-density growth half-life; t1/2(kg,low CFU)_I (min)")  # Bulitta 2010 Table 1, URMC2
    t12_kg_low_r <- 76.2
    label("Least-susceptible-population low-density growth half-life; t1/2(kg,low CFU)_R (min)")  # Bulitta 2010 Table 1, URMC2

    kd_nat <- fixed(0.3)
    label("First-order natural death rate constant; kd; Meagher 2004 ref 45 (1/h)")  # Bulitta 2010 Table 1 footnote (a)

    thalf_grow_lag <- 0.967
    label("Growth-lag half-life; t1/2(klag); klag = ln(2)/t12_klag (h)")  # Bulitta 2010 Table 1, URMC2

    log10_popmax <- 9.16
    label("log10 maximum population size; POPmax without signal inhibition (log10 CFU/mL)")  # Bulitta 2010 Table 1, URMC2

    # =============================================================
    # Initial inoculum and subpopulation fractions
    # =============================================================
    log10_cfu0 <- 6.17
    label("log10 initial inoculum; default = 10^6-class value for URMC2 (log10 CFU/mL)")  # Bulitta 2010 Table 1, Log10 CFUo,6, URMC2

    log10_fr_i <- -4.93
    label("log10 intermediate-population fraction of initial inoculum; Log10 FrI (unitless)")  # Bulitta 2010 Table 1, URMC2
    log10_fr_r <- -6.18
    label("log10 least-susceptible-population fraction of initial inoculum; Log10 FrR (unitless)")  # Bulitta 2010 Table 1, URMC2

    # =============================================================
    # Signal molecules
    # =============================================================
    log10_fr_sig <- -2.50
    label("log10 initial signal-molecule concentration relative to inoculum; Log10 FrSig (mL/CFU)")  # Bulitta 2010 Table 1, URMC2
    log10_ic50_sig <- 6.07
    label("log10 signal-molecule concentration for 50% maximal inhibition; Log10 IC50 (not stated)")  # Bulitta 2010 Table 1, URMC2
    t12_kdeg <- 3.57
    label("Signal-molecule degradation half-life; t1/2(kdeg) (h)")  # Bulitta 2010 Table 1, URMC2
    imax_rep <- 0.111
    label("Maximal fractional inhibition of bacterial replication by signal molecules (unitless)")  # Bulitta 2010 Table 1, URMC2
    imax_kill <- 0.999
    label("Maximal fractional inhibition of bacterial killing by signal molecules (unitless)")  # Bulitta 2010 Table 1, URMC2

    # =============================================================
    # Receptor occupancy and bacterial killing
    # =============================================================
    ec50_rec <- 0.123
    label("Fraction of receptors not occupied by Mg2+/Ca2+ giving 50% effective colistin (unitless)")  # Bulitta 2010 Table 1, URMC2
    hill_rec <- fixed(10)
    label("Receptor-occupancy Hill coefficient; gamma; per Table 1 footnote e (unitless)")  # Bulitta 2010 Table 1 footnote (e)
    kdiss_cation <- fixed(200)
    label("Receptor dissociation constant for Mg2+/Ca2+; KdCations (umol/L)")  # Bulitta 2010 Methods, Table 1 footnote (g)
    kdiss_colistin <- fixed(0.3)
    label("Receptor dissociation constant for colistin; KdColistin (umol/L)")  # Bulitta 2010 Methods, Table 1 footnote (g)
    mw_colistin <- fixed(1.163)
    label("Mean colistin A+B molar mass; equivalent to 1163 g/mol (mg/umol)")  # Bulitta 2010 Methods, paragraph after Eq. 1

    lkkill_bact_s <- log(10.4)
    label("Susceptible-population second-order killing rate constant; k2S (L/(mg*h))")  # Bulitta 2010 Table 1, URMC2
    lkkill_bact_i <- log(0.522)
    label("Intermediate-population second-order killing rate constant; k2I (L/(mg*h))")  # Bulitta 2010 Table 1, URMC2
    lkkill_bact_r <- log(0.00312)
    label("Least-susceptible-population second-order killing rate constant; k2R (L/(mg*h))")  # Bulitta 2010 Table 1, URMC2

    # =============================================================
    # Residual error
    # =============================================================
    addSd <- 0.478
    label("Additive residual SD on log10 total viable count; SD_CFU (log10 CFU/mL)")  # Bulitta 2010 Table 1 footnote (h), S-ADAPT
  })

  model({
    # ---- exponentiate log-transformed structural parameters ----
    kkill_bact_s <- exp(lkkill_bact_s)
    kkill_bact_i <- exp(lkkill_bact_i)
    kkill_bact_r <- exp(lkkill_bact_r)

    # ---- rate-constant derivations from half-lives ----
    kg_low_s <- log(2) * 60 / t12_kg_low_s
    kg_low_i <- log(2) * 60 / t12_kg_low_i
    kg_low_r <- log(2) * 60 / t12_kg_low_r
    kgrow_lag <- log(2) / thalf_grow_lag
    kdeg <- log(2) / t12_kdeg

    # ---- linear-scale population parameters ----
    popmax   <- 10 ^ log10_popmax
    cfu0     <- 10 ^ log10_cfu0
    fr_i     <- 10 ^ log10_fr_i
    fr_r     <- 10 ^ log10_fr_r
    fr_sig   <- 10 ^ log10_fr_sig
    ic50_sig <- 10 ^ log10_ic50_sig

    # ---- growth-function back-derivation (CFUm and VGmax_X) ----
    cfum    <- popmax * kd_nat / (kg_low_s - kd_nat)
    vgmax_s <- kg_low_s * cfum
    vgmax_i <- kg_low_i * cfum
    vgmax_r <- kg_low_r * cfum

    # ---- total viable bacteria (Eq. 3) ----
    cfu_all <- bact_slag + bact_s + bact_i + bact_r

    # ---- receptor occupancy (Eq. 1) ----
    ccolistin_um <- CONC_COLISTIN_MGL / mw_colistin
    frcations    <- CONC_DIVALENT_CATION_UM / (kdiss_cation + CONC_DIVALENT_CATION_UM + (kdiss_cation / kdiss_colistin) * ccolistin_um)

    # ---- effective colistin concentration at the target site (Eq. 2) ----
    not_occ       <- 1 - frcations
    not_occ_h     <- not_occ ^ hill_rec
    ec50_h        <- ec50_rec ^ hill_rec
    ccolistin_eff <- (not_occ_h / (ec50_h + not_occ_h)) * CONC_COLISTIN_MGL

    # ---- signal-molecule inhibition (Eqs. 4, 5) ----
    inh_factor <- signal / (ic50_sig + signal)
    inh_kill   <- 1 - imax_kill * inh_factor
    inh_rep    <- 1 - imax_rep * inh_factor

    # ---- per-subpopulation growth and killing rates ----
    growth_factor <- 1 / (cfum + cfu_all)
    growth_s <- inh_rep * vgmax_s * growth_factor
    growth_i <- inh_rep * vgmax_i * growth_factor
    growth_r <- inh_rep * vgmax_r * growth_factor

    kill_s <- inh_kill * kkill_bact_s * ccolistin_eff
    kill_i <- inh_kill * kkill_bact_i * ccolistin_eff
    kill_r <- inh_kill * kkill_bact_r * ccolistin_eff

    # ---- ODE system (Eqs. 6-10) ----
    d/dt(bact_slag) <- (-kgrow_lag - kill_s) * bact_slag
    d/dt(bact_s)    <- (growth_s - kd_nat - kill_s) * bact_s + kgrow_lag * bact_slag
    d/dt(bact_i)    <- (growth_i - kd_nat - kill_i) * bact_i
    d/dt(bact_r)    <- (growth_r - kd_nat - kill_r) * bact_r
    d/dt(signal)    <- kdeg * (cfu_all - signal)

    # ---- initial conditions ----
    cfu_i0    <- fr_i * cfu0
    cfu_r0    <- fr_r * cfu0
    cfu_slag0 <- cfu0 - cfu_i0 - cfu_r0

    bact_slag(0) <- cfu_slag0
    bact_s(0)    <- 0
    bact_i(0)    <- cfu_i0
    bact_r(0)    <- cfu_r0
    signal(0)    <- fr_sig * cfu0

    # ---- observation (Eq. 11) ----
    cfu_obs <- cfu_all + 1
    log_cfu      <- log10(cfu_obs)
    log_cfu      ~ add(addSd)
  })
}
