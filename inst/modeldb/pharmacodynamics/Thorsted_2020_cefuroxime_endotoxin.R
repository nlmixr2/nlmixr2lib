Thorsted_2020_cefuroxime_endotoxin <- function() {
  description <- paste(
    "In vitro (Escherichia coli B09-118-22, B049-3036 and ATCC 25922).",
    "Semi-mechanistic time-kill model of cefuroxime against E. coli in",
    "static and dynamic (kinetic-system) in vitro experiments, extended to",
    "the release of lipopolysaccharide (LPS) / endotoxin. Bacteria are",
    "growing drug-susceptible (S), resting (R) or filamentous (F). S is",
    "killed by a sigmoidal Emax function of the cefuroxime concentration",
    "with an MIC-dependent EC50, enters R at a density-dependent rate",
    "switched on by a steep step function of S + R, and enters F at a rate",
    "that is a Gaussian function of the cefuroxime concentration centred on",
    "a multiple of the MIC; F grows (biomass) and is killed like S.",
    "Endotoxin is released in proportion to S growth (instantaneously) and",
    "to drug-induced killing of S and of F (each through one transit",
    "compartment), and is washed out with the drug in the dynamic system.",
    "The pump elimination rate follows a two-class mixture across dynamic",
    "experiments."
  )
  reference <- paste(
    "Thorsted A, Tano E, Kaivonen K, Sjolin J, Friberg LE, Nielsen EI.",
    "(2020). Extension of Pharmacokinetic/Pharmacodynamic Time-Kill Studies",
    "To Include Lipopolysaccharide/Endotoxin Release from Escherichia coli",
    "Exposed to Cefuroxime. Antimicrob Agents Chemother 64(4):e02070-19.",
    "doi:10.1128/AAC.02070-19. Dynamic time-kill data from Goscinski G,",
    "Tano E, Lowdin E, Sjolin J (2007), J Antimicrob Chemother 60:328-333,",
    "doi:10.1093/jac/dkm190. Bacterial model structure and the fixed kdeath",
    "and kdeg from Nielsen EI et al. (2007), Antimicrob Agents Chemother",
    "51:128-136, doi:10.1128/AAC.00604-06."
  )
  vignette <- "Thorsted_2020_cefuroxime_endotoxin"
  units <- list(
    time = "h",
    dosing = "mg/L (cefuroxime added to the medium)",
    concentration = "mg/L (cefuroxime); CFU/mL (bacteria); EU/mL (endotoxin)"
  )

  # The cefuroxime bath concentration is dosed into `central` in mg/L, as in
  # the in vitro precedent Nielsen_2011_cefuroxime.R; no volume term.
  dosing <- c("central")

  # Bacterial states follow Nielsen_2011_cefuroxime.R (bact_sensitive /
  # bact_resting, the S and R of the Nielsen 2007 two-state model) plus the
  # filamentous state F of this paper. The endotoxin states are bookkeeping
  # for the two delayed release routes (Figure 2 'Tr1' and 'Tr2') and the
  # released endotoxin pool (Figure 2 'C_ETX' less the observed baseline).
  paper_specific_compartments <- c(
    "bact_sensitive",
    "bact_resting",
    "bact_filament",
    "endotoxin_transit_kill",
    "endotoxin_transit_filament",
    "endotoxin_released"
  )
  paper_specific_parameters <- c(
    "lec50mic2",
    "lec50mic4",
    "lkfketx",
    "lkgetx",
    "lkketx",
    "lktretx",
    "lratio_conc_filament_mic",
    "lthreshold_resting_transfer",
    "offset"
  )

  compartmentData <- list(
    central = list(
      analyte = "cefuroxime",
      units = "mg/L",
      specimen = "administration site",
      verified = TRUE
    ),
    bact_sensitive = list(
      analyte = "Escherichia coli, growing drug-susceptible state (S)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_resting = list(
      analyte = "Escherichia coli, resting drug-insusceptible state (R)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_filament = list(
      analyte = "Escherichia coli, filamentous state (F)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    endotoxin_transit_kill = list(
      analyte = "endotoxin released from drug-killed susceptible bacteria, in transit (Tr1)",
      units = "EU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    endotoxin_transit_filament = list(
      analyte = "endotoxin released from drug-killed filaments, in transit (Tr2)",
      units = "EU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    endotoxin_released = list(
      analyte = "endotoxin released by the bacteria into the medium",
      units = "EU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    MIC = list(
      description = "Cefuroxime MIC of the E. coli strain in the experiment.",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Selects the EC50 and centres the filament-formation window at",
        "theta_MIC,F x MIC (Eq 8). Studied values: 2 mg/L (static strain",
        "B09-118-22 and dynamic strain B049-3036) and 4 mg/L (dynamic",
        "strain ATCC 25922), with separately estimated EC50s 2.93 and 4.88",
        "mg/L (Table 1). For other MICs the paper scales EC50 in proportion",
        "to the MIC (Figure 5 uses 2, 8 and 32 mg/L) but does not say from",
        "which estimate; the model scales from the MIC-2 estimate below",
        "3 mg/L and from the MIC-4 estimate at or above it, which reproduces",
        "both fitted values exactly."
      ),
      source_name = "MIC"
    ),
    INOC_LOG10CFU = list(
      description = "Starting inoculum of the time-kill experiment.",
      units = "log10 CFU/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sets the initial susceptible state, bact_sensitive(0) =",
        "10^INOC_LOG10CFU; R and F start empty. Observed starting inocula",
        "were about 3e3, 4e5 and 4.5e7 CFU/mL (static) and 2.5e6 CFU/mL",
        "(dynamic) (Results)."
      ),
      source_name = "inoculum"
    ),
    ENDOTOXIN_BL = list(
      description = "Endotoxin concentration observed at baseline (time 0) in the experiment.",
      units = "EU/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Methods 'Modeling of endotoxin release': the predicted endotoxin",
        "concentration is the sum of the baseline observed endotoxin and",
        "the bacterially released endotoxin. The baseline is a constant",
        "additive term and is not washed out by the pump. Figure 1 shows",
        "baselines of roughly 10^0 (static, 10^3 inoculum) to 10^4",
        "(static, 10^7 inoculum) EU/mL."
      ),
      source_name = "baseline endotoxin"
    ),
    STUDY_CEFUROXIME_DYNAMIC = list(
      description = paste(
        "1 = experiment in the dynamic in vitro kinetic system of Goscinski",
        "2007 (pump-driven first-order washout of cefuroxime and endotoxin);",
        "0 = static time-kill experiment (no washout)."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (static experiment)",
      notes = paste(
        "Switches on the elimination rate kel = 0.462 1/h (Table 1, fixed)",
        "for cefuroxime and released endotoxin. In static experiments kel",
        "is zero (Methods: 'kel representing the elimination rate (set to",
        "zero in static experiments)'); cefuroxime still degrades at kdeg in",
        "both systems."
      ),
      source_name = "dynamic vs static design"
    ),
    MIX_FAST_ELIM = list(
      description = paste(
        "Mixture-model class of a dynamic experiment: 1 = atypical, faster",
        "pump elimination (kel x 1.36); 0 = the intended kel."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (typical elimination)",
      notes = paste(
        "Latent class of the NONMEM mixture model; only meaningful when",
        "STUDY_CEFUROXIME_DYNAMIC = 1. Table 1 'Mix' = 0.574 is the fraction with",
        "typical elimination, so for population simulation draw",
        "MIX_FAST_ELIM ~ Bernoulli(1 - 0.574 = 0.426) per dynamic",
        "experiment (Results: '43% of the dynamic experiments')."
      ),
      source_name = "Mix"
    )
  )

  population <- list(
    species = "in vitro (Escherichia coli B09-118-22, B049-3036 and ATCC 25922)",
    n_subjects = 52L,
    n_studies = 2L,
    organism = paste(
      "Static: clinical E. coli B09-118-22 (cefuroxime MIC 2 mg/L).",
      "Dynamic: clinical E. coli B049-3036 (MIC 2 mg/L) and reference",
      "E. coli ATCC 25922 (MIC 4 mg/L)."
    ),
    system = paste(
      "Static time-kill experiments (n = 28) in pyrogen-free glass tubes and",
      "dynamic experiments (n = 24, Goscinski 2007) in a spinner-flask",
      "kinetic system with a 0.45 um filter retaining bacteria and a pump",
      "giving a cefuroxime half-life of 1.5 h."
    ),
    medium = "Brain heart infusion broth",
    temperature = "37 C",
    duration = "24 h (static); 14-18 h, controls 4-6 h (dynamic)",
    starting_inoculum = "Static: about 10^3, 10^5 and 10^7 CFU/mL; dynamic: about 10^6-10^7 CFU/mL",
    dose_range = paste(
      "Static: 0, 0.5, 1, 2, 10 and 50 x MIC constant cefuroxime.",
      "Dynamic: cefuroxime at 0 h and about 12 h to a peak of 60 mg/L",
      "(30 x or 15 x MIC)."
    ),
    limit_of_detection = "10 CFU/mL",
    disease_state = "not applicable (in vitro)",
    notes = paste(
      "382 CFU counts and 168 endotoxin concentrations (static) and 439 CFU",
      "counts and 102 endotoxin concentrations (dynamic). Endotoxin",
      "measured by the kinetic chromogenic Limulus amebocyte lysate assay.",
      "Fitted in NONMEM 7.4.3 (Laplacian, M3 for CFU below the LOD, L2 for",
      "replicate plate counts). n_subjects counts experiments."
    )
  )

  ini({
    # Bacterial dynamics (Table 1)
    lkgrow <- log(1.45); label("Bacterial growth rate kgrowth (1/h)") # Table 1 'kgrowth' 1.45 (RSE 5.1%)
    lkdeath <- fixed(log(0.179)); label("Bacterial natural death rate kdeath (1/h)") # Table 1 'kdeath' 0.179 (fix); fixed from Nielsen 2007
    lbmax <- log(1.42e8); label("Bacterial system capacity Bmax (CFU/mL)") # Table 1 'Bmax' 1.42e8 (RSE 19%)
    lthreshold_resting_transfer <- log(7.01e7); label("Threshold for the S-to-R transition step, TSR (CFU/mL)") # Table 1 'TSR' 7.01e7 (RSE 14%)
    lemax <- log(3.26); label("Maximum antibiotic-induced killing rate Emax (1/h)") # Table 1 'Emax' 3.26 (RSE 3.8%)
    lec50mic2 <- log(2.93); label("Potency EC50 for strains with MIC 2 mg/L (mg/L)") # Table 1 'EC50 MIC=2' 2.93 (RSE 2.7%)
    lec50mic4 <- log(4.88); label("Potency EC50 for strains with MIC 4 mg/L (mg/L)") # Table 1 'EC50 MIC=4' 4.88 (RSE 11%)
    lhill <- log(3.37); label("Sigmoidal Hill coefficient gamma (unitless)") # Table 1 'gamma' 3.37 (RSE 25%)
    lkdeg <- fixed(log(0.026)); label("Cefuroxime degradation rate kdeg, both systems (1/h)") # Table 1 'kdeg' 0.026 (fix)
    lkel <- fixed(log(0.462)); label("Cefuroxime/endotoxin pump elimination rate kel, dynamic system (1/h)") # Table 1 'kel' 0.462 (fix)
    offset <- 1.36; label("Proportional change in kel for atypical elimination (unitless)") # Table 1 'Offset' 1.36 (RSE 4.7%)

    # Endotoxin release (Table 1)
    lkgetx <- log(0.000292); label("Endotoxin units (EU) released per grown susceptible bacterium, kG,ETX (U/CFU)") # Table 1 'kG,ETX' 0.000292 (RSE 11%)
    lkketx <- log(0.00636); label("Endotoxin units (EU) released per drug-killed susceptible bacterium, kK,ETX (U/CFU)") # Table 1 'kK,ETX' 0.00636 (RSE 25%)
    lkfketx <- log(0.295); label("Endotoxin units (EU) released per drug-killed filament, kFK,ETX (U/CFU)") # Table 1 'kFK,ETX' 0.295 (RSE 43%)
    lktretx <- log(0.131); label("Transit rate for delayed endotoxin release, ktr,ETX (1/h)") # Table 1 'ktr,ETX' 0.131 (RSE 27%)
    lratio_conc_filament_mic <- log(5.90); label("Multiple of MIC centring the filament-formation window, theta_MIC,F (unitless)") # Table 1 'theta_MIC,F' 5.90 (RSE 8.2%)

    # Residual error: additive on log10 of predictions (Methods 'Software and
    # model selection'). Table 1 gives variances; SD = sqrt(variance). The CFU
    # fit split its residual into a sample-level unexplained variance (0.409)
    # and an L2 replicate / plate-spread variance (0.0363); a packaged model
    # has one observation per time, so these are combined into one additive SD
    # sqrt(0.409 + 0.0363), as in the sibling Nielsen_2011_cefuroxime.R.
    addSd_log_cfu <- sqrt(0.409 + 0.0363); label("Additive residual SD on the log10 CFU scale, sample + replicate (log10 CFU/mL)") # Table 1 CFU unexplained 0.409 (RSE 12%) + replicate 0.0363 (RSE 16%)
    addSd_log_endotoxin <- sqrt(0.164); label("Additive residual SD on the log10 endotoxin scale (log10 U/mL)") # Table 1 endotoxin unexplained residual variance 0.164 (RSE 13%)
  })
  model({
    # ---- Back-transform --------------------------------------------------
    kgrow <- exp(lkgrow)
    kdeath <- exp(lkdeath)
    bmax <- exp(lbmax)
    threshold_resting_transfer <- exp(lthreshold_resting_transfer)
    emax <- exp(lemax)
    hill <- exp(lhill)
    kdeg <- exp(lkdeg)
    kgetx <- exp(lkgetx)
    kketx <- exp(lkketx)
    kfketx <- exp(lkfketx)
    ktretx <- exp(lktretx)
    ratio_conc_filament_mic <- exp(lratio_conc_filament_mic)

    # EC50 is estimated per MIC group; scale proportionally for other MICs.
    # The MIC-2 estimate reproduces EC50 = 2.93 at MIC 2 and the MIC-4
    # estimate reproduces 4.88 at MIC 4; the split at 3 recovers both.
    if (MIC < 3) {
      ec50 <- exp(lec50mic2) * MIC / 2
    } else {
      ec50 <- exp(lec50mic4) * MIC / 4
    }

    # Pump elimination: zero in static experiments, kel (optionally x Offset
    # for the atypical mixture class) in dynamic experiments.
    kel <- STUDY_CEFUROXIME_DYNAMIC * exp(lkel) * (1 + (offset - 1) * MIX_FAST_ELIM)

    # ---- Cefuroxime in the medium (Eq 2) ---------------------------------
    cab <- central
    d/dt(central) <- -(kdeg + kel) * central

    # ---- Bacterial dynamics ----------------------------------------------
    s_total <- bact_sensitive + bact_resting
    # Step function limiting S->R at low bacterial counts (Eq 1); the power
    # of 10 makes it an on/off switch at TSR.
    srstep <- s_total^10 / (s_total^10 + threshold_resting_transfer^10)
    ksr <- (kgrow - kdeath) / bmax * s_total * srstep
    kill <- emax * cab^hill / (ec50^hill + cab^hill)
    # Filament formation: Gaussian in cefuroxime concentration centred on
    # theta_MIC,F x MIC, SD 1 (Eq 8).
    kfilament <- exp(-(cab - ratio_conc_filament_mic * MIC)^2 / (2 * 1^2))

    # Eq 3, 4, 9: S loses to death, kill, S->R and S->F; R exchanges with S;
    # F grows, is killed and receives from S. kRS = 0 (Nielsen 2007), so no
    # R->S term.
    d/dt(bact_sensitive) <- kgrow * bact_sensitive - kdeath * bact_sensitive -
      kill * bact_sensitive - ksr * bact_sensitive - kfilament * bact_sensitive
    d/dt(bact_resting) <- ksr * bact_sensitive - kdeath * bact_resting
    d/dt(bact_filament) <- kgrow * bact_filament - kdeath * bact_filament -
      kill * bact_filament + kfilament * bact_sensitive

    # ---- Endotoxin release -----------------------------------------------
    # Instantaneous release from growth of S; delayed release (one transit)
    # from drug-killed S and from drug-killed F (Eq 5, 6, 10). The paper's
    # G, K, FK states are folded into one released-endotoxin pool plus the
    # two transit compartments; growth enters endotoxin_released directly.
    d/dt(endotoxin_transit_kill) <- kketx * kill * bact_sensitive - ktretx * endotoxin_transit_kill
    d/dt(endotoxin_transit_filament) <- kfketx * kill * bact_filament - ktretx * endotoxin_transit_filament
    d/dt(endotoxin_released) <- kgetx * kgrow * bact_sensitive +
      ktretx * endotoxin_transit_kill + ktretx * endotoxin_transit_filament -
      kel * endotoxin_released

    # ---- Initial conditions ----------------------------------------------
    bact_sensitive(0) <- 10^INOC_LOG10CFU

    # ---- Observations ----------------------------------------------------
    # The observed count is S + R + F (Methods, after Eq 10: 'the observed
    # bacterial counts (S + R + F)'). The 1e-6 CFU/mL offset only keeps the
    # log10 finite at full kill; it is seven logs below the 10 CFU/mL LOD.
    cfu <- bact_sensitive + bact_resting + bact_filament
    log_cfu <- log10(cfu + 1e-6)
    # Predicted endotoxin is the observed baseline plus released endotoxin.
    endotoxin <- ENDOTOXIN_BL + endotoxin_released
    log_endotoxin <- log10(endotoxin + 1e-6)

    log_cfu ~ add(addSd_log_cfu)
    log_endotoxin ~ add(addSd_log_endotoxin)
  })
}
