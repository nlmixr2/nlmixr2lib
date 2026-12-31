vanOs_2024_lefamulin_pkpd <- function() {
  description <- paste0(
    "Semi-mechanistic target-site pharmacokinetic/pharmacodynamic model of lefamulin against ",
    "methicillin-resistant Staphylococcus aureus (MRSA). A three-compartment plasma population ",
    "pharmacokinetic model with two additional interstitial-space-fluid (ISF) tissue compartments, ",
    "each with a deep peripheral tissue compartment, describes unbound lefamulin concentrations in ",
    "plasma, subcutaneous adipose and skeletal muscle tissue; it was developed from a microdialysis ",
    "study of twelve healthy volunteers given a single 150 mg 1 h intravenous infusion. The model is ",
    "coupled, for simulation, to an in vitro time-kill pharmacodynamic model (sigmoidal Emax bacterial ",
    "killing with the minimum inhibitory concentration, MIC, entering the EC50 through a power ",
    "function). Three independent bacterial populations grow logistically towards a shared maximum ",
    "density and are killed by the unbound lefamulin concentration in plasma, subcutaneous ISF and ",
    "muscle ISF respectively, so that one solve reproduces the paper's plasma- versus soft-tissue-driven ",
    "bacterial response. Companion models from the same paper: the clinical lefamulin pharmacokinetics ",
    "alone (vanOs_2024_lefamulin_pk) and the in vitro time-kill pharmacodynamic models for lefamulin and ",
    "ceftaroline (vanOs_2024_lefamulin_pd, vanOs_2024_ceftaroline_pd). The ceftaroline clinical ",
    "coupled counterpart is not packaged: its target-site pharmacokinetics are adopted from Helfer et ",
    "al. 2022 (doi:10.1128/aac.00741-22), which is not yet on disk."
  )
  reference <- paste0(
    "van Os W, Pham AD, Eberl S, Minichmayr IK, van Hasselt JGC, Zeitlinger M. Integrative model-based ",
    "comparison of target site-specific antimicrobial effects: a case study with ceftaroline and lefamulin. ",
    "Int J Antimicrob Agents. 2024;63(5):107148. doi:10.1016/j.ijantimicag.2024.107148. ",
    "Lefamulin population pharmacokinetic parameter estimates: Table 1 (estimates are based on unbound ",
    "concentrations). Pharmacodynamic parameter estimates: Table 3, column Lefamulin. The initial ",
    "inoculum for the coupled bacterial-response simulations (10^6 CFU/mL) is Methods section 2.7. ",
    "Structural differential equations for the pharmacokinetic and pharmacodynamic models, and the ",
    "saturable plasma protein binding relationship, are in the Supplementary material (Equations lefamulin ",
    "PK model; Equations in vitro PD model)."
  )
  vignette <- "vanOs_2024_ceftaroline_lefamulin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # The three driven bacterial populations use the registry-wide "^bact_"
  # paper-specific compartment family; the four lefamulin tissue states are
  # paper-mechanistic microdialysis compartments that do not map to a canonical
  # peripheral name.
  paper_specific_compartments <- c(
    "subcutis",
    "subcutis_deep",
    "muscle",
    "muscle_deep",
    "bact_plasma",
    "bact_subcutis",
    "bact_muscle"
  )
  paper_specific_parameters <- c("lqsub_deep", "pbmax", "vsub_deep", "pow_mic_ec50")

  compartmentData <- list(
    central = list(analyte = "lefamulin (unbound)", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "lefamulin (unbound)", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "lefamulin (unbound)", units = "mg", specimen = "plasma", verified = TRUE),
    subcutis = list(
      analyte = "lefamulin (unbound)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    subcutis_deep = list(
      analyte = "lefamulin (unbound)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    muscle = list(
      analyte = "lefamulin (unbound)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    muscle_deep = list(
      analyte = "lefamulin (unbound)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    bact_plasma = list(
      analyte = "MRSA (killed by unbound plasma concentration)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_subcutis = list(
      analyte = "MRSA (killed by unbound subcutaneous ISF concentration)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_muscle = list(
      analyte = "MRSA (killed by unbound muscle ISF concentration)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    MIC = list(
      description = paste0(
        "Minimum inhibitory concentration of lefamulin against the MRSA isolate (broth microdilution). ",
        "Enters the EC50 of the bacterial-kill function through a power function (EC50_eff = EC50 * MIC^gamma). ",
        "The six study isolates had lefamulin MICs of 0.06-0.25 mg/L (Table 2); the MRSA MIC90 is 0.125 mg/L ",
        "(Figure 5). Simulations should stay within the experimentally tested MIC range."
      ),
      units = "mg/L",
      type = "continuous",
      source_name = "MIC"
    )
  )

  population <- list(
    species = "in vitro (MRSA); pharmacokinetics from healthy adults",
    n_subjects = 12L,
    n_studies = 1L,
    disease_state = paste0(
      "The pharmacokinetic layer describes healthy volunteers (12 healthy subjects, single 150 mg 1 h ",
      "intravenous infusion, plasma and subcutaneous/muscle microdialysis over 24 h; 144 plasma and 249 ",
      "interstitial concentrations). The pharmacodynamic layer describes six MRSA isolates (ATCC 33592, ",
      "DSM 23622 and four clinical soft-tissue-infection strains)."
    ),
    strain = paste0(
      "Six MRSA isolates with lefamulin MICs 0.06-0.25 mg/L (Table 2), covering 92% of the lefamulin MIC ",
      "values reported for MRSA by EUCAST."
    ),
    model_system = paste0(
      "In vitro static time-kill experiments in cation-adjusted Mueller-Hinton broth at 37 degrees C, in ",
      "triplicate, inoculated at ~10^6 CFU/mL, with lefamulin at 0.125-8x MIC in two-fold steps plus a growth ",
      "control, sampled at 0, 2, 4, 6, 8, 10 and 24 h. The limit of detection was 50 CFU/mL; observations ",
      "below it were handled with the M3 method."
    ),
    dose_range = "Standard lefamulin dosage used for the target-site simulations: 150 mg every 12 h as a 1 h intravenous infusion.",
    regions = "Austria (Medical University of Vienna)",
    notes = paste0(
      "Estimated in NONMEM 7.4 (FOCE with interaction for the PK model, Laplacian with interaction for the ",
      "PD model), PsN 5.3.0 and Pirana 21.11.1. The lefamulin PK model is parameterised and fitted on ",
      "UNBOUND concentrations: the central compartment holds the unbound amount, the full 150 mg dose enters ",
      "it, and the saturable plasma protein binding relationship (Ct = Cu + PBmax*Cu/(KD+Cu)) is an ",
      "output-only transform used to express total plasma concentration, not part of the disposition ",
      "dynamics. This reading reproduces the unbound plasma peak of ~0.43 mg/L and the subcutaneous and ",
      "muscle ISF peaks of Supplementary Figure S2. The microdialysis relative-recovery parameters ",
      "(RRsub 14.5%, RRmus 21.0%) and the residual-error terms of Table 1 belong to the microdialysis ",
      "observation model and do not enter this forward simulation. No inter-individual variability was ",
      "estimated on the pharmacodynamic parameters; the random effects are the pharmacokinetic ones of ",
      "Table 1. The coupled Monte-Carlo simulations (Methods 2.7) propagated the PK inter-individual ",
      "variability but not the residual variability of either model, and set the bacterial population at ",
      "time zero to 10^6 CFU/mL."
    )
  )

  ini({
    # ---- Lefamulin plasma pharmacokinetics (Table 1; unbound basis) --------
    lcl  <- log(137);  label("Clearance (L/h)")                                    # Table 1: CL 137, %RSE 6.2
    lvc  <- log(75.7); label("Central volume of distribution V1 (L)")              # Table 1: V1 75.7, %RSE 5.2
    lq   <- log(42.9); label("Intercompartmental clearance Q2, central-peripheral1 (L/h)")  # Table 1: Q2 42.9, %RSE 23.3
    lvp  <- log(391);  label("Peripheral1 volume of distribution V2 (L)")          # Table 1: V2 391, %RSE 12.4
    lq2  <- log(218);  label("Intercompartmental clearance Q3, central-peripheral2 (L/h)")  # Table 1: Q3 218, %RSE 6.4
    lvp2 <- log(400);  label("Peripheral2 volume of distribution V3 (L)")          # Table 1: V3 400, %RSE 7.0

    # ---- Saturable plasma protein binding (output transform only) ----------
    pbmax <- fixed(12.7); label("Maximum plasma protein binding capacity PBmax (mg/L)") # Table 1: PBmax 12.7, fixed
    kd    <- fixed(2.07); label("Plasma protein dissociation constant KD (mg/L)")       # Table 1: KD 2.07, fixed

    # ---- Soft-tissue distribution (Table 1) --------------------------------
    lq_subcutis       <- log(2.16); label("Intercompartmental clearance central-subcutaneous ISF Qsub (L/h)")        # Table 1: Qsub 2.16, %RSE 15.6
    v_subcutis_interstitial       <- fixed(2.29); label("Subcutaneous ISF volume Vsub (L)")                                       # Table 1: Vsub 2.29, fixed (physiological)
    lq_muscle       <- log(2.04); label("Intercompartmental clearance central-muscle ISF Qmus (L/h)")              # Table 1: Qmus 2.04, %RSE 20.5
    v_muscle_interstitial       <- fixed(3.91); label("Muscle ISF volume Vmus (L)")                                             # Table 1: Vmus 3.91, fixed (physiological)
    lqsub_deep <- log(0.623); label("Intercompartmental clearance subcutaneous ISF-deep tissue Qsub_p (L/h)") # Table 1: Qsub_p 0.623, %RSE 20.9
    vsub_deep  <- 2.79; label("Deep subcutaneous tissue volume Vsub_p (L)")                                    # Table 1: Vsub_p 2.79, %RSE 22.8
    lq_muscle_deep <- log(0.52); label("Intercompartmental clearance muscle ISF-deep tissue Qmus_p (L/h)")        # Table 1: Qmus_p 0.52, %RSE 41.3
    v_muscle_deep  <- 1.80; label("Deep muscle tissue volume Vmus_p (L)")                                          # Table 1: Vmus_p 1.80, %RSE 30.7

    # ---- In vitro pharmacodynamic model (Table 3, Lefamulin) ---------------
    # Shared bacteria-related parameters (estimated jointly for both drugs of
    # the paper); the same values appear in the in vitro PD model files.
    kgrow        <- 1.01; label("Bacterial growth rate constant kg (1/h)")        # Table 3: kg 1.01, %RSE 2.9
    log10_cfumax <- 8.57; label("Maximum bacterial density Bmax (log10 CFU/mL)")  # Table 3: Bmax 8.57, %RSE 0.4

    emax  <- 1.19;  label("Maximum drug effect rate constant Emax (1/h)")                       # Table 3 (Lefamulin): Emax 1.19, %RSE 2.4
    ec50  <- 0.308; label("Unbound concentration at half-maximal effect at MIC 1 mg/L, EC50 (mg/L)") # Table 3 (Lefamulin): EC50 0.308, %RSE 6.3
    hill  <- 2.66;  label("Hill coefficient in the drug-effect equation (unitless)")            # Table 3 (Lefamulin): h 2.66, %RSE 4.5
    pow_mic_ec50 <- 0.712; label("Power exponent of the MIC-EC50 relationship (unitless)")             # Table 3 (Lefamulin): gamma 0.712, %RSE 3.9

    # The in vitro zero-order drug degradation rate kdeg (Table 3: 0, fixed for
    # lefamulin) is an experimental-tube term and is not carried into this
    # coupled model, where the driving concentration is the PK model output.

    # Coupled-simulation initial inoculum (Methods 2.7): the in vitro fitted
    # initial size was CFUt0 5.87 log10 CFU/mL (Table 3), but the target-site
    # bacterial-response simulations set the population at time zero to 10^6.
    log10_cfu0 <- fixed(6); label("Bacterial population at time zero, coupled simulation (log10 CFU/mL)") # Methods 2.7

    # ---- Pharmacokinetic inter-individual variability (Table 1, CV%) -------
    # omega^2 = log(CV^2 + 1) for the log-normally distributed PK parameters.
    etalcl       ~ 0.045188; label("IIV on CL")                        # Table 1: IIV CL 21.5 %CV, %RSE 20.9
    etalq        ~ 0.350589; label("IIV on Q2")                        # Table 1: IIV Q2 64.8 %CV, %RSE 23.6
    etalvp       ~ 0.102181; label("IIV on V2")                        # Table 1: IIV V2 32.8 %CV, %RSE 31.5
    etalq2       ~ 0.024350; label("IIV on Q3")                        # Table 1: IIV Q3 15.7 %CV, %RSE 31.9
    etalqsub_deep ~ 0.231191; label("IIV on Qsub_p")                   # Table 1: IIV Qsub_p 51.0 %CV, %RSE 24.5
    etalq_muscle_deep ~ 0.440534; label("IIV on Qmus_p")                   # Table 1: IIV Qmus_p 74.4 %CV, %RSE 23.4

    # ---- Residual unexplained variability (Table 3) ------------------------
    # One additive error on the log10 bacterial count was estimated in vitro
    # (RUVadd 0.389); it is applied to each site output, so the three
    # parameters below carry the same single Table 3 value.
    addSd_log_cfu_plasma <- 0.389; label("Additive residual SD on the log10 plasma-driven count (log10 CFU/mL)")   # Table 3 (Lefamulin): RUVadd 0.389, %RSE 2.3
    addSd_log_cfu_subcutis <- 0.389; label("Additive residual SD on the log10 subcutis-driven count (log10 CFU/mL)") # Table 3 (Lefamulin): RUVadd 0.389
    addSd_log_cfu_muscle <- 0.389; label("Additive residual SD on the log10 muscle-driven count (log10 CFU/mL)")   # Table 3 (Lefamulin): RUVadd 0.389
  })

  model({
    eps <- 1e-30

    # ---- Individual pharmacokinetic parameters -----------------------------
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    q  <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    q2 <- exp(lq2 + etalq2)
    vp2 <- exp(lvp2)
    qsub_i <- exp(lq_subcutis)
    qmus_i <- exp(lq_muscle)
    qsub_deep <- exp(lqsub_deep + etalqsub_deep)
    q_muscle_deep <- exp(lq_muscle_deep + etalq_muscle_deep)

    # ---- Three-compartment plasma + two ISF tissues with deep compartments -
    # Supplement, Equations lefamulin PK model. Central/V1 is the unbound
    # plasma concentration; the full dose enters central.
    d/dt(central) <- -(cl + q + q2 + qsub_i + qmus_i) / vc * central +
      q / vp * peripheral1 + q2 / vp2 * peripheral2 +
      qsub_i / v_subcutis_interstitial * subcutis + qmus_i / v_muscle_interstitial * muscle
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    d/dt(peripheral2) <- q2 / vc * central - q2 / vp2 * peripheral2
    d/dt(subcutis) <- qsub_i / vc * central -
      (qsub_i + qsub_deep) / v_subcutis_interstitial * subcutis + qsub_deep / vsub_deep * subcutis_deep
    d/dt(subcutis_deep) <- qsub_deep / v_subcutis_interstitial * subcutis - qsub_deep / vsub_deep * subcutis_deep
    d/dt(muscle) <- qmus_i / vc * central -
      (qmus_i + q_muscle_deep) / v_muscle_interstitial * muscle + q_muscle_deep / v_muscle_deep * muscle_deep
    d/dt(muscle_deep) <- q_muscle_deep / v_muscle_interstitial * muscle - q_muscle_deep / v_muscle_deep * muscle_deep

    # ---- Unbound site concentrations (mg/L) and total plasma output --------
    Cc <- central / vc
    Csub <- subcutis / v_subcutis_interstitial
    Cmus <- muscle / v_muscle_interstitial
    # Total plasma concentration via the saturable binding relationship.
    Ct <- Cc + pbmax * Cc / (kd + Cc)

    # ---- Bacterial kill (sigmoidal Emax; MIC on EC50 by power function) -----
    bmax <- 10^log10_cfumax
    ec_eff <- ec50 * MIC^pow_mic_ec50
    kkill_p <- emax * Cc^hill / (ec_eff^hill + Cc^hill)
    kkill_s <- emax * Csub^hill / (ec_eff^hill + Csub^hill)
    kkill_m <- emax * Cmus^hill / (ec_eff^hill + Cmus^hill)

    # ---- Three independently driven bacterial populations ------------------
    d/dt(bact_plasma)   <- kgrow * (1 - bact_plasma / bmax) * bact_plasma     - kkill_p * bact_plasma
    d/dt(bact_subcutis) <- kgrow * (1 - bact_subcutis / bmax) * bact_subcutis - kkill_s * bact_subcutis
    d/dt(bact_muscle)   <- kgrow * (1 - bact_muscle / bmax) * bact_muscle     - kkill_m * bact_muscle

    bact_plasma(0)   <- 10^log10_cfu0
    bact_subcutis(0) <- 10^log10_cfu0
    bact_muscle(0)   <- 10^log10_cfu0

    # ---- Observations (log10 CFU/mL) ---------------------------------------
    log_cfu_plasma   <- log10(max(bact_plasma, eps))
    log_cfu_subcutis <- log10(max(bact_subcutis, eps))
    log_cfu_muscle   <- log10(max(bact_muscle, eps))

    log_cfu_plasma   ~ add(addSd_log_cfu_plasma)
    log_cfu_subcutis ~ add(addSd_log_cfu_subcutis)
    log_cfu_muscle   ~ add(addSd_log_cfu_muscle)
  })
}
