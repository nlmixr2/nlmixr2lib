vanOs_2024_lefamulin_pk <- function() {
  description <- paste0(
    "Target-site population pharmacokinetic model of lefamulin in plasma and soft tissue. A ",
    "three-compartment plasma model with two additional interstitial-space-fluid (ISF) tissue ",
    "compartments (subcutaneous adipose and skeletal muscle), each with a deep peripheral tissue ",
    "compartment, describes unbound lefamulin concentrations; it was developed from a microdialysis ",
    "study of twelve healthy volunteers given a single 150 mg 1 h intravenous infusion, with plasma ",
    "and subcutaneous/muscle microdialysis over 24 h. The model is parameterised and fitted on unbound ",
    "concentrations: the central compartment holds the unbound amount, the full dose enters it, and a ",
    "saturable plasma protein binding relationship expresses total plasma concentration as an output. ",
    "Companion models from the same paper: the coupled target-site pharmacokinetic/pharmacodynamic ",
    "model (vanOs_2024_lefamulin_pkpd) and the in vitro time-kill pharmacodynamic models ",
    "(vanOs_2024_lefamulin_pd, vanOs_2024_ceftaroline_pd)."
  )
  reference <- paste0(
    "van Os W, Pham AD, Eberl S, Minichmayr IK, van Hasselt JGC, Zeitlinger M. Integrative model-based ",
    "comparison of target site-specific antimicrobial effects: a case study with ceftaroline and lefamulin. ",
    "Int J Antimicrob Agents. 2024;63(5):107148. doi:10.1016/j.ijantimicag.2024.107148. ",
    "Population pharmacokinetic parameter estimates: Table 1 (estimates are based on unbound ",
    "concentrations). Structural differential equations and the saturable plasma protein binding ",
    "relationship are in the Supplementary material (Equations lefamulin PK model). The fixed protein ",
    "binding constants PBmax 12.7 mg/L and KD 2.07 mg/L are carried from Rubino CM et al., Antimicrob ",
    "Agents Chemother. 2015;59(1):282-288, doi:10.1128/aac.02033-13."
  )
  vignette <- "vanOs_2024_ceftaroline_lefamulin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # The four lefamulin tissue states are paper-mechanistic microdialysis
  # compartments that do not map to a canonical peripheral name.
  paper_specific_compartments <- c(
    "subcutis",
    "subcutis_deep",
    "muscle",
    "muscle_deep"
  )
  paper_specific_parameters <- c("lqsub_deep", "pbmax", "vsub_deep")

  compartmentData <- list(
    central = list(analyte = "lefamulin (unbound)", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "lefamulin (unbound)", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "lefamulin (unbound)", units = "mg", specimen = "plasma", verified = TRUE),
    subcutis = list(analyte = "lefamulin (unbound)", units = "mg", specimen = "tissue", verified = TRUE),
    subcutis_deep = list(analyte = "lefamulin (unbound)", units = "mg", specimen = "tissue", verified = TRUE),
    muscle = list(analyte = "lefamulin (unbound)", units = "mg", specimen = "tissue", verified = TRUE),
    muscle_deep = list(analyte = "lefamulin (unbound)", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 12L,
    n_studies = 1L,
    disease_state = paste0(
      "Healthy volunteers (12 healthy subjects, single 150 mg 1 h intravenous infusion, plasma and ",
      "subcutaneous/muscle microdialysis over 24 h; 144 plasma and 249 interstitial concentrations)."
    ),
    dose_range = "Single 150 mg lefamulin as a 1 h intravenous infusion.",
    regions = "Austria (Medical University of Vienna)",
    notes = paste0(
      "Estimated in NONMEM 7.4 (FOCE with interaction), PsN 5.3.0 and Pirana 21.11.1. The model is ",
      "parameterised on UNBOUND concentrations: the central compartment holds the unbound amount, the ",
      "full 150 mg dose enters it, and the saturable binding relationship ",
      "(Ct = Cu + PBmax*Cu/(KD+Cu)) is an output-only transform for total plasma concentration. This ",
      "reading reproduces the unbound plasma peak of ~0.43 mg/L and the subcutaneous and muscle ISF ",
      "peaks of Supplementary Figure S2. The microdialysis relative-recovery parameters (RRsub 14.5%, ",
      "RRmus 21.0%) belong to the microdialysis observation model and do not enter this forward model. ",
      "The proportional residual error applied here to the plasma, subcutaneous-ISF and muscle-ISF ",
      "outputs uses the plasma and microdialysate RUV of Table 1 (9.26%, 19.9%, 22.5%); the separate ",
      "retrodialysate RUV terms describe the recovery-calibration observations and are omitted."
    )
  )

  ini({
    # ---- Plasma pharmacokinetics (Table 1; unbound basis) ------------------
    lcl <- log(137); label("Clearance (L/h)")                                     # Table 1: CL 137, %RSE 6.2
    lvc <- log(75.7); label("Central volume of distribution V1 (L)")              # Table 1: V1 75.7, %RSE 5.2
    lq <- log(42.9); label("Intercompartmental clearance Q2, central-peripheral1 (L/h)") # Table 1: Q2 42.9, %RSE 23.3
    lvp <- log(391); label("Peripheral1 volume of distribution V2 (L)")           # Table 1: V2 391, %RSE 12.4
    lq2 <- log(218); label("Intercompartmental clearance Q3, central-peripheral2 (L/h)") # Table 1: Q3 218, %RSE 6.4
    lvp2 <- log(400); label("Peripheral2 volume of distribution V3 (L)")          # Table 1: V3 400, %RSE 7.0

    # ---- Saturable plasma protein binding (output transform only) ----------
    pbmax <- fixed(12.7); label("Maximum plasma protein binding capacity PBmax (mg/L)") # Table 1: PBmax 12.7, fixed
    kd <- fixed(2.07); label("Plasma protein dissociation constant KD (mg/L)")          # Table 1: KD 2.07, fixed

    # ---- Soft-tissue distribution (Table 1) --------------------------------
    lq_subcutis <- log(2.16); label("Intercompartmental clearance central-subcutaneous ISF Qsub (L/h)")        # Table 1: Qsub 2.16, %RSE 15.6
    v_subcutis_interstitial <- fixed(2.29); label("Subcutaneous ISF volume Vsub (L)")                                        # Table 1: Vsub 2.29, fixed (physiological)
    lq_muscle <- log(2.04); label("Intercompartmental clearance central-muscle ISF Qmus (L/h)")              # Table 1: Qmus 2.04, %RSE 20.5
    v_muscle_interstitial <- fixed(3.91); label("Muscle ISF volume Vmus (L)")                                              # Table 1: Vmus 3.91, fixed (physiological)
    lqsub_deep <- log(0.623); label("Intercompartmental clearance subcutaneous ISF-deep tissue Qsub_p (L/h)") # Table 1: Qsub_p 0.623, %RSE 20.9
    vsub_deep <- 2.79; label("Deep subcutaneous tissue volume Vsub_p (L)")                                 # Table 1: Vsub_p 2.79, %RSE 22.8
    lq_muscle_deep <- log(0.52); label("Intercompartmental clearance muscle ISF-deep tissue Qmus_p (L/h)")   # Table 1: Qmus_p 0.52, %RSE 41.3
    v_muscle_deep <- 1.80; label("Deep muscle tissue volume Vmus_p (L)")                                       # Table 1: Vmus_p 1.80, %RSE 30.7

    # ---- Inter-individual variability (Table 1, CV%) -----------------------
    # omega^2 = log(CV^2 + 1) for the log-normally distributed PK parameters.
    etalcl ~ 0.045188; label("IIV on CL")                   # Table 1: IIV CL 21.5 %CV, %RSE 20.9
    etalq ~ 0.350589; label("IIV on Q2")                    # Table 1: IIV Q2 64.8 %CV, %RSE 23.6
    etalvp ~ 0.102181; label("IIV on V2")                   # Table 1: IIV V2 32.8 %CV, %RSE 31.5
    etalq2 ~ 0.024350; label("IIV on Q3")                   # Table 1: IIV Q3 15.7 %CV, %RSE 31.9
    etalqsub_deep ~ 0.231191; label("IIV on Qsub_p")        # Table 1: IIV Qsub_p 51.0 %CV, %RSE 24.5
    etalq_muscle_deep ~ 0.440534; label("IIV on Qmus_p")        # Table 1: IIV Qmus_p 74.4 %CV, %RSE 23.4

    # ---- Residual unexplained variability (Table 1) ------------------------
    propSd <- 0.0926; label("Proportional residual error on unbound plasma concentration (fraction)")      # Table 1: RUVplasma 9.26%, %RSE 7.6
    propSd_Csub <- 0.199; label("Proportional residual error on subcutaneous-ISF concentration (fraction)") # Table 1: RUV microdialysate s.c. 19.9%, %RSE 7.5
    propSd_Cmus <- 0.225; label("Proportional residual error on muscle-ISF concentration (fraction)")       # Table 1: RUV microdialysate muscle 22.5%, %RSE 7.3
  })

  model({
    # ---- Individual pharmacokinetic parameters -----------------------------
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    q <- exp(lq + etalq)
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
    Ct <- Cc + pbmax * Cc / (kd + Cc)

    Cc ~ prop(propSd)
    Csub ~ prop(propSd_Csub)
    Cmus ~ prop(propSd_Cmus)
  })
}
