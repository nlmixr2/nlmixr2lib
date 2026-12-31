Yau_2023_diazepam_human_pbpk <- function() {
  description <- paste(
    "PBPK (simplified whole-body, 14 compartments). Human-scaled",
    "projection. Diazepam disposition in human predicted by carrying the",
    "four tissue Kpu scaling factors estimated in rat (Yau 2023 Model 3D)",
    "across species and re-evaluating the Rodgers and Rowland weak-base",
    "equation with human tissue composition, human fu_p and human",
    "blood:plasma ratio, that is Kp_human = KpuRR_human * SF_rat * fu_p",
    "(paper Equation 2). Human blood flows and tissue volumes are the",
    "70 kg reference values of Table S6. This is the middle-out",
    "prediction the paper reports: it recovered a human Vss,b of 97 L",
    "against an observed 152 L, a 1.5-fold error, versus 3.7-fold for the",
    "traditional bottom-up whole-body PBPK approach. Scalars and",
    "clearance are all fixed, so the model is a typical-value forward",
    "simulation with no between-subject variability; total blood",
    "clearance is the observed human value of 3.71 L/h reported by the",
    "companion paper.",
    sep = " "
  )
  reference <- paste(
    "Yau E, Gertz M, Ogungbenro K, Aarons L, Olivares-Morales A.",
    "A 'middle-out approach' for the prediction of human drug",
    "disposition from preclinical data using simplified",
    "physiologically based pharmacokinetic (PBPK) models. CPT",
    "Pharmacometrics Syst Pharmacol. 2023;12(3):346-359.",
    "doi:10.1002/psp4.12915.",
    "Model structure, the Rodgers and Rowland Kpu implementation and",
    "the Vss,b equation are defined in the companion paper cited",
    "throughout as reference 20: Yau E, Olivares-Morales A,",
    "Ogungbenro K, Aarons L, Gertz M. Investigation of simplified",
    "physiologically-based pharmacokinetic models in rat and human.",
    "CPT Pharmacometrics Syst Pharmacol. 2023;12(3):333-345.",
    "doi:10.1002/psp4.12911.",
    sep = " "
  )
  vignette <- "Yau_2023_middle_out_pbpk_translation"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. `central` lumps arterial blood, venous blood and lung
  # (paper Discussion: "the lumped central compartment (blood and lungs) as
  # the initial dilution space"), and the model reads it as a blood
  # concentration via c_blood <- central / v_conv, so its specimen is whole
  # blood, not plasma; Cc <- c_blood / bp converts to the observed plasma
  # concentration. The 13 remaining states are the perfusion-limited tissues
  # of Table 1. verified = TRUE: identities read off the paper's Table 1
  # tissue groupings and the model's own equations.
  compartmentData <- list(
    central = list(analyte = "diazepam", units = "mg", specimen = "whole blood", verified = TRUE),
    adipose = list(analyte = "diazepam", units = "mg", specimen = "tissue", verified = TRUE),
    bone = list(analyte = "diazepam", units = "mg", specimen = "tissue", verified = TRUE),
    brain = list(analyte = "diazepam", units = "mg", specimen = "tissue", verified = TRUE),
    gut = list(analyte = "diazepam", units = "mg", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "diazepam", units = "mg", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "diazepam", units = "mg", specimen = "tissue", verified = TRUE),
    muscle = list(analyte = "diazepam", units = "mg", specimen = "tissue", verified = TRUE),
    other = list(analyte = "diazepam", units = "mg", specimen = "tissue", verified = TRUE),
    pancreas = list(analyte = "diazepam", units = "mg", specimen = "tissue", verified = TRUE),
    skin = list(analyte = "diazepam", units = "mg", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "diazepam", units = "mg", specimen = "tissue", verified = TRUE),
    stomach = list(analyte = "diazepam", units = "mg", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "diazepam", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 7L,
    age_range = "adults; young and elderly subjects in two studies",
    weight_range = "70 kg reference man for the physiology (Table S6)",
    sex_female_pct = NA_real_,
    disease_state = "healthy volunteers",
    dose_range = "0.1 to 0.15 mg/kg or 10 mg intravenous, bolus to 2 min infusion (Table S2)",
    regions = NA_character_,
    notes = paste(
      "No human data were fitted for this model: the tissue Kpu scalars",
      "were estimated on rat data and extrapolated. The seven human",
      "intravenous studies of Table S2 provided the observed Vss,b of",
      "152 L used as the prediction target, and the paper simulated a",
      "16.1 h infusion of 10 mg to compare kinetic phases against a",
      "reference empirical compartmental model."
    )
  )

  paper_specific_parameters <- c(
    "lsf_kpu_bone_brain_muscle_pancreas_other",
    "lsf_kpu_kidney_spleen_liver",
    "lsf_kpu_skin_lung_gut_stomach_heart",
    "lsf_kpu_adipose"
  )

  ini({
    # Total blood clearance, fixed to the observed value so that all
    # investigated distribution models were compared on an equal
    # footing (paper Methods: "the CL was fixed to the observed CL
    # value").
    lcl <- fixed(log(3.71)); label("Total blood clearance CL (L/h)")
    # ^ companion paper (doi:10.1002/psp4.12911) Results: "A clearance value of 3.71 L/h ... estimated in humans" (empirical reference model, i.e. the OBSERVED human CL this method fixes to); also Table 2 CLb for the 3-scalar fit

    # Tissue Kpu scaling factors -- Model 3D (four scalars,
    # k-means clustering). Estimated on the log scale in NONMEM.
    lsf_kpu_bone_brain_muscle_pancreas_other <- fixed(log(3.2)); label("Kpu scalar group 1; bone, brain, muscle, pancreas, rest of body (unitless)")
    # ^ Yau 2023 Table 2 Model 3D, estimated in rat and carried across species
    lsf_kpu_kidney_spleen_liver <- fixed(log(23.5)); label("Kpu scalar group 2; kidney, spleen, liver (unitless)")
    # ^ Yau 2023 Table 2 Model 3D, estimated in rat and carried across species
    lsf_kpu_skin_lung_gut_stomach_heart <- fixed(log(2.02)); label("Kpu scalar group 3; skin, lung, gut, stomach, heart (unitless)")
    # ^ Yau 2023 Table 2 Model 3D, estimated in rat and carried across species
    lsf_kpu_adipose <- fixed(log(0.265)); label("Kpu scalar group 4; adipose (unitless)")
    # ^ Yau 2023 Table 2 Model 3D, estimated in rat and carried across species

    propSd <- fixed(0.1); label("Proportional residual error (fraction)")
    # ^ not estimated for the human projection; placeholder, see vignette
  })

  model({
    # ===== Drug physicochemistry (Yau 2023 Table S1) =====
    logp <- 2.82   # octanol-water partition coefficient
    pka  <- 3.4   # acid dissociation constant (basic pKa < 7)
    fu_plasma  <- 0.009   # fraction unbound in plasma, human
    bp   <- 0.559   # blood:plasma ratio, human
    fe   <- 0.0005   # fraction excreted unchanged in urine, human
    fu_blood  <- fu_plasma / bp   # fraction unbound in blood

    cl <- exp(lcl)

    # ===== 70 kg reference man physiology =====
    # Source: companion paper Table S1 (three decimal places; the lead
    # paper's Table S6 prints the same reference man to two, and its human
    # liver entry 1.11 is a transcription duplicate of the kidney 1.109).
    # Blood flows tabulated in L/min; converted to L/h (x 60).
    q_co       <- 5.839 * 60   # cardiac output = arterial = venous = lung flow
    q_adipose   <- 0.292 * 60
    q_bone      <- 0.292 * 60
    q_brain     <- 0.701 * 60
    q_gut       <- 0.526 * 60
    q_heart     <- 0.234 * 60
    q_kidney    <- 1.109 * 60
    q_muscle    <- 0.993 * 60
    q_other     <- 0.73 * 60
    q_pancreas  <- 0.058 * 60
    q_skin      <- 0.292 * 60
    q_spleen    <- 0.175 * 60
    q_stomach   <- 0.058 * 60

    # Tissue volumes tabulated in L.
    v_adipose   <- 15.619
    v_arterial  <- 1.329
    v_bone      <- 5.21
    v_brain     <- 1.346
    v_gut       <- 1.01
    v_heart     <- 0.316
    v_kidney    <- 0.296
    v_liver     <- 1.666
    v_lung      <- 0.512
    v_muscle    <- 26.923
    v_other     <- 2.914
    v_pancreas  <- 0.094
    v_skin      <- 2.497
    v_spleen    <- 0.175
    v_stomach   <- 0.141
    v_venous    <- 3.988

    # Portal-vein pool and hepatic-artery flow. The tabulated
    # "Liver" flow is the portal-vein pool, not total hepatic flow:
    # in rat (12.546 = 9.139 + 1.080 + 0.831 + 1.496 mL/min) and in
    # monkey (123.4 = 90.4 + 11 + 14.9 + 7.1 mL/min) that row equals
    # the splanchnic sum exactly. q_pv is therefore rebuilt from the
    # splanchnic rows and the hepatic artery is recovered as the
    # cardiac-output balance, which makes the ODE system mass-
    # conservative by construction and reproduces the companion
    # paper's own rat control-stream fractions exactly (FCO_PV =
    # 0.151, FCO_HA = 0.024, summing to 0.175 of cardiac output =
    # the 17.50% recovered here). Total hepatic flow then sits at
    # 17.5% of cardiac output in rat, 20.7% in monkey and 20.5% in
    # human. Ratified by the maintainers; the same ruling keeps the twice-
    # tabulated rest-of-body flow.
    q_pv <- q_gut + q_stomach + q_spleen + q_pancreas
    q_ha <- q_co - (q_adipose + q_bone + q_brain + q_gut + q_heart +
                    q_kidney + q_muscle + q_other + q_pancreas +
                    q_skin + q_spleen + q_stomach)
    q_hv <- q_ha + q_pv
    # For this reference individual q_pv = 49.02 L/h, q_ha = 22.74 L/h and
    # total hepatic blood flow q_hv = 71.76 L/h.

    # ===== Tissue composition (Yau 2023 Table S4) =====
    # Only the Rodgers & Rowland weak-base inputs are carried:
    # fEW / fIW (extra- and intracellular water), vNL / vNP
    # (neutral lipid and neutral phospholipid) and AR (albumin
    # ratio). Plasma vNL / vNP feed the KAPR affinity constant.
    plas_vnl <- 0.0032
    plas_vnp <- 0.0021

    few_adipose  <- 0.135
    fiw_adipose  <- 0.017
    vnl_adipose  <- 0.79
    vnp_adipose  <- 0.002
    ar_adipose   <- 0.049

    few_bone     <- 0.1
    fiw_bone     <- 0.346
    vnl_bone     <- 0.074
    vnp_bone     <- 0.0011
    ar_bone      <- 0.1

    few_brain    <- 0.162
    fiw_brain    <- 0.62
    vnl_brain    <- 0.051
    vnp_brain    <- 0.0565
    ar_brain     <- 0.048

    few_gut      <- 0.282
    fiw_gut      <- 0.475
    vnl_gut      <- 0.0487
    vnp_gut      <- 0.0163
    ar_gut       <- 0.158

    few_heart    <- 0.32
    fiw_heart    <- 0.456
    vnl_heart    <- 0.0115
    vnp_heart    <- 0.0166
    ar_heart     <- 0.157

    few_kidney   <- 0.273
    fiw_kidney   <- 0.483
    vnl_kidney   <- 0.0207
    vnp_kidney   <- 0.0162
    ar_kidney    <- 0.13

    few_liver    <- 0.161
    fiw_liver    <- 0.573
    vnl_liver    <- 0.0348
    vnp_liver    <- 0.0252
    ar_liver     <- 0.086

    few_lung     <- 0.336
    fiw_lung     <- 0.446
    vnl_lung     <- 0.003
    vnp_lung     <- 0.009
    ar_lung      <- 0.212

    few_muscle   <- 0.079
    fiw_muscle   <- 0.63
    vnl_muscle   <- 0.022
    vnp_muscle   <- 0.0072
    ar_muscle    <- 0.064

    few_pancreas <- 0.12
    fiw_pancreas <- 0.664
    vnl_pancreas <- 0.0403
    vnp_pancreas <- 0.009
    ar_pancreas  <- 0.06

    few_skin     <- 0.382
    fiw_skin     <- 0.291
    vnl_skin     <- 0.0284
    vnp_skin     <- 0.0111
    ar_skin      <- 0.277

    few_spleen   <- 0.207
    fiw_spleen   <- 0.579
    vnl_spleen   <- 0.0201
    vnp_spleen   <- 0.0198
    ar_spleen    <- 0.097

    # ===== Rodgers & Rowland unbound tissue:plasma partitioning =====
    # Diazepam, midazolam and basmisanil are all weak bases whose
    # only basic pKa is below 7, so the Rodgers & Rowland (2006)
    # equation for acids / very weak bases / neutrals applies, with
    # albumin (AR) as the extracellular binding protein. Encoded
    # exactly as the CLASS == 2 and PKA < 7 branch of the companion
    # paper's NONMEM $PK block (Yau 2023 doi:10.1002/psp4.12911
    # Appendix S1, "Example NONMEM model code for 14 compartmental
    # PBPK model with 3 common scalars").
    ph_p  <- 7.4   # plasma pH
    ph_iw <- 7     # intracellular-water pH
    fi1 <- 10^(pka - ph_iw)   # fraction ionised, intracellular water
    fi2 <- 10^(pka - ph_p)    # fraction ionised, plasma
    pp1 <- 10^logp                    # octanol:water, all tissues but adipose
    kvo <- 10^(1.115 * logp - 1.34)   # vegetable-oil:water, adipose only
    # Affinity for extracellular albumin (weak bases / acids).
    kapr <- 1 / fu_plasma - 1 -
      (pp1 * plas_vnl + ((0.3 * pp1) + 0.7) * plas_vnp) / (1 + fi2)

    kpu_adipose <- (1 + fi1) * fiw_adipose / (1 + fi2) + few_adipose +
      kapr * ar_adipose +
      (kvo * vnl_adipose + ((0.3 * kvo) + 0.7) * vnp_adipose) / (1 + fi2)
    kpu_bone <- (1 + fi1) * fiw_bone / (1 + fi2) + few_bone +
      kapr * ar_bone +
      (pp1 * vnl_bone + ((0.3 * pp1) + 0.7) * vnp_bone) / (1 + fi2)
    kpu_brain <- (1 + fi1) * fiw_brain / (1 + fi2) + few_brain +
      kapr * ar_brain +
      (pp1 * vnl_brain + ((0.3 * pp1) + 0.7) * vnp_brain) / (1 + fi2)
    kpu_gut <- (1 + fi1) * fiw_gut / (1 + fi2) + few_gut +
      kapr * ar_gut +
      (pp1 * vnl_gut + ((0.3 * pp1) + 0.7) * vnp_gut) / (1 + fi2)
    kpu_heart <- (1 + fi1) * fiw_heart / (1 + fi2) + few_heart +
      kapr * ar_heart +
      (pp1 * vnl_heart + ((0.3 * pp1) + 0.7) * vnp_heart) / (1 + fi2)
    kpu_kidney <- (1 + fi1) * fiw_kidney / (1 + fi2) + few_kidney +
      kapr * ar_kidney +
      (pp1 * vnl_kidney + ((0.3 * pp1) + 0.7) * vnp_kidney) / (1 + fi2)
    kpu_liver <- (1 + fi1) * fiw_liver / (1 + fi2) + few_liver +
      kapr * ar_liver +
      (pp1 * vnl_liver + ((0.3 * pp1) + 0.7) * vnp_liver) / (1 + fi2)
    kpu_lung <- (1 + fi1) * fiw_lung / (1 + fi2) + few_lung +
      kapr * ar_lung +
      (pp1 * vnl_lung + ((0.3 * pp1) + 0.7) * vnp_lung) / (1 + fi2)
    kpu_muscle <- (1 + fi1) * fiw_muscle / (1 + fi2) + few_muscle +
      kapr * ar_muscle +
      (pp1 * vnl_muscle + ((0.3 * pp1) + 0.7) * vnp_muscle) / (1 + fi2)
    kpu_pancreas <- (1 + fi1) * fiw_pancreas / (1 + fi2) + few_pancreas +
      kapr * ar_pancreas +
      (pp1 * vnl_pancreas + ((0.3 * pp1) + 0.7) * vnp_pancreas) / (1 + fi2)
    kpu_skin <- (1 + fi1) * fiw_skin / (1 + fi2) + few_skin +
      kapr * ar_skin +
      (pp1 * vnl_skin + ((0.3 * pp1) + 0.7) * vnp_skin) / (1 + fi2)
    kpu_spleen <- (1 + fi1) * fiw_spleen / (1 + fi2) + few_spleen +
      kapr * ar_spleen +
      (pp1 * vnl_spleen + ((0.3 * pp1) + 0.7) * vnp_spleen) / (1 + fi2)

    # Tables S3-S5 carry no stomach or rest-of-body composition row.
    # The source NONMEM code drives the stomach from the gut Kpu and
    # the rest of body from the muscle Kpu; Table S11 confirms this
    # (its rest-of-body and muscle Kpus are identical, and its gut
    # and stomach Kpus are identical for Model 3C).
    kpu_stomach <- kpu_gut
    kpu_other   <- kpu_muscle

    # Model 3D tissue -> scalar mapping (Yau 2023 Table 1: four
    # scalars, k-means clustering on rat tissue-composition data).
    sf_kpu_bone_brain_muscle_pancreas_other <- exp(lsf_kpu_bone_brain_muscle_pancreas_other)   # bone, brain, muscle, pancreas, rest of body
    sf_kpu_kidney_spleen_liver <- exp(lsf_kpu_kidney_spleen_liver)   # kidney, spleen, liver
    sf_kpu_skin_lung_gut_stomach_heart <- exp(lsf_kpu_skin_lung_gut_stomach_heart)   # skin, lung, gut, stomach, heart
    sf_kpu_adipose <- exp(lsf_kpu_adipose)   # adipose

    # Kb = Kpu * SF * fu_b (companion Appendix S1 Eq S7 with Eq 10).
    kb_bone      <- kpu_bone      * sf_kpu_bone_brain_muscle_pancreas_other * fu_blood
    kb_brain     <- kpu_brain     * sf_kpu_bone_brain_muscle_pancreas_other * fu_blood
    kb_muscle    <- kpu_muscle    * sf_kpu_bone_brain_muscle_pancreas_other * fu_blood
    kb_pancreas  <- kpu_pancreas  * sf_kpu_bone_brain_muscle_pancreas_other * fu_blood
    kb_other     <- kpu_other     * sf_kpu_bone_brain_muscle_pancreas_other * fu_blood
    kb_kidney    <- kpu_kidney    * sf_kpu_kidney_spleen_liver * fu_blood
    kb_spleen    <- kpu_spleen    * sf_kpu_kidney_spleen_liver * fu_blood
    kb_liver     <- kpu_liver     * sf_kpu_kidney_spleen_liver * fu_blood
    kb_skin      <- kpu_skin      * sf_kpu_skin_lung_gut_stomach_heart * fu_blood
    kb_lung      <- kpu_lung      * sf_kpu_skin_lung_gut_stomach_heart * fu_blood
    kb_gut       <- kpu_gut       * sf_kpu_skin_lung_gut_stomach_heart * fu_blood
    kb_stomach   <- kpu_stomach   * sf_kpu_skin_lung_gut_stomach_heart * fu_blood
    kb_heart     <- kpu_heart     * sf_kpu_skin_lung_gut_stomach_heart * fu_blood
    kb_adipose   <- kpu_adipose   * sf_kpu_adipose * fu_blood

    # ===== Clearance partitioning (companion Appendix S1) =====
    # Total blood clearance is fixed to the observed value; the
    # hepatic share is CL * (1 - fe) and is converted to an intrinsic
    # clearance through the well-stirred model (Eq S6). When the
    # observed blood clearance exceeds total hepatic blood flow -- the
    # case the source paper notes for rat -- the source code caps
    # hepatic extraction at 0.99 and assigns the remainder to the
    # renal route so that total clearance still equals the observed
    # value.
    clh_target <- cl * (1 - fe)
    if (clh_target >= q_hv) {
      clint <- 0.99 * q_hv * q_hv / ((q_hv - 0.99 * q_hv) * fu_blood)
      clr   <- cl - (clint * fu_blood * q_hv / (clint * fu_blood + q_hv))
    } else {
      clint <- clh_target * q_hv / ((q_hv - clh_target) * fu_blood)
      clr   <- cl * fe
    }
    clh <- clint * fu_blood * q_hv / (clint * fu_blood + q_hv)

    # ===== Central compartment =====
    # Arterial blood, venous blood and lung are assumed to reach
    # quasi-steady state instantaneously and are lumped into one
    # central state (companion Appendix S1 Eq S17). The amount-to-
    # blood-concentration divisor is V_central * Kb_central =
    # V_art + V_ven + V_lung * Kb_lung.
    v_conv  <- v_arterial + v_venous + v_lung * kb_lung
    c_blood <- central / v_conv

    # ===== Perfusion-limited tissue ODEs (Eq S18) =====
    d/dt(adipose ) <- q_adipose   * (c_blood - adipose  / (v_adipose   * kb_adipose))
    d/dt(bone    ) <- q_bone      * (c_blood - bone     / (v_bone      * kb_bone))
    d/dt(brain   ) <- q_brain     * (c_blood - brain    / (v_brain     * kb_brain))
    d/dt(gut     ) <- q_gut       * (c_blood - gut      / (v_gut       * kb_gut))
    d/dt(heart   ) <- q_heart     * (c_blood - heart    / (v_heart     * kb_heart))
    d/dt(kidney  ) <- q_kidney    * (c_blood - kidney   / (v_kidney    * kb_kidney))
    d/dt(muscle  ) <- q_muscle    * (c_blood - muscle   / (v_muscle    * kb_muscle))
    d/dt(other   ) <- q_other     * (c_blood - other    / (v_other     * kb_other))
    d/dt(pancreas) <- q_pancreas  * (c_blood - pancreas / (v_pancreas  * kb_pancreas))
    d/dt(skin    ) <- q_skin      * (c_blood - skin     / (v_skin      * kb_skin))
    d/dt(spleen  ) <- q_spleen    * (c_blood - spleen   / (v_spleen    * kb_spleen))
    d/dt(stomach ) <- q_stomach   * (c_blood - stomach  / (v_stomach   * kb_stomach))

    # Liver receives hepatic-artery inflow plus the drained
    # splanchnic organs and eliminates drug (Eq S19).
    d/dt(liver) <- q_ha * c_blood +
      q_gut      * gut      / (v_gut      * kb_gut) +
      q_stomach  * stomach  / (v_stomach  * kb_stomach) +
      q_spleen   * spleen   / (v_spleen   * kb_spleen) +
      q_pancreas * pancreas / (v_pancreas * kb_pancreas) -
      (q_hv + clint * fu_blood) * liver / (v_liver * kb_liver)

    # Venous return from the non-splanchnic tissues plus the hepatic
    # vein, less cardiac output and renal elimination (Eq S17).
    d/dt(central) <-
      q_adipose * adipose / (v_adipose * kb_adipose) +
      q_bone    * bone    / (v_bone    * kb_bone) +
      q_brain   * brain   / (v_brain   * kb_brain) +
      q_heart   * heart   / (v_heart   * kb_heart) +
      q_kidney  * kidney  / (v_kidney  * kb_kidney) +
      q_hv      * liver   / (v_liver   * kb_liver) +
      q_muscle  * muscle  / (v_muscle  * kb_muscle) +
      q_other   * other   / (v_other   * kb_other) +
      q_skin    * skin    / (v_skin    * kb_skin) -
      (q_co + clr) * c_blood

    # ===== Steady-state volume of distribution on whole blood =====
    # Companion Appendix S1 Eq S8; only the liver carries an
    # extraction-ratio correction. Reported as an output so the
    # vignette can check it against the published value.
    vssb <- (kpu_lung     * sf_kpu_skin_lung_gut_stomach_heart * v_lung +
             kpu_kidney   * sf_kpu_kidney_spleen_liver * v_kidney +
             kpu_heart    * sf_kpu_skin_lung_gut_stomach_heart * v_heart +
             kpu_spleen   * sf_kpu_kidney_spleen_liver * v_spleen +
             kpu_liver    * sf_kpu_kidney_spleen_liver * v_liver * (1 - clh / q_hv) +
             kpu_stomach  * sf_kpu_skin_lung_gut_stomach_heart * v_stomach +
             kpu_gut      * sf_kpu_skin_lung_gut_stomach_heart * v_gut +
             kpu_pancreas * sf_kpu_bone_brain_muscle_pancreas_other * v_pancreas +
             kpu_muscle   * sf_kpu_bone_brain_muscle_pancreas_other * v_muscle +
             kpu_bone     * sf_kpu_bone_brain_muscle_pancreas_other * v_bone +
             kpu_skin     * sf_kpu_skin_lung_gut_stomach_heart * v_skin +
             kpu_brain    * sf_kpu_bone_brain_muscle_pancreas_other * v_brain +
             kpu_other    * sf_kpu_bone_brain_muscle_pancreas_other * v_other +
             kpu_adipose  * sf_kpu_adipose * v_adipose) * fu_plasma / bp +
            v_arterial + v_venous
    # Published Vss,b for this fit: 97 L.

    # The source fitted plasma concentrations for most studies
    # (NONMEM $ERROR: CPL = CBL / BP), with a proportional error.
    Cc <- c_blood / bp
    Cc ~ prop(propSd)
  })
}
