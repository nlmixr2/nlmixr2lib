TenHagen_2021_carboxyfluorescein_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (mouse). Ten Hagen 2021 computational drug-transport",
    "model of intravascular triggered drug delivery systems (IV-DDS), with",
    "carboxyfluorescein (CF) fluorescent dye as model drug in Lewis lung",
    "carcinoma tumours imaged by intravital microscopy. Couples a vascular",
    "concentration-gradient model along the tumour microvasculature with a",
    "multi-compartment model of systemic plasma, systemic tissue and tumour",
    "interstitium (EES). The gradient equations (Eqs 9-10) are linear in the",
    "normalised capillary coordinate x, so they are reduced here to their",
    "exact closed form and folded into four time ODEs (tumour EES free drug,",
    "systemic plasma free drug, systemic tissue free drug, systemic plasma",
    "IV-DDS-encapsulated drug). All parameters were measured in vivo / in",
    "vitro in the same tumour model (Table S2). Zero-order IV-DDS release;",
    "encapsulated drug is released only during microvascular transit of the",
    "triggered (heated) tumour region. The log-normal IIV blocks reproduce",
    "the paper's Monte-Carlo PARAMETER-UNCERTAINTY distributions (Table S4),",
    "not between-subject variability; zeroRe() gives the deterministic model.",
    sep = " "
  )
  reference <- paste(
    "Ten Hagen TLM, Dreher MR, Zalba S, Seynhaeve ALB, Amin M, Li L,",
    "Haemmerich D (2021). Drug transport kinetics of intravascular triggered",
    "drug delivery systems. Commun Biol 4:920.",
    "doi:10.1038/s42003-021-02428-z. PMCID: PMC8319190.",
    "Model equations from Methods Eqs 1-18 and the equation images;",
    "parameter values from Table 1, Table 2, and Supplementary Table S2;",
    "parameter-uncertainty SDs from Supplementary Table S4.",
    sep = " "
  )
  vignette <- "TenHagen_2021_carboxyfluorescein_qsp"

  # Every state is a paper-mechanistic concentration variable (Table 3); none
  # maps onto a canonical depot/central/peripheral PK role, so the four are
  # whitelisted. Names are snake_case forms of the paper's variable symbols:
  #   ce_ees     = ceT   (tumour interstitial/EES, unencapsulated/free drug)
  #   cp_sys     = cpS   (systemic plasma, free drug)
  #   ct_sys     = ctS   (systemic tissue, free drug)
  #   cpdds_sys  = cp_DDSS (systemic plasma, IV-DDS-encapsulated drug)
  # The tumour-plasma free and encapsulated concentrations at the capillary
  # outlet (cpT(x=1), cp_DDST(x=1)) are algebraic, computed in model().
  paper_specific_compartments <- c(
    "ce_ees",
    "cp_sys",
    "ct_sys",
    "cpdds_sys"
  )

  # Free-drug studies dose cp_sys (ID/VD); IV-DDS studies dose cpdds_sys
  # (ID/VpS). The model carries no in-body dosing event, so this metadata
  # names the states the validation vignette doses.
  dosing <- c("cp_sys", "cpdds_sys")

  paper_specific_parameters <- c(
    "lf_volume_extravascular_tumor",
    "lk_cp_sys_ct_sys",
    "lk_ct_sys_cp_sys",
    "lrelease_time_liposome"
  )

  units <- list(
    time = "s",
    dosing = paste(
      "ug of dye. Free-drug study: bolus of ID/VD into cp_sys (immediate",
      "systemic-plasma distribution). IV-DDS study: bolus of ID/VpS into",
      "cpdds_sys (encapsulated drug distributed in systemic plasma before",
      "triggered release).",
      sep = " "
    ),
    concentration = "ug/mL"
  )

  compartmentData <- list(
    ce_ees = list(
      analyte = "carboxyfluorescein (free)",
      units = "ug/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    cp_sys = list(
      analyte = "carboxyfluorescein (free)",
      units = "ug/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    ct_sys = list(
      analyte = "carboxyfluorescein (free)",
      units = "ug/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    cpdds_sys = list(
      analyte = "carboxyfluorescein (IV-DDS encapsulated)",
      units = "ug/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse (C57BL/6, Lewis lung carcinoma)",
    n_subjects = 9L,
    n_studies = 1L,
    disease_state = paste(
      "Subcutaneous Lewis lung carcinoma (LLC) implanted in a dorsal skin-fold",
      "window chamber, imaged ~1 week after implantation by intravital",
      "confocal microscopy. Male C57BL/6 mice, ~12 weeks old, ~20 g.",
      sep = " "
    ),
    dose_range = paste(
      "Free (unencapsulated) CF 8 umol/kg i.v. bolus for the window-chamber",
      "transport studies (also 3, 6, 12, 48, 60 umol/kg for serial blood",
      "sampling PK); CF encapsulated in fast- or slow-release thermosensitive",
      "liposomes (fTSL / sTSL) for the IV-DDS validation studies, with tumour",
      "hyperthermia (41-42 C) triggering release.",
      sep = " "
    ),
    notes = paste(
      "Drug analog is the fluorescent dye carboxyfluorescein (negligible cell",
      "uptake), used as a surrogate for a well-extracted small-molecule drug.",
      "All model parameters are in vivo / in vitro measurements in this tumour",
      "model; the computational model is validated against the same intravital",
      "studies. trel defaults to the 42 C fast-TSL release time (8.2 s); set",
      "trel = 63 s for slow-TSL. The tumour-transport parameters are specific",
      "to the imaged tumour segment and may not represent the whole tumour.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Ten Hagen 2021. TIME IS IN SECONDS. All structural values from
    # Supplementary Table S2 (the computational-model parameter table);
    # parameter-uncertainty SDs (used for the IIV blocks) from Table S4.
    #
    # The IIV blocks below are log-normal and DIAGONAL: they reproduce the
    # paper's Monte-Carlo uncertainty analysis, which drew every non-derived
    # input parameter from an independent log-normal distribution with the
    # mean/SD of Table S4 (Methods, 'Uncertainty analysis'). They are
    # PARAMETER UNCERTAINTY, not between-subject variability. zeroRe() the
    # model to obtain the deterministic typical-value trajectory.
    #
    # om2 = log(1 + (SD/mean)^2) converts each Table S4 mean +/- SD to a
    # log-normal variance; the computed value is given in each comment.
    # =====================================================================

    lps_tumor <- log(0.012)
    label("Vascular permeability-surface area product (1/s)") # Table S2 PS = 0.012 1/s; Table S4 0.012 +/- 0.005

    lmtt_tumor <- log(5.0)
    label("Tissue transit time of tumour segment (s)") # Table S2 TT = 5.0 s; Table S4 5.0 +/- 0.5

    lvp <- log(0.23)
    label("Tumour plasma volume fraction, imaging window (unitless)") # Table S2 vp = 0.23; Table S4 0.23 +/- 0.07

    lf_volume_extravascular_tumor <- log(0.71)
    label("Tumour extravascular volume fraction, imaging window (unitless)") # Table S2 ve = 0.71; Table S4 0.71 +/- 0.09

    lvd <- log(8.99)
    label("Initial volume of distribution, free drug (mL)") # Table S2 VD = 8.99 mL; Table S4 8.99 +/- 0.58

    lk_cp_sys_ct_sys <- log(1.29e-3)
    label("Transport rate constant, systemic plasma -> tissue (1/s)") # Table S2 kp = 1.29e-3 1/s; Table S4 1.29 +/- 0.52 e-3

    lk_ct_sys_cp_sys <- log(0.90e-3)
    label("Transport rate constant, systemic tissue -> plasma (1/s)") # Table S2 kt = 0.90e-3 1/s; Table S4 0.90 +/- 0.22 e-3

    lkel <- log(0.80e-3)
    label("Elimination rate constant, free drug (1/s)") # Table S2 ke = 0.80e-3 1/s; Table S4 0.80 +/- 0.30 e-3

    # Default is the 42 C fast-TSL release time; set trel = 63 s for slow-TSL.
    lrelease_time_liposome <- log(8.2)
    label("IV-DDS release time at 42 C (s)") # Table 2 / Table S2 trel = 8.2 s (fTSL) or 63.0 s (sTSL); Table S4 fTSL 8.2 +/- 0.8

    # --- Fixed systemic / tumour plasma volumes (the tumour<->systemic
    #     coupling they enter is negligible; VpS SD is <1.5% CV and VpT is
    #     derived, so both are held fixed). Units mL.
    v_plasma_systemic <- fixed(1.120)
    label("Systemic plasma volume = IV-DDS volume of distribution (mL)") # Table S2 Vp^S = 1120 uL (20 g animal)

    v_plasma_tumor <- fixed(1.6e-4)
    label("Tumour plasma volume (mL)") # Table S2 Vp^T = 0.16 uL = VT * vp^T

    # (The injected dose ID = 60 ug for a 20 g mouse at 8 umol/kg, Table S2, is
    #  applied as a dosing event: ID/VD into cp_sys for free drug, or ID/VpS
    #  into cpdds_sys for IV-DDS, and so is not an ini() parameter.)

    # --- Parameter-uncertainty IIV (Table S4 log-normal MC inputs) ---
    etalps_tumor ~ 0.1601 # CV 41.7% -> log(1 + 0.4167^2)
    etalmtt_tumor ~ 0.00995 # CV 10.0%
    etalvp ~ 0.08862 # CV 30.4%
    etalf_volume_extravascular_tumor ~ 0.015943 # CV 12.7%
    etalvd ~ 0.004155 # CV 6.45%
    etalk_cp_sys_ct_sys ~ 0.1506 # CV 40.3%
    etalk_ct_sys_cp_sys ~ 0.05804 # CV 24.4%
    etalkel ~ 0.1316 # CV 37.5%
    etalrelease_time_liposome ~ 0.009474 # CV 9.76% (fTSL)
  })

  model({
    # ===================================================================
    # 1. Individual parameters (log-normal; zeroRe() for typical values).
    # ===================================================================
    ps_tumor <- exp(lps_tumor + etalps_tumor)
    mtt_tumor <- exp(lmtt_tumor + etalmtt_tumor)
    vp <- exp(lvp + etalvp)
    f_volume_extravascular_tumor <- exp(lf_volume_extravascular_tumor + etalf_volume_extravascular_tumor)
    VD <- exp(lvd + etalvd)
    k_cp_sys_ct_sys <- exp(lk_cp_sys_ct_sys + etalk_cp_sys_ct_sys)
    k_ct_sys_cp_sys <- exp(lk_ct_sys_cp_sys + etalk_ct_sys_cp_sys)
    kel <- exp(lkel + etalkel)
    release_time_liposome <- exp(lrelease_time_liposome + etalrelease_time_liposome)

    # ===================================================================
    # 2. Derived transport quantities.
    #    Fp = vp / TT  (Eq 5 / Eq 18: Fp/vp = 1/TT; imaging-window vp).
    #    a  = PS / Fp  (the permeability index P.I.; Eq 6 EF = 1 - e^-a).
    #    kexch = (VpT/VpS)*(Fp/vp) = (VpT/VpS)/TT   (Eqs 15, 17).
    # ===================================================================
    Fp <- vp / mtt_tumor
    a <- ps_tumor / Fp
    EF <- 1 - exp(-a)
    kexch <- (v_plasma_tumor / v_plasma_systemic) / mtt_tumor

    # ===================================================================
    # 3. Vascular gradient model (Eqs 9-11) in closed form.
    #    The capillary-inlet boundary conditions (Eqs 12-13) are the current
    #    systemic plasma concentrations: cpT(x=0) = cp_sys,
    #    cp_DDST(x=0) = cpdds_sys. ce_ees is x-independent (rapid EES mixing).
    #
    #    Encapsulated drug falls linearly along x (Eq 10); the fraction
    #    released over the full capillary is min(1, TT/trel), leaving
    #    cpdds_out at the outlet:
    # ===================================================================
    ratio <- mtt_tumor / release_time_liposome
    relfrac <- min(1, ratio)
    released <- cpdds_sys * relfrac
    cpdds_out <- cpdds_sys - released

    # Free-drug outlet concentration cpT(x=1). Eq 9 is a linear ODE in x with
    # a constant release source R0 on [0, xstar] (xstar = where encapsulated
    # drug runs out) and no source beyond:
    R0 <- ratio * cpdds_sys
    xstar <- min(1, 1 / ratio)
    cpt_xs <- ce_ees + R0 / a + (cp_sys - ce_ees - R0 / a) * exp(-a * xstar)
    cpt_out <- ce_ees + (cpt_xs - ce_ees) * exp(-a * (1 - xstar))

    # Cumulative amount extracted by tumour tissue over the capillary
    # (Eq 11) by mass balance along x: total released minus net gain of free
    # drug in tumour plasma. For free drug (cpdds_sys = 0) this is
    # (cp_sys - ce_ees) * EF.
    cextr_out <- released - (cpt_out - cp_sys)

    # fdistr (Eq 15): drug entering tumour plasma from EES back-diffusion or
    # release distributes into the small tumour plasma volume relative to the
    # initial distribution volume; drug flowing the other way does not.
    fdistr <- ifelse((cpt_out - cp_sys) <= 0, 1, v_plasma_tumor / VD)

    # ===================================================================
    # 4. Compartmental model (Eqs 12-15 of the main text; images Equ14-17).
    # ===================================================================
    d/dt(ce_ees) <- (1 / f_volume_extravascular_tumor) * Fp * cextr_out # Eq 12: tumour EES free drug
    d/dt(cp_sys) <- kexch * (cpt_out - cp_sys) * fdistr -
      kel * cp_sys - k_cp_sys_ct_sys * cp_sys + k_ct_sys_cp_sys * ct_sys # Eq 13: systemic plasma free
    d/dt(ct_sys) <- k_cp_sys_ct_sys * cp_sys - k_ct_sys_cp_sys * ct_sys # Eq 14: systemic tissue free
    d/dt(cpdds_sys) <- kexch * (cpdds_out - cpdds_sys) # Eq 15: systemic encapsulated

    # Outputs exposed for validation: tumour EES and tumour-plasma-outlet free
    # drug, systemic plasma free drug, systemic encapsulated drug.
    cpt_tumor <- cpt_out
    cplasma <- cp_sys
    cencap <- cpdds_sys

    # Deterministic transport core: Ten Hagen 2021 reports no residual-error
    # model and no between-subject variability. The reported error bars
    # (Figs 2d, 4d) are the parameter-uncertainty Monte-Carlo bands encoded
    # as the log-normal IIV blocks above.
  })
}
