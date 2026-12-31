Wang_2016_msc_human <- function() {
  description <- paste(
    "Human.",
    "PBPK (whole-body, physiologically based kinetic) for the in vivo",
    "biodistribution of intravenously administered mesenchymal stem cells",
    "(MSCs). INTERSPECIES-SCALING PROJECTION, not a fit: the structure and every",
    "MSC-specific parameter (partition coefficient P, arrest, release and",
    "depletion rate constants) are carried over unchanged from the mouse fit",
    "(modellib('Wang_2016_msc_mouse'), Table 1); only the anatomy and physiology",
    "are replaced with the human column of Supplementary Table S1. This is the",
    "configuration behind the paper's prediction of therapeutic-cell",
    "distribution in liver-cirrhosis patients (Figure 6), where intravenous and",
    "intra-hepatic arterial routes of 8.5e8 MSCs give markedly different liver",
    "exposure. Eight compartments: venous blood, arterial blood, and five organs",
    "(lung, liver, spleen, kidney, heart) plus a rest-of-body pool; each organ",
    "carries a vascular space (vp_<organ>, venous-leaving concentration",
    "CV_organ/P) and an arrested extravascular pool (is_<organ>) with first-order",
    "arrest, release and depletion. No human data were fitted, so no IIV is",
    "encoded; residual error is fixed to zero (deterministic projection).",
    sep = " "
  )
  reference <- paste(
    "Wang H, Liang X, Xu ZP, Crawford DHG, Liu X, Roberts MS (2016).",
    "A physiologically based kinetic model for elucidating the in vivo",
    "distribution of administered mesenchymal stem cells.",
    "Sci Rep 6:22293. doi:10.1038/srep22293. PMCID PMC4770280.",
    "MSC-specific parameters (carried over unchanged from the mouse fit):",
    "Table 1.",
    "Human physiological parameters (body weight, cardiac output coefficient,",
    "organ blood-flow and volume fractions, vascular blood fractions):",
    "Supplementary Table S1, human column.",
    "Per-organ mass-balance differential equations: Supplementary Information,",
    "'Mass balance equations' (the as-run form; arterial-blood inflow uses the",
    "lung venous-leaving concentration CV_lung/P_lung -- see the vignette",
    "Errata).",
    "Human application (intravenous vs intra-hepatic arterial, liver cirrhosis):",
    "Figure 6 and Results 'Model predicting the in vivo distribution of",
    "therapeutic stem cells in humans'.",
    "No erratum or corrigendum was located for this article.",
    sep = " "
  )
  vignette <- "Wang_2016_msc"

  # The intravenous bolus enters the venous blood pool; declare it explicitly.
  # The paper's alternative intra-hepatic arterial route is a dosing-event
  # change (dose into vp_liver), shown in the vignette, not a structural change.
  dosing <- c("venous", "vp_liver")

  paper_specific_parameters <- c(
    "fart",
    "fb_heart",
    "fb_kidney",
    "fb_liver",
    "fb_rest",
    "fb_spleen",
    "karrest_heart",
    "karrest_kidney",
    "karrest_liver",
    "karrest_lung",
    "karrest_rest",
    "karrest_spleen",
    "kdep_blood",
    "kdep_heart",
    "kdep_kidney",
    "kdep_liver",
    "kdep_lung",
    "kdep_rest",
    "kdep_spleen",
    "krelease_heart",
    "krelease_kidney",
    "krelease_liver",
    "krelease_lung",
    "krelease_rest",
    "krelease_spleen"
  )
  units <- list(
    time = "h",
    dosing = "cells",
    concentration = "cells/kg",
    amount = "cells",
    weight = "kg"
  )

  # Concentrations are per kg of tissue/blood; states are cell amounts and
  # volumes are in L, so amount/volume is cells/L, read as cells/kg under a
  # tissue density of 1 kg/L (standard PBPK soft-tissue assumption).
  compartmentData <- list(
    venous = list(analyte = "MSCs", units = "cells", specimen = "whole blood", verified = TRUE),
    arterial = list(analyte = "MSCs", units = "cells", specimen = "whole blood", verified = TRUE),
    vp_lung = list(analyte = "MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    is_lung = list(analyte = "MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    vp_liver = list(analyte = "MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    is_liver = list(analyte = "MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    vp_spleen = list(analyte = "MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    is_spleen = list(analyte = "MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    vp_kidney = list(analyte = "MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    is_kidney = list(analyte = "MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    vp_heart = list(analyte = "MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    is_heart = list(analyte = "MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    vp_remainder = list(analyte = "MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    is_remainder = list(analyte = "MSCs", units = "cells", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = NA_character_,
    weight_range = "70 kg (nominal body weight, Table S1 human column)",
    sex_female_pct = NA_real_,
    disease_state = paste(
      "Projection for patients with liver cirrhosis receiving therapeutic stem",
      "cells; evaluation data are from Couto et al. (bone-marrow mononuclear",
      "cells, intra-hepatic arterial) and Gholamrezanezhad et al. (MSCs,",
      "intra-hepatic arterial)."
    ),
    dose_range = "8.5e8 MSCs, intravenous or intra-hepatic arterial (Figure 6)",
    regions = NA_character_,
    notes = paste(
      "No human data were fitted. Structure and all MSC-specific parameters are",
      "carried over from the mouse fit; only the Table S1 human anatomy and",
      "physiology differ. The paper evaluated the projection against radiolabel",
      "biodistribution in cirrhosis patients and recalibrated liver parameters",
      "for the diseased state (Table S2); those disease-specific values are",
      "shown in the vignette rather than hard-coded here. Deterministic",
      "projection: no IIV, no residual-error model."
    )
  )

  ini({
    # ================================================================
    # Physiological parameters -- Supplementary Table S1, human column.
    # Literature-fixed anatomical/physiological constants.
    # ================================================================
    bw <- fixed(70)
    label("Body weight (kg)") # Table S1 human
    co_c <- fixed(12.89)
    label("Cardiac output coefficient (L/h/kg^0.75)") # Table S1 human

    # Organ blood flows as fraction of cardiac output (lung = full output;
    # rest-of-body is the balance).
    fq_liver <- fixed(0.227)
    label("Fraction of cardiac output to liver (unitless)") # Table S1 human
    fq_spleen <- fixed(0.01205)
    label("Fraction of cardiac output to spleen (unitless)") # Table S1 human
    fq_kidney <- fixed(0.175)
    label("Fraction of cardiac output to kidney (unitless)") # Table S1 human
    fq_heart <- fixed(0.037)
    label("Fraction of cardiac output to heart (unitless)") # Table S1 human

    # Organ volumes as fraction of body weight (rest-of-body is the balance).
    fvol_lung <- fixed(0.014)
    label("Lung volume as a fraction of body weight (unitless)") # Table S1 human
    fvol_liver <- fixed(0.026)
    label("Liver volume as a fraction of body weight (unitless)") # Table S1 human
    fvol_spleen <- fixed(0.0026)
    label("Spleen volume as a fraction of body weight (unitless)") # Table S1 human
    fvol_kidney <- fixed(0.00448)
    label("Kidney volume as a fraction of body weight (unitless)") # Table S1 human
    fvol_heart <- fixed(0.0048)
    label("Heart volume as a fraction of body weight (unitless)") # Table S1 human
    fvol_blood <- fixed(0.079)
    label("Blood volume as a fraction of body weight (unitless)") # Table S1 human

    # Volume fraction of blood within each organ (vascular space).
    fvasc_lung <- fixed(0.30)
    label("Vascular blood fraction of lung volume (unitless)") # Table S1 human
    fb_liver <- fixed(0.11)
    label("Vascular blood fraction of liver volume (unitless)") # Table S1 human
    fb_spleen <- fixed(0.51)
    label("Vascular blood fraction of spleen volume (unitless)") # Table S1 human
    fb_kidney <- fixed(0.36)
    label("Vascular blood fraction of kidney volume (unitless)") # Table S1 human
    fb_heart <- fixed(0.07)
    label("Vascular blood fraction of heart volume (unitless)") # Table S1 human
    fb_rest <- fixed(0.01)
    label("Vascular blood fraction of rest-of-body volume (unitless)") # Table S1 human

    # Arterial fraction of total blood volume: standard PBPK 1/3 arterial : 2/3
    # venous; the paper tabulates only total blood volume (see vignette Errata).
    fart <- fixed(0.3333333)
    label("Arterial fraction of total blood volume (unitless)") # assumed, see Errata

    # ================================================================
    # MSC-specific parameters -- Table 1 (carried over from the mouse fit).
    # ================================================================
    # Partition coefficients P: CV = CV_organ / P.
    p_lung <- fixed(742.733)
    label("Lung partition coefficient (unitless)") # Table 1
    p_liver <- fixed(262.699)
    label("Liver partition coefficient (unitless)") # Table 1
    p_spleen <- fixed(1633.24)
    label("Spleen partition coefficient (unitless)") # Table 1
    p_kidney <- fixed(305.351)
    label("Kidney partition coefficient (unitless)") # Table 1
    p_heart <- fixed(3.097)
    label("Heart partition coefficient (unitless)") # Table 1
    p_rest <- fixed(6.765)
    label("Rest-of-body partition coefficient (unitless)") # Table 1

    karrest_lung <- fixed(5.434)
    label("Lung arrest rate constant (1/h)") # Table 1
    karrest_liver <- fixed(1.395)
    label("Liver arrest rate constant (1/h)") # Table 1
    karrest_spleen <- fixed(0.608)
    label("Spleen arrest rate constant (1/h)") # Table 1
    karrest_kidney <- fixed(1.727)
    label("Kidney arrest rate constant (1/h)") # Table 1
    karrest_heart <- fixed(1.251)
    label("Heart arrest rate constant (1/h)") # Table 1
    karrest_rest <- fixed(0.143)
    label("Rest-of-body arrest rate constant (1/h)") # Table 1

    krelease_lung <- fixed(0.108)
    label("Lung release rate constant (1/h)") # Table 1
    krelease_liver <- fixed(0.066)
    label("Liver release rate constant (1/h)") # Table 1
    krelease_spleen <- fixed(0.856)
    label("Spleen release rate constant (1/h)") # Table 1
    krelease_kidney <- fixed(0.054)
    label("Kidney release rate constant (1/h)") # Table 1
    krelease_heart <- fixed(0.016)
    label("Heart release rate constant (1/h)") # Table 1
    krelease_rest <- fixed(0.957)
    label("Rest-of-body release rate constant (1/h)") # Table 1

    # Blood depletion acts on venous blood.
    kdep_blood <- fixed(0.636)
    label("Blood depletion rate constant (1/h)") # Table 1
    kdep_lung <- fixed(0.0589)
    label("Lung depletion rate constant (1/h)") # Table 1
    kdep_liver <- fixed(0.060)
    label("Liver depletion rate constant (1/h)") # Table 1
    kdep_spleen <- fixed(0.002)
    label("Spleen depletion rate constant (1/h)") # Table 1
    kdep_kidney <- fixed(0.151)
    label("Kidney depletion rate constant (1/h)") # Table 1
    kdep_heart <- fixed(0.039)
    label("Heart depletion rate constant (1/h)") # Table 1
    kdep_rest <- fixed(0.148)
    label("Rest-of-body depletion rate constant (1/h)") # Table 1

    # Residual error fixed to zero (deterministic projection; no error model).
    propSd <- fixed(0)
    label("Proportional residual error, blood; ZERO - not reported in source (fraction)")
    propSd_Clung <- fixed(0)
    label("Proportional residual error, lung; ZERO - not reported in source (fraction)")
    propSd_Cliver <- fixed(0)
    label("Proportional residual error, liver; ZERO - not reported in source (fraction)")
    propSd_Cspleen <- fixed(0)
    label("Proportional residual error, spleen; ZERO - not reported in source (fraction)")
    propSd_Ckidney <- fixed(0)
    label("Proportional residual error, kidney; ZERO - not reported in source (fraction)")
    propSd_Cheart <- fixed(0)
    label("Proportional residual error, heart; ZERO - not reported in source (fraction)")
  })

  model({
    # ---- Cardiac output and blood flows (L/h) ----
    co <- co_c * bw^0.75
    qlu <- co
    ql <- fq_liver * co
    qs <- fq_spleen * co
    qk <- fq_kidney * co
    qh <- fq_heart * co
    qrest <- co * (1 - fq_liver - fq_spleen - fq_kidney - fq_heart)

    # ---- Compartment volumes (L) ----
    vlu <- fvol_lung * bw
    vli <- fvol_liver * bw
    vsp <- fvol_spleen * bw
    vki <- fvol_kidney * bw
    vhe <- fvol_heart * bw
    vbl <- fvol_blood * bw
    vrest <- bw * (1 - fvol_lung - fvol_liver - fvol_spleen - fvol_kidney - fvol_heart - fvol_blood)

    vvlu <- vlu * fvasc_lung
    vvli <- vli * fb_liver
    vvsp <- vsp * fb_spleen
    vvki <- vki * fb_kidney
    vvhe <- vhe * fb_heart
    vvrest <- vrest * fb_rest
    va <- fart * vbl
    vvb <- (1 - fart) * vbl

    # ---- Concentrations ----
    cvb <- venous / vvb
    ca <- arterial / va
    cv_lung <- (vp_lung / vvlu) / p_lung
    cv_liver <- (vp_liver / vvli) / p_liver
    cv_spleen <- (vp_spleen / vvsp) / p_spleen
    cv_kidney <- (vp_kidney / vvki) / p_kidney
    cv_heart <- (vp_heart / vvhe) / p_heart
    cv_rest <- (vp_remainder / vvrest) / p_rest

    # ---- Mass-balance ODEs (Supplementary Information) ----
    d/dt(venous) <- (ql + qs) * cv_liver + qk * cv_kidney +
      qh * cv_heart + qrest * cv_rest -
      qlu * cvb - kdep_blood * venous
    d/dt(arterial) <- qlu * cv_lung - qlu * ca

    d/dt(vp_lung) <- qlu * cvb - qlu * cv_lung -
      karrest_lung * vp_lung + krelease_lung * is_lung
    d/dt(is_lung) <- karrest_lung * vp_lung -
      krelease_lung * is_lung - kdep_lung * is_lung

    d/dt(vp_liver) <- ql * ca + qs * cv_spleen - (ql + qs) * cv_liver -
      karrest_liver * vp_liver + krelease_liver * is_liver
    d/dt(is_liver) <- karrest_liver * vp_liver -
      krelease_liver * is_liver - kdep_liver * is_liver

    d/dt(vp_spleen) <- qs * (ca - cv_spleen) -
      karrest_spleen * vp_spleen + krelease_spleen * is_spleen
    d/dt(is_spleen) <- karrest_spleen * vp_spleen -
      krelease_spleen * is_spleen - kdep_spleen * is_spleen

    d/dt(vp_kidney) <- qk * (ca - cv_kidney) -
      karrest_kidney * vp_kidney + krelease_kidney * is_kidney
    d/dt(is_kidney) <- karrest_kidney * vp_kidney -
      krelease_kidney * is_kidney - kdep_kidney * is_kidney

    d/dt(vp_heart) <- qh * (ca - cv_heart) -
      karrest_heart * vp_heart + krelease_heart * is_heart
    d/dt(is_heart) <- karrest_heart * vp_heart -
      krelease_heart * is_heart - kdep_heart * is_heart

    d/dt(vp_remainder) <- qrest * (ca - cv_rest) -
      karrest_rest * vp_remainder + krelease_rest * is_remainder
    d/dt(is_remainder) <- karrest_rest * vp_remainder -
      krelease_rest * is_remainder - kdep_rest * is_remainder

    # ---- Observations (cells/kg; tissue density 1 kg/L) ----
    Cc <- cvb
    Clung <- (vp_lung + is_lung) / vlu
    Cliver <- (vp_liver + is_liver) / vli
    Cspleen <- (vp_spleen + is_spleen) / vsp
    Ckidney <- (vp_kidney + is_kidney) / vki
    Cheart <- (vp_heart + is_heart) / vhe

    Cc ~ prop(propSd)
    Clung ~ prop(propSd_Clung)
    Cliver ~ prop(propSd_Cliver)
    Cspleen ~ prop(propSd_Cspleen)
    Ckidney ~ prop(propSd_Ckidney)
    Cheart ~ prop(propSd_Cheart)
  })
}
