Wang_2016_msc_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, BALB/c nude; GFP-labelled C57BL/6 bone-marrow MSCs).",
    "PBPK (whole-body, physiologically based kinetic; Berkeley Madonna 8.3.18,",
    "naive-pooled curve fit) for the in vivo biodistribution of intravenously",
    "administered mesenchymal stem cells (MSCs). Eight compartments: venous",
    "blood, arterial blood, and five organs (lung, liver, spleen, kidney,",
    "heart) plus a rest-of-body pool, connected by the systemic circulation",
    "with spleen draining into the liver (portal inflow). Each organ carries a",
    "vascular space (vp_<organ>) whose venous-leaving concentration is the",
    "vascular concentration divided by an organ partition coefficient P, and an",
    "arrested extravascular pool (is_<organ>) fed by a first-order arrest rate",
    "karrest, drained back to the vascular space by a release rate krelease, and",
    "eliminated by a depletion rate kdepletion. Blood (venous) carries its own",
    "depletion rate as the major elimination route. This is the first published",
    "model of administered-stem-cell biodistribution; it was fitted to flow-",
    "cytometry cell counts in mouse blood and organs over 20 h and is the",
    "framework re-used across rat and human in the same paper (see the sibling",
    "model Wang_2016_msc_human). The fit was naive-pooled with no random",
    "effects, so no IIV is encoded; the paper reports no residual-error model",
    "(overall calibration R2 0.966), so residual error is fixed to zero.",
    sep = " "
  )
  reference <- paste(
    "Wang H, Liang X, Xu ZP, Crawford DHG, Liu X, Roberts MS (2016).",
    "A physiologically based kinetic model for elucidating the in vivo",
    "distribution of administered mesenchymal stem cells.",
    "Sci Rep 6:22293. doi:10.1038/srep22293. PMCID PMC4770280.",
    "MSC-specific parameters (partition coefficient P, arrest, release and",
    "depletion rate constants): Table 1.",
    "Physiological parameters (body weight, cardiac output coefficient, organ",
    "blood-flow and volume fractions, vascular blood fractions): Supplementary",
    "Table S1, mouse column.",
    "Per-organ mass-balance differential equations: Supplementary Information,",
    "'Mass balance equations' (the as-run form; the arterial-blood inflow uses",
    "the lung venous-leaving concentration CV_lung/P_lung, which is the only",
    "reading that conserves mass and reproduces Figure 3 -- see the vignette",
    "Errata).",
    "No erratum or corrigendum was located for this article.",
    sep = " "
  )
  vignette <- "Wang_2016_msc"

  # The intravenous bolus enters the venous blood pool, not a state named
  # depot or central, so buildModelDb()'s two-name heuristic cannot infer the
  # dosing compartment; declare it explicitly.
  dosing <- "venous"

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

  # Concentrations are expressed per kg of tissue/blood (Methods: 'all
  # concentrations were normalized to the number of MSCs per kg of organ'). The
  # ODE states are cell amounts and the compartment volumes are in L, so an
  # amount/volume quotient is cells/L; a tissue density of 1 kg/L is assumed so
  # cells/L is read as cells/kg (standard PBPK soft-tissue assumption).
  compartmentData <- list(
    venous = list(analyte = "GFP-labelled MSCs", units = "cells", specimen = "whole blood", verified = TRUE),
    arterial = list(analyte = "GFP-labelled MSCs", units = "cells", specimen = "whole blood", verified = TRUE),
    vp_lung = list(analyte = "GFP-labelled MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    is_lung = list(analyte = "GFP-labelled MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    vp_liver = list(analyte = "GFP-labelled MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    is_liver = list(analyte = "GFP-labelled MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    vp_spleen = list(analyte = "GFP-labelled MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    is_spleen = list(analyte = "GFP-labelled MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    vp_kidney = list(analyte = "GFP-labelled MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    is_kidney = list(analyte = "GFP-labelled MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    vp_heart = list(analyte = "GFP-labelled MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    is_heart = list(analyte = "GFP-labelled MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    vp_remainder = list(analyte = "GFP-labelled MSCs", units = "cells", specimen = "tissue", verified = TRUE),
    is_remainder = list(analyte = "GFP-labelled MSCs", units = "cells", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "mouse (BALB/c nude; GFP-transgenic C57BL/6 donor MSCs)",
    n_subjects = 5L,
    n_studies = 1L,
    age_range = "20 weeks (recipient male BALB/c nude mice)",
    weight_range = "0.02 kg (nominal body weight, Table S1 mouse column)",
    sex_female_pct = 0,
    disease_state = "healthy recipients (donor MSCs at passage 8-12, ~20 um diameter)",
    dose_range = "single intravenous tail-vein injection of 5e5 MSCs in 150 uL",
    regions = "Australia (University of Queensland)",
    notes = paste(
      "GFP-MSCs isolated from ubiquitin-GFP transgenic C57BL/6 mice were",
      "intravenously injected into 20-week-old male BALB/c nude mice; n = 5",
      "mice were sacrificed at each of 5 min, 15 min, 1, 3, 10 and 20 h and",
      "MSC counts in blood, lung, liver, spleen, kidney and heart were measured",
      "by flow cytometry. The model is a naive-pooled deterministic fit (no IIV,",
      "no residual-error model reported); overall calibration R2 = 0.966",
      "(Figure S3). About 28% of injected MSCs are predicted to survive at 24 h."
    )
  )

  ini({
    # ================================================================
    # Physiological parameters -- Supplementary Table S1, mouse column.
    # All are literature-fixed anatomical/physiological constants.
    # ================================================================
    bw <- fixed(0.02)
    label("Body weight (kg)") # Table S1 mouse
    # Cardiac output coefficient: CO = co_c * bw^0.75.
    co_c <- fixed(16.5)
    label("Cardiac output coefficient (L/h/kg^0.75)") # Table S1 mouse

    # Organ blood flows as fraction of cardiac output (lung receives the full
    # cardiac output = 1.00; rest-of-body is the balance so the fractions sum to
    # 1.0, matching venous return into the lung).
    fq_liver <- fixed(0.161)
    label("Fraction of cardiac output to liver (unitless)") # Table S1 mouse
    fq_spleen <- fixed(0.011)
    label("Fraction of cardiac output to spleen (unitless)") # Table S1 mouse
    fq_kidney <- fixed(0.091)
    label("Fraction of cardiac output to kidney (unitless)") # Table S1 mouse
    fq_heart <- fixed(0.035)
    label("Fraction of cardiac output to heart (unitless)") # Table S1 mouse

    # Organ volumes as fraction of body weight (rest-of-body is the balance).
    fvol_lung <- fixed(0.007)
    label("Lung volume as a fraction of body weight (unitless)") # Table S1 mouse
    fvol_liver <- fixed(0.055)
    label("Liver volume as a fraction of body weight (unitless)") # Table S1 mouse
    fvol_spleen <- fixed(0.005)
    label("Spleen volume as a fraction of body weight (unitless)") # Table S1 mouse
    fvol_kidney <- fixed(0.0017)
    label("Kidney volume as a fraction of body weight (unitless)") # Table S1 mouse
    fvol_heart <- fixed(0.004)
    label("Heart volume as a fraction of body weight (unitless)") # Table S1 mouse
    fvol_blood <- fixed(0.0085)
    label("Blood volume as a fraction of body weight (unitless)") # Table S1 mouse

    # Volume fraction of blood within each organ (its vascular space).
    fvasc_lung <- fixed(0.50)
    label("Vascular blood fraction of lung volume (unitless)") # Table S1 mouse
    fb_liver <- fixed(0.31)
    label("Vascular blood fraction of liver volume (unitless)") # Table S1 mouse
    fb_spleen <- fixed(0.17)
    label("Vascular blood fraction of spleen volume (unitless)") # Table S1 mouse
    fb_kidney <- fixed(0.24)
    label("Vascular blood fraction of kidney volume (unitless)") # Table S1 mouse
    fb_heart <- fixed(0.26)
    label("Vascular blood fraction of heart volume (unitless)") # Table S1 mouse
    fb_rest <- fixed(0.04)
    label("Vascular blood fraction of rest-of-body volume (unitless)") # Table S1 mouse

    # Arterial fraction of total blood volume. The paper tabulates only the
    # total blood volume; the arterial/venous split is the standard PBPK 1/3
    # arterial : 2/3 venous (see vignette Errata). The organ profiles are
    # insensitive to this split.
    fart <- fixed(0.3333333)
    label("Arterial fraction of total blood volume (unitless)") # assumed, see Errata

    # ================================================================
    # MSC-specific parameters -- Table 1 (estimated by curve fitting).
    # ================================================================
    # Partition coefficients P relate the vascular concentration to the
    # venous-leaving concentration (CV = CV_organ / P).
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

    # Residual error. The paper reports no residual-error model (deterministic
    # Berkeley Madonna curve fit), so each output SD is fixed to zero.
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

    # Vascular sub-volumes (blood within each organ) and arterial/venous blood.
    vvlu <- vlu * fvasc_lung
    vvli <- vli * fb_liver
    vvsp <- vsp * fb_spleen
    vvki <- vki * fb_kidney
    vvhe <- vhe * fb_heart
    vvrest <- vrest * fb_rest
    va <- fart * vbl
    vvb <- (1 - fart) * vbl

    # ---- Concentrations ----
    # Blood pools.
    cvb <- venous / vvb
    ca <- arterial / va
    # Venous-leaving concentration of each organ = vascular concentration / P.
    cv_lung <- (vp_lung / vvlu) / p_lung
    cv_liver <- (vp_liver / vvli) / p_liver
    cv_spleen <- (vp_spleen / vvsp) / p_spleen
    cv_kidney <- (vp_kidney / vvki) / p_kidney
    cv_heart <- (vp_heart / vvhe) / p_heart
    cv_rest <- (vp_remainder / vvrest) / p_rest

    # ---- Mass-balance ODEs (Supplementary Information) ----
    # Venous blood receives the venous-leaving flows of liver (which carries the
    # combined liver+spleen flow, spleen draining via the portal route), kidney,
    # heart and rest-of-body; it is drained by the full cardiac output into the
    # lung and loses cells by blood depletion.
    d/dt(venous) <- (ql + qs) * cv_liver + qk * cv_kidney +
      qh * cv_heart + qrest * cv_rest -
      qlu * cvb - kdep_blood * venous
    # Arterial blood is fed by the lung venous-leaving concentration and drained
    # to the organs at the full cardiac output.
    d/dt(arterial) <- qlu * cv_lung - qlu * ca

    # Lung: inflow from venous blood, outflow to arterial.
    d/dt(vp_lung) <- qlu * cvb - qlu * cv_lung -
      karrest_lung * vp_lung + krelease_lung * is_lung
    d/dt(is_lung) <- karrest_lung * vp_lung -
      krelease_lung * is_lung - kdep_lung * is_lung

    # Liver: hepatic-artery inflow ql*ca plus portal (spleen) inflow
    # qs*cv_spleen; combined outflow (ql+qs)*cv_liver.
    d/dt(vp_liver) <- ql * ca + qs * cv_spleen - (ql + qs) * cv_liver -
      karrest_liver * vp_liver + krelease_liver * is_liver
    d/dt(is_liver) <- karrest_liver * vp_liver -
      krelease_liver * is_liver - kdep_liver * is_liver

    # Spleen: arterial inflow, outflow drains into the liver.
    d/dt(vp_spleen) <- qs * (ca - cv_spleen) -
      karrest_spleen * vp_spleen + krelease_spleen * is_spleen
    d/dt(is_spleen) <- karrest_spleen * vp_spleen -
      krelease_spleen * is_spleen - kdep_spleen * is_spleen

    # Kidney.
    d/dt(vp_kidney) <- qk * (ca - cv_kidney) -
      karrest_kidney * vp_kidney + krelease_kidney * is_kidney
    d/dt(is_kidney) <- karrest_kidney * vp_kidney -
      krelease_kidney * is_kidney - kdep_kidney * is_kidney

    # Heart.
    d/dt(vp_heart) <- qh * (ca - cv_heart) -
      karrest_heart * vp_heart + krelease_heart * is_heart
    d/dt(is_heart) <- karrest_heart * vp_heart -
      krelease_heart * is_heart - kdep_heart * is_heart

    # Rest of body.
    d/dt(vp_remainder) <- qrest * (ca - cv_rest) -
      karrest_rest * vp_remainder + krelease_rest * is_remainder
    d/dt(is_remainder) <- karrest_rest * vp_remainder -
      krelease_rest * is_remainder - kdep_rest * is_remainder

    # ---- Observations (cells/kg; tissue density 1 kg/L) ----
    # Organs were excised whole, so the measured value is the total organ
    # content (vascular + arrested) over the organ volume. Blood is the venous
    # concentration.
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
