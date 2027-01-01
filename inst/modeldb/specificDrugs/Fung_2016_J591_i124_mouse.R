Fung_2016_J591_i124_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Non-linear saturable immunokinetic model of the 124I-radiolabelled",
    "humanized anti-PSMA monoclonal antibody J591 in subcutaneous LNCaP prostate-cancer",
    "xenografts, from serial small-animal PET up to 96 h post-injection and fitted with SAAM II.",
    "Plasma antibody (measured from a heart region of interest) is an exogenous forcing function;",
    "it binds free surface antigen through a non-linear, antigen-saturable association",
    "(rate = kon * [Ab]plasma * ([Ag]total - [Ab-Ag])), the surface Ab-Ag complex internalizes",
    "first-order, and the internalized radiolabel effluxes first-order from the cell (and thus the",
    "tumor). Reverse rates (dissociation from the surface and return of internalized antibody) are",
    "assumed negligible. Deterministic typical-value model (124I group, n = 7; no between-subject",
    "random effects or residual-error model reported). The 124I (non-residualizing) label effluxes",
    "about ninefold faster than the 89Zr form; see the companion Fung_2016_J591_zr89_mouse.",
    sep = " "
  )
  reference <- paste(
    "Fung EK, Cheal SM, Fareedy SB, Punzalan B, Beylergil V, Amir J, et al. (2016).",
    "Targeting of radiolabeled J591 antibody to PSMA-expressing tumors: optimization of imaging",
    "and therapy based on non-linear compartmental modeling. EJNMMI Res 6:7.",
    "doi:10.1186/s13550-016-0164-0.",
    sep = " "
  )
  vignette <- "Fung_2016_J591_PSMA_immunokinetics"

  # The surface Ab-Ag complex is the canonical drug-target `complex`; the internalized Ab-Ag pool
  # is a genuinely paper-mechanistic second complex state with no canonical role.
  paper_specific_compartments <- c("complex_internalized")

  paper_specific_parameters <- c("antigen_total", "f_vascular_tumor", "kefflux")
  units <- list(
    time = "h",
    dosing = "n/a (no exogenous dosing event; tumor uptake is driven by the plasma forcing function CP_J591_M)",
    concentration = "M (mol/L antibody-equivalent in the tumor region of interest)"
  )

  compartmentData <- list(
    complex = list(
      analyte = "124I-J591 / PSMA surface complex",
      units = "M",
      specimen = "tumor",
      verified = TRUE
    ),
    complex_internalized = list(
      analyte = "124I-J591 / PSMA internalized complex",
      units = "M",
      specimen = "tumor",
      verified = TRUE
    )
  )

  covariateData <- list(
    CP_J591_M = list(
      description = "Plasma free J591 antibody concentration time course (forcing function)",
      units = "M",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying error-free regressor; declared as linear(CP_J591_M) so rxode2 interpolates",
        "linearly between rows. Fung 2016, Compartmental modeling: 'The input function was measured",
        "directly from the serial PET images by drawing an ROI over the heart (i.e., the left",
        "ventricle).' The plasma antibody is assumed not depleted by tumor binding (one-way",
        "coupling). The per-animal heart-VOI curve is not tabulated in the paper in molar units, so",
        "users must supply the observed or an assumed plasma antibody profile through CP_J591_M in",
        "mol/L. Model binding, antigen and tumor states are all molar, matching the units of the",
        "fitted kon (M^-1 h^-1) and total antigen concentration (M).",
        sep = " "
      ),
      source_name = "[Ab]plasma / q1"
    )
  )

  population <- list(
    species = "mouse (athymic nude, male)",
    n_subjects = 7,
    n_studies = 1,
    age_range = "4-6 weeks old at receipt",
    weight_range = "not reported",
    sex_female_pct = 0,
    disease_state = "subcutaneous LNCaP human prostate-cancer xenograft (PSMA-positive)",
    dose_range = "single IV 124I-J591, carrier mass 45 or 180 ug (0.3 or 1.2 nmol); 171-267 uCi per animal",
    regions = "not reported",
    notes = paste(
      "Male athymic nude mice bearing established (100-700 mm3) subcutaneous LNCaP flank tumors,",
      "imaged by microPET at >=5 time points from 4 to 96 h after a single IV tail-vein injection",
      "of 124I-J591. The n = 7 kinetic group pools the 45 ug (n = 5) and 180 ug (n = 2) carrier-mass",
      "levels. LNCaP antigen density Bmax 600,000-800,000 sites/cell, in-vitro Kd 1.83 nM (ref 24).",
      sep = " "
    )
  )

  ini({
    # ===================== Non-linear saturable immunokinetic rate parameters =====================
    # Fung 2016 Results, 'Comparison of 89Zr- and 124I-J591 PET kinetic model parameter estimates'
    # (SAAM II fit, 124I group n = 7). All parameters are held fixed here because this packaged
    # model reproduces the published typical-value fit rather than re-estimating it. Natural scale
    # so each value source-traces directly to the printed estimate.

    # Antigen-antibody association rate constant (paper symbol 'ka'); named kon here to avoid the
    # reserved first-order absorption name. Enters the non-linear binding term
    # kon * CP_J591_M * (agtot - complex).
    kon <- fixed(7.0e7)
    label("J591/PSMA association rate constant (1/(M*h))") # Results: 124I ka = 7.0e7 +/- 1.5e7 M^-1 h^-1

    # Total surface PSMA antigen concentration presented at the tumor cell surface ([Ag]total,
    # i.e. Bmax). The free-antigen term (agtot - complex) saturates binding at high antibody dose.
    antigen_total <- fixed(1.3e-6)
    label("Total tumor PSMA antigen concentration (M)") # Results: 124I [Ag]total = 1.3 +/- 0.2 uM (consistent with in-vitro 1.00-1.33 uM, ref 24)

    # First-order internalization of the surface Ab-Ag complex into the cell (paper symbol
    # 'k(3,2)'). The parameter table prints '242 +/- 125 M^-1 h^-1' for 124I, but those units are
    # inconsistent with the first-order k(3,2)*complex structure of Fig 1; the paper's own
    # physically-stated rate is used instead (see vignette Errata).
    kint <- fixed(0.2)
    label("Surface -> internalized first-order internalization rate (1/h)") # Results/Abstract: '20 % of receptors internalized per hour' = 0.2/h (common to both tracers; not significantly different, 124I 242 vs 89Zr 270)

    # First-order efflux of internalized radiolabel out of the cell and thus the tumor (paper
    # symbol 'k(0,3)'). Not tabulated numerically; digitized from Fig 4 (bar chart, 124I vs 89Zr,
    # stated ~ninefold higher for 124I). 124I is non-residualizing, hence the fast efflux.
    kefflux <- fixed(0.0205)
    label("Internalized -> tumor-exit first-order efflux rate (1/h)") # Fig 4 (digitized): 124I efflux ~0.0205/h (~9x the 89Zr rate)

    # Fraction of plasma antibody activity contributing to the measured tumor ROI as a blood pool.
    f_vascular_tumor <- fixed(0.08)
    label("Tumor blood-pool fraction of plasma activity (unitless)") # Compartmental modeling: 'The blood component of the tumor activity is assumed to be 8 % of the measured plasma activity.'

    # Deterministic model: the paper reports no residual-error model for the compartmental fit
    # (Poisson-weighted least squares, RMSE 0.31-1.14 %ID/g for 124I). A small fixed proportional
    # SD is supplied only so the model carries a valid residual endpoint; it is not a fitted value.
    propSd <- fixed(0.1)
    label("Proportional residual SD on tumor concentration (fraction)") # not reported; nominal (see vignette Errata)
  })

  model({
    # Plasma free J591 antibody is an exogenous, error-free forcing function derived from the heart
    # VOI; the model does not describe plasma kinetics and the plasma pool is not depleted by tumor
    # binding. Supplied in mol/L at every row and linearly interpolated between rows.
    linear(CP_J591_M)

    # Fung 2016 Fig 1 (q2 surface complex, q3 internalized complex):
    #   plasma (CP) --kon*CP*(agtot-complex)--> complex --kint--> complex_internalized --kefflux--> out
    # Reverse rates k(1,2) (dissociation, ~0) and surface<-internal return are omitted per the
    # stated assumptions (negligible dissociation; internalized form not returned intact). The
    # association is non-linear and saturable: as surface antigen (agtot - complex) is consumed the
    # binding rate falls, which is what makes the targeting index dose-dependent.
    d/dt(complex) <- kon * CP_J591_M * (antigen_total - complex) - kint * complex
    d/dt(complex_internalized) <- kint * complex - kefflux * complex_internalized
    complex(0) <- 0
    complex_internalized(0) <- 0

    # Measured tumor ROI concentration = fixed blood-pool contribution (8 % of plasma) + surface
    # complex + internalized complex. This is the model's single concentration-like output, so it
    # carries the canonical name Cc (units$concentration = "M"); there is no plasma central
    # compartment in this tissue model.
    Cc <- f_vascular_tumor * CP_J591_M + complex + complex_internalized
    Cc ~ prop(propSd)
  })
}
