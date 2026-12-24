Wu_2026_liposome_rat <- function() {
  description <- paste(
    "Preclinical (rat). Plasma-skin two-compartment distribution model of a PEGylated stealth",
    "liposome (sLip, HSPC/cholesterol/mPEG2000-DSPE; the DiD-tracked carrier of Doxil-like",
    "liposomal doxorubicin) in Sprague-Dawley rats (Wu 2026). The central compartment is plasma (C1)",
    "and the peripheral compartment is skin (C2), both modeled in mg/mL (equal-volume mammillary form;",
    "the paper's Fig. 5 relabels the skin axis as ug/g, numerically C2 x 1000 at unit tissue density);",
    "first-order constants k12",
    "(plasma to skin), k21 (skin to plasma) and ke (plasma elimination, lumping hepatic-splenic MPS",
    "clearance) were fit by nonlinear least squares to the mean plasma and skin levels after a single",
    "intravenous dose of 25 mg HSPC/kg. Parameters are given separately for anti-PEG-IgM-stimulated",
    "(ADA-positive) and naive control (ADA-negative) rats; ADA_POS selects the stratum. In the",
    "stimulated rat a large k21 reverses skin accumulation (strong complement-driven hepatic-splenic",
    "sequestration), the opposite of the mouse. Deterministic typical-value fit: the paper reports no",
    "between-animal variability or residual error.",
    sep = " "
  )
  reference <- paste(
    "Wu E, Ding T, Yu Y, Liu M, Qian J, Zhan C.",
    "Effects of anti-PEG antibodies on extravascular transport of stealth liposome:",
    "A study on interspecies differences.",
    "Acta Pharm Sin B. 2026. doi:10.1016/j.apsb.2026.03.027.",
    sep = " "
  )
  vignette <- "Wu_2026_stealth_liposome_skin"
  units <- list(time = "h", dosing = "mg/mL", concentration = "mg/mL")

  covariateData <- list(
    ADA_POS = list(
      description = "Anti-PEG IgM stimulation status (1 = stimulated/ADA-positive, 0 = naive control/ADA-negative)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Here the anti-drug/anti-carrier antibody is anti-PEG IgM against the PEGylated liposome,",
        "induced by prior intravenous exposure to 2.5 mg HSPC/kg blank sLip 5 days before dosing",
        "(mean titer 1:6983, Fig. 3B); naive animals are ADA-negative. Not a measured per-record",
        "column in the paper: it indexes the stimulated vs control fit of Table 1."
      ),
      source_name = "(stimulated vs control group; anti-PEG IgM positivity)"
    )
  )

  compartmentData <- list(
    central = list(analyte = "stealth liposome (sLip, HSPC)", units = "mg/mL", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "stealth liposome (sLip, HSPC)", units = "mg/mL", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 3L,
    n_studies = 1L,
    disease_state = "Healthy adult male Sprague-Dawley rats (preclinical liposome biodistribution)",
    dose_range = "Single 25 mg HSPC/kg sLip intravenous dose; anti-PEG IgM induced by 2.5 mg HSPC/kg blank sLip 5 days prior",
    regions = "China (Fudan University)",
    notes = paste(
      "n = 3 rats per time point (1, 4, 24 h). Plasma (C1) and skin (C2, averaged over ear, paw and",
      "dorsal skin) sLip levels were quantified by DiD/IVIS fluorescence and the mean profiles fit by",
      "lsqcurvefit in MATLAB (Results 'Establishment of plasma-skin two-compartment model'; Fig. 5;",
      "Table 1)."
    )
  )

  ini({
    # Deterministic lsqcurvefit point estimates from Table 1 (rat rows); no IIV or residual error reported.
    # ADA-positive = stimulated ('Rat sti.'); ADA-negative = control ('Rat con.').
    lk12_ada_pos <- log(0.002996899531); label("Plasma-to-skin transfer rate constant, stimulated (1/h)") # Table 1 'Rat sti.' k12 = 0.002996899531
    lk12_ada_neg <- log(0.000689893746); label("Plasma-to-skin transfer rate constant, control (1/h)") # Table 1 'Rat con.' k12 = 0.000689893746
    lk21_ada_pos <- log(0.303776964755); label("Skin-to-plasma transfer rate constant, stimulated (1/h)") # Table 1 'Rat sti.' k21 = 0.303776964755
    lk21_ada_neg <- log(0.000000117012); label("Skin-to-plasma transfer rate constant, control (1/h)") # Table 1 'Rat con.' k21 = 0.000000117012 (effectively zero backflux)
    lkel_ada_pos <- log(0.399914047460); label("Plasma elimination rate constant, stimulated (1/h)") # Table 1 'Rat sti.' ke = 0.399914047460
    lkel_ada_neg <- log(0.048635109940); label("Plasma elimination rate constant, control (1/h)") # Table 1 'Rat con.' ke = 0.048635109940
  })

  model({
    # ADA_POS (anti-PEG IgM stimulation) selects the stimulated or control stratum.
    k12 <- exp(lk12_ada_neg * (1 - ADA_POS) + lk12_ada_pos * ADA_POS)
    k21 <- exp(lk21_ada_neg * (1 - ADA_POS) + lk21_ada_pos * ADA_POS)
    kel <- exp(lkel_ada_neg * (1 - ADA_POS) + lkel_ada_pos * ADA_POS)

    # Eqs. (3)-(4): dC1/dt = -k12*C1 + k21*C2 - ke*C1; dC2/dt = k12*C1 - k21*C2.
    # Equal-volume mammillary form: states hold concentrations in mg/mL (X0 dosed
    # into central as C1(0)); the only loss is kel from plasma.
    d/dt(central) <- -k12 * central + k21 * peripheral1 - kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central # plasma sLip concentration C1 (mg/mL)
    Cskin <- peripheral1 # skin sLip concentration C2 (mg/mL); Fig. 5 plots this x1000 as ug/g
  })
}
