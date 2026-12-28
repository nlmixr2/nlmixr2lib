Wu_2026_liposome_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Plasma-skin two-compartment distribution model of a PEGylated stealth",
    "liposome (sLip, HSPC/cholesterol/mPEG2000-DSPE; the DiD-tracked carrier of Doxil-like",
    "liposomal doxorubicin) in ICR mice (Wu 2026). The central compartment is plasma (C1) and the",
    "peripheral compartment is skin (C2), both modeled in mg/mL (equal-volume mammillary form; the",
    "paper's Fig. 5 relabels the skin axis as ug/g, numerically C2 x 1000 at unit tissue density);",
    "first-order constants k12 (plasma to skin),",
    "k21 (skin to plasma) and ke (plasma elimination, lumping hepatic-splenic MPS clearance) were",
    "fit by nonlinear least squares to the mean plasma and skin levels after a single intravenous",
    "dose of 50 mg HSPC/kg. Parameters are given separately for anti-PEG-IgM-stimulated (ADA-positive)",
    "and naive control (ADA-negative) mice; ADA_POS selects the stratum. Deterministic typical-value",
    "fit: the paper reports no between-animal variability or residual error.",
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
        "induced by prior intravenous exposure to 5.0 mg HSPC/kg blank sLip 5 days before dosing",
        "(mean titer 1:1172, Fig. 2B); naive animals are ADA-negative. Not a measured per-record",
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
    species = "mouse (ICR)",
    n_subjects = 3L,
    n_studies = 1L,
    disease_state = "Healthy adult male ICR mice (preclinical liposome biodistribution)",
    dose_range = "Single 50 mg HSPC/kg sLip intravenous dose; anti-PEG IgM induced by 5.0 mg HSPC/kg blank sLip 5 days prior",
    regions = "China (Fudan University)",
    notes = paste(
      "n = 3 mice per time point (1, 4, 24 h). Plasma (C1) and skin (C2, averaged over ear, paw and",
      "dorsal skin) sLip levels were quantified by DiD/IVIS fluorescence and the mean profiles fit by",
      "lsqcurvefit in MATLAB (Results 'Establishment of plasma-skin two-compartment model'; Fig. 5;",
      "Table 1)."
    )
  )

  ini({
    # Deterministic lsqcurvefit point estimates from Table 1 (mouse rows); no IIV or residual error reported.
    # ADA-positive = stimulated ('Mice sti.'); ADA-negative = control ('Mice con.').
    lk12_ada_pos <- log(0.007992361524); label("Plasma-to-skin transfer rate constant, stimulated (1/h)") # Table 1 'Mice sti.' k12 = 0.007992361524
    lk12_ada_neg <- log(0.005275588220); label("Plasma-to-skin transfer rate constant, control (1/h)") # Table 1 'Mice con.' k12 = 0.005275588220
    lk21_ada_pos <- log(0.000000000547); label("Skin-to-plasma transfer rate constant, stimulated (1/h)") # Table 1 'Mice sti.' k21 = 0.000000000547 (effectively zero backflux)
    lk21_ada_neg <- log(0.000000000049); label("Skin-to-plasma transfer rate constant, control (1/h)") # Table 1 'Mice con.' k21 = 0.000000000049 (effectively zero backflux)
    lkel_ada_pos <- log(0.134957766612); label("Plasma elimination rate constant, stimulated (1/h)") # Table 1 'Mice sti.' ke = 0.134957766612
    lkel_ada_neg <- log(0.081776289965); label("Plasma elimination rate constant, control (1/h)") # Table 1 'Mice con.' ke = 0.081776289965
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
