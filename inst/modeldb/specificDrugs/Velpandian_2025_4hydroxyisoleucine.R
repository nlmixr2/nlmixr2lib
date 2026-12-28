Velpandian_2025_4hydroxyisoleucine <- function() {
  description <- paste(
    "Two-compartment oral pharmacokinetic model for 4-hydroxyisoleucine",
    "(4-HIL), the insulinotropic amino acid of fenugreek seed, in healthy",
    "adult volunteers given a single 150 mg dose as a standardised fenugreek",
    "seed extract tablet (Velpandian 2025). The authors fitted the model in",
    "PKsolver 2.0 and used its parameters to simulate 150 mg three times",
    "daily, 225 mg twice daily and 450 mg once daily for one week in",
    "ModVizPOP. CL/F, Vc/F, Q/F and Vp/F are the Table 2 values; the",
    "absorption rate constant is not printed and was back-solved by the",
    "maintainers from the central-compartment peaks of the paper's Figure 2",
    "simulations (ka = 1.8 /h). The paper reports no population variance",
    "components and no residual-error model, so this is a typical-value",
    "model with the residual error fixed at zero. Ct is the peripheral",
    "(tissue) compartment concentration that the paper plots against the",
    "in-vitro mean EC50 of 1.5 ug/mL; no concentration-effect model was",
    "fitted.",
    sep = " "
  )
  reference <- paste(
    "Velpandian T, Gowtham L, Nath M, Tuli A, Sharma G, Halder N. (2025).",
    "Human oral pharmacokinetics of 4-hydroxy isoleucine and dosage",
    "simulation studies for predicting its pharmacodynamics in diabetes.",
    "Indian J Pharmacol 57(4):247-253. doi:10.4103/ijp.ijp_736_23.",
    sep = " "
  )
  vignette <- "Velpandian_2025_4hydroxyisoleucine"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "4-hydroxyisoleucine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "4-hydroxyisoleucine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "4-hydroxyisoleucine",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  # Body weight appears in the demographics and in the simulation design,
  # but no parameter is scaled by it.
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Table 2 reports 61.25 +/- 7.79 kg for the 12 volunteers and the",
        "ModVizPOP simulations used 1000 subjects of 60 kg (Methods), but",
        "all Table 2 parameters are absolute apparent values (L, L/h) with",
        "no weight term."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "29.16 +/- 4.23 years (mean +/- SD; young adults)",
    weight_range = "61.25 +/- 7.79 kg (mean +/- SD)",
    height = "1.66 +/- 0.08 m (mean +/- SD)",
    bmi = "22.05 +/- 2.00 kg/m^2 (mean +/- SD; all within the WHO healthy range)",
    sex_female_pct = 41.66,
    race_ethnicity = "Not reported (single-centre study, New Delhi, India)",
    disease_state = "Healthy volunteers (normoglycaemic; baseline fasting blood glucose 101.33 +/- 6.31 mg/dL)",
    dose_range = paste(
      "Single oral dose of one Promilin fenugreek seed extract tablet",
      "(150 mg 4-HIL in 500 mg extract) with 250 mL water, fasting;",
      "simulated regimens 150 mg TID, 225 mg BID and 450 mg QD for 1 week."
    ),
    route = "oral",
    regions = "India (All India Institute of Medical Sciences, New Delhi)",
    sampling = paste(
      "Capillary (finger-prick) plasma at baseline and 0.25, 0.5, 1, 2, 3,",
      "4, 6, 8, 12 and 24 h; LC-MS/MS (HILIC) assay."
    ),
    notes = paste(
      "Table 2 parameters are the mean +/- SD of the PKsolver two-compartment",
      "fits; PKsolver is not a nonlinear mixed-effects program, so no",
      "population variances or residual error were estimated. The",
      "Figure 1d predicted curve is a separate PKsolver fit whose parameters",
      "are not printed (see vignette)."
    )
  )

  ini({
    # Back-solved by the maintainers (not printed in the paper). The
    # Table 2 footnote defines 'Ka=Absorption constant' but the table has
    # no Ka row. With the four Table 2 disposition values below, ka was
    # chosen by log-scale least squares on the median-line peaks of
    # Figure 2a, 2c and 2e (first-dose and day-7 peaks of 150 mg TID,
    # 225 mg BID and 450 mg QD, digitised from the published JPEG): best
    # ka = 1.80 /h; single-peak solutions span 1.68-2.02 /h. The Figure 1d
    # predicted peak (2.22 ug/mL) gives ka ~ 1.7 /h with the same values.
    lka <- fixed(log(1.8))
    label("Absorption rate constant ka, back-solved from Figure 2 (1/h)")

    lcl <- log(8.7)
    label("Apparent clearance CL/F (L/h)") # Table 2 'CL/F, mg (ug/mL) h' = 8.7 +/- 2.6

    lvc <- log(34.6)
    label("Apparent central volume Vc/F (L)") # Table 2 'Vd/F, mg (ug/mL)' = 34.6 +/- 11.5

    lq <- log(20.3)
    label("Apparent intercompartmental clearance Q/F (L/h)") # Table 2 'CL2/F, mg (ug/mL) h' = 20.3 +/- 187.9

    lvp <- log(105.5)
    label("Apparent peripheral volume Vp/F (L)") # Table 2 'Vd2/F, mg (ug/mL)' = 105.5 +/- 187.9

    # No residual-error model is reported (individual PKsolver fits); fixed
    # at zero rather than invented. See the vignette Errata.
    propSd <- fixed(0)
    label("Proportional residual SD; zero, not reported by the source (fraction)")
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Doses in mg and volumes in L, so amount / volume is mg/L = ug/mL.
    # Ct is the peripheral (tissue) concentration of Figure 2b, 2d and 2f.
    Cc <- central / vc
    Ct <- peripheral1 / vp
    Cc ~ prop(propSd)
  })
}
