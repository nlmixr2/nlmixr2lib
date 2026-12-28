Coetzee_2012_meloxicam_calf <- function() {
  description <- paste(
    "Preclinical (Holstein calf).",
    "Two-compartment intravenous pharmacokinetic model for meloxicam in",
    "weaned Holstein calves given a single 0.5 mg/kg intravenous bolus",
    "immediately before scoop dehorning without local anaesthesia",
    "(Coetzee 2012), with the published log-log regression of the percent",
    "increase in plasma substance P from baseline on plasma meloxicam",
    "concentration as an algebraic output. The authors fitted each of the",
    "six treated calves separately in WinNonlin and published the mean and",
    "standard error of the individual estimates (Table 1); the packaged",
    "typical values are the Table 1 means of Vc, V2, CL and CLD2. Volumes",
    "and clearances are per kg body weight, so the dose is given in ug/kg",
    "and central/vc is ug/mL. No between-animal variability or residual",
    "error magnitude was estimated by the two-stage analysis, so none is",
    "carried and the proportional residual SD is fixed at zero.",
    sep = " "
  )
  reference <- paste(
    "Coetzee JF, Mosher RA, KuKanich B, Gehring R, Robert B, Reinbold JB,",
    "White BJ.",
    "Pharmacokinetics and effect of intravenous meloxicam in weaned Holstein",
    "calves following scoop dehorning without local anesthesia.",
    "BMC Vet Res. 2012;8:153.",
    "doi:10.1186/1746-6148-8-153.",
    sep = " "
  )
  vignette <- "Coetzee_2012_meloxicam_calf"

  # Table 1 reports volumes in mL/kg and clearances in mL/h/kg, so the dose is
  # carried per kg in ug/kg (0.5 mg/kg = 500 ug/kg). central/vc is then ug/mL,
  # the unit of the LC-MS/MS assay and of Figure 1.
  paper_specific_parameters <- c("sp_int", "sp_slope")
  units <- list(time = "h", dosing = "ug/kg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "meloxicam",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "meloxicam",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "cattle (Holstein calves, weaned steers)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "approximately 16-20 weeks",
    weight_range = "140-205 kg",
    sex_female_pct = 0,
    disease_state = paste(
      "Healthy weaned calves undergoing scoop (Barnes) dehorning with",
      "thermocautery and no local anaesthesia",
      sep = " "
    ),
    dose_range = paste(
      "Meloxicam 0.5 mg/kg single intravenous bolus (Metacam 5 mg/mL)",
      "through a jugular catheter less than 30 s before dehorning",
      sep = " "
    ),
    regions = "United States (Kansas State University; calves from south-west Kansas)",
    co_medication = paste(
      "On arrival, 19 days before the study: clostridial vaccine,",
      "tulathromycin 2.5 mg/kg SC, topical doramectin 500 ug/kg and",
      "amprolium 10 mg/kg PO for 5 days; heparin-saline catheter flushes",
      sep = " "
    ),
    notes = paste(
      "Twelve calves were randomised in weight-matched pairs to meloxicam or",
      "saline placebo (6 per group); only the six meloxicam calves",
      "contribute to the pharmacokinetic model. Blood was sampled before",
      "dosing and at 5, 10, 15, 20, 30 and 60 min and 6, 22, 30, 45 and",
      "52 h after dosing. Plasma meloxicam was assayed by LC-MS/MS (LOQ",
      "0.025 ug/mL). Substance P was measured in plasma by ELISA in both",
      "groups; the substance P regression uses the treated calves' paired",
      "meloxicam concentrations.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Disposition. Table 1, 'Mean plasma pharmacokinetic parameters for
    # meloxicam after IV administration at 0.5 mg/kg bodyweight determined
    # using a two-compartment model'. Each row is the arithmetic mean of six
    # individual WinNonlin fits, not a population estimate. The macro set
    # (Vc, V2, CL, CLD2) is used: it reproduces the Table 1 Vss exactly
    # (94.88 + 99.07 = 193.95 vs 193.94 mL/kg) and AUC and MRT within 7%
    # (Dose / CL = 75.3 vs 81.02 h*ug/mL; Vss / CL = 29.2 vs 31.24 h). The
    # micro-constant means (K10 0.075, K12 2.70, K21 2.20 1/h) with mean Vc
    # would put AUC 13% below Table 1 and are not used; see the vignette.
    # ------------------------------------------------------------------------
    lvc <- fixed(log(94.88))
    label("Central volume of distribution Vc (mL/kg)")
    # Table 1, row 'Vc' = 94.88 mL/kg (SE 9.04)

    lcl <- fixed(log(6.64))
    label("Total body clearance CL (mL/h/kg)")
    # Table 1, row 'CL' = 6.64 mL/h/kg (SE 0.76)

    lvp <- fixed(log(99.07))
    label("Peripheral volume of distribution V2 (mL/kg)")
    # Table 1, row 'V2' = 99.07 mL/kg (SE 7.85)

    lq <- fixed(log(225.18))
    label("Distributional (intercompartmental) clearance CLD2 (mL/h/kg)")
    # Table 1, row 'CLD2' = 225.18 mL/h/kg (SE 47.43)

    # ------------------------------------------------------------------------
    # Substance P regression. Results 'Substance P (SP)' and Figure 4:
    # 'Log SP% Change = 3.4475533 - 0.9440988*Log Meloxicam'. A post hoc
    # ordinary least-squares line through the treated calves' paired
    # observations (Methods 'Data analysis and statistics', last paragraph).
    # ------------------------------------------------------------------------
    sp_int <- fixed(3.4475533)
    label("Intercept of ln(percent change in substance P) on ln(meloxicam ug/mL) (unitless)")
    # Results 'Substance P (SP)' and Figure 4 legend: intercept 3.4475533

    sp_slope <- fixed(-0.9440988)
    label("Slope of ln(percent change in substance P) on ln(meloxicam ug/mL) (unitless)")
    # Results 'Substance P (SP)' and Figure 4 legend: slope -0.9440988

    # ------------------------------------------------------------------------
    # Residual error. The individual fits were run 'as previously described'
    # (Methods 'Pharmacokinetic analysis', citing references 15 and 47) with
    # no weighting scheme or residual variance reported, so a proportional
    # SD fixed at 0 is carried.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    vc <- exp(lvc)
    cl <- exp(lcl)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Classical two-compartment model with intravenous bolus into central
    # (Results 'Meloxicam pharmacokinetics'; Methods 'Pharmacokinetic
    # analysis').
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # ug/kg over mL/kg gives ug/mL.
    Cc <- central / vc

    # Percent increase in plasma substance P from the pre-dose baseline,
    # back-transformed from the natural-log regression of Figure 4. The
    # Figure 4 x-axis spans ln(0.3) to ln(5.8) with Cc in ug/mL (the axis
    # label says ng/mL, which the range rules out). Defined only where
    # meloxicam is present; zero before the first dose.
    substancepcfb <- 0
    if (Cc > 0) {
      substancepcfb <- exp(sp_int + sp_slope * log(Cc))
    }

    Cc ~ prop(propSd)
  })
}
