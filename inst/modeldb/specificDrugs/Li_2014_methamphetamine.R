Li_2014_methamphetamine <- function() {
  description <- paste(
    "Preclinical (rabbit). Two-compartment toxicokinetic model with first-order",
    "absorption for methamphetamine after a single 15 mg/kg intragastric dose,",
    "administered alone (reference condition). Typical-value WinNonlin compartmental",
    "fit; no population random effects were reported"
  )
  reference <- paste(
    "Li L, Wang Q, Liu S, Zhang Y, Liu F, Li X, et al.",
    "Effects of Ethanol on the Toxicokinetics of Methamphetamine in Rabbits.",
    "Iran J Pharm Res. 2014;13(1):329-337. PMID:24734088; PMCID:PMC3985250."
  )
  vignette <- "Li_2014_methamphetamine_ethanol_toxicokinetics"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "methamphetamine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "methamphetamine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "methamphetamine", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rabbit (white, male)",
    n_subjects = 8,
    n_studies = 1,
    weight_range = "2.0 +/- 0.1 kg",
    sex_female_pct = 0,
    disease_state = "healthy (methamphetamine toxicokinetics)",
    dose_range = "15 mg/kg methamphetamine hydrochloride (~30 mg total for a 2.0 kg rabbit), single intragastric dose",
    regions = "China (Hebei Medical University)",
    notes = paste(
      "MA-alone experimental group (n = 8). Plasma sampled at 0.5, 1, 1.5, 2, 2.5, 3,",
      "5, 8, 12, 16, 20, 24 and 30 h; GC-MS assay. Parameters are the mean of",
      "individual WinNonlin fits (Table 3). The paper tabulates V/F and CL per kg",
      "(L/kg, L/h/kg), but those numeric values reproduce the tabulated Cmax and",
      "AUC (and Figure 1) only when paired with the total 30 mg dose; i.e. they are",
      "effectively apparent absolute (per-animal) volumes/clearances. See the",
      "vignette Assumptions and deviations section."
    )
  )

  ini({
    # Structural parameters for the MA-alone group (Table 3, 'MA group').
    # The paper reports micro-constants (Ka, K10, K12, K21) and the apparent
    # volume V/F; Q and Vp are derived from them (see trailing comments). The
    # numeric values are tabulated per kg but are used here as apparent absolute
    # (per-animal) quantities paired with the 30 mg total dose (population notes).
    lka <- log(0.679)
    label("First-order absorption rate constant (1/h)")  # Table 3 'MA group' Ka = 0.679/h

    lcl <- log(3.653)
    label("Apparent oral clearance CL/F (L/h)")  # Table 3 'MA group' CL = 3.653 (tabulated L/h/kg; = K10*V/F = 0.435*8.399)

    lvc <- log(8.399)
    label("Apparent central volume V/F (L)")  # Table 3 'MA group' V/F(c) = 8.399 (tabulated L/kg)

    lq <- log(1.5286)
    label("Apparent intercompartmental clearance Q/F (L/h)")  # derived Q = K12*V/F = 0.182*8.399 = 1.5286 (Table 3 K12 = 0.182/h)

    lvp <- log(6.5606)
    label("Apparent peripheral volume Vp/F (L)")  # derived Vp = Q/K21 = 1.5286/0.233 = 6.5606 (Table 3 K21 = 0.233/h)

    # No population variability was reported (WinNonlin two-stage; the +/- in
    # Table 3 is the SD of individual estimates, not a fitted omega). The paper
    # reports no residual-error model either; the proportional error below is set
    # to the plasma MA assay precision (Table 2, intra-/inter-day RSD ~= 3-8%) so
    # the model is simulatable with realistic measurement noise. See the vignette
    # Assumptions and deviations section.
    propSd <- 0.05
    label("Proportional residual error, plasma MA (fraction)")  # Table 2 plasma MA assay precision (placeholder for unreported RUV)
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
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
