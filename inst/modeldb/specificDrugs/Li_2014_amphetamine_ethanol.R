Li_2014_amphetamine_ethanol <- function() {
  description <- paste(
    "Preclinical (rabbit). Two-compartment toxicokinetic model with apparent",
    "first-order input for amphetamine, the active metabolite of methamphetamine,",
    "after a single 15 mg/kg intragastric methamphetamine dose co-administered with",
    "ethanol 3 g/kg. Versus the MA-alone fit, ethanol increased amphetamine exposure",
    "(higher AUC and Cmax). The metabolite plasma profile was fitted independently in",
    "WinNonlin as an oral two-compartment model; the apparent input rate 'Ka'",
    "represents metabolic formation and V/F, CL are apparent relative to the parent",
    "dose. Typical-value fit; no population random effects were reported"
  )
  reference <- paste(
    "Li L, Wang Q, Liu S, Zhang Y, Liu F, Li X, et al.",
    "Effects of Ethanol on the Toxicokinetics of Methamphetamine in Rabbits.",
    "Iran J Pharm Res. 2014;13(1):329-337. PMID:24734088; PMCID:PMC3985250."
  )
  vignette <- "Li_2014_methamphetamine_ethanol_toxicokinetics"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "amphetamine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "amphetamine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "amphetamine", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rabbit (white, male)",
    n_subjects = 8,
    n_studies = 1,
    weight_range = "2.0 +/- 0.1 kg",
    sex_female_pct = 0,
    disease_state = "healthy (methamphetamine toxicokinetics)",
    co_medication = "ethanol 3 g/kg, co-administered intragastrically",
    dose_range = "15 mg/kg methamphetamine hydrochloride (~30 mg total for a 2.0 kg rabbit) + ethanol 3 g/kg, single intragastric dose",
    regions = "China (Hebei Medical University)",
    notes = paste(
      "MA+EtOH experimental group (n = 8); amphetamine (AP) is the metabolite.",
      "Plasma AP sampled at 0.5, 1, 1.5, 2, 2.5, 3, 5, 8, 12, 16, 20, 24 and 30 h.",
      "Parameters are the mean of individual WinNonlin fits (Table 4). AP was never",
      "dosed; the authors fitted its plasma curve as an oral two-compartment model",
      "driven by the parent 30 mg dose, so V/F and CL are apparent relative to the",
      "parent dose and the input rate is a formation rate. See the vignette",
      "Assumptions and deviations section."
    )
  )

  ini({
    # Structural parameters for amphetamine, MA+EtOH group (Table 4, 'MA+EtOH group').
    # Micro-constants (Ka, K10, K12, K21) and apparent volume V/F are reported;
    # Q and Vp are derived. Values tabulated per kg but used as apparent absolute
    # quantities paired with the parent 30 mg total dose (population notes). The very
    # small K21 (0.021/h) gives a large apparent peripheral volume, as reported.
    lka <- log(0.259)
    label("Apparent first-order input (formation) rate constant (1/h)")  # Table 4 'MA+EtOH group' Ka = 0.259/h

    lcl <- log(2.298)
    label("Apparent oral clearance CL/F (L/h)")  # Table 4 'MA+EtOH group' CL = 2.298 (= K10*V/F = 0.078*29.362; P<0.05 vs MA alone)

    lvc <- log(29.362)
    label("Apparent central volume V/F (L)")  # Table 4 'MA+EtOH group' V/F(c) = 29.362 (P<0.01 vs MA alone)

    lq <- log(3.7583)
    label("Apparent intercompartmental clearance Q/F (L/h)")  # derived Q = K12*V/F = 0.128*29.362 = 3.7583 (Table 4 K12 = 0.128/h)

    lvp <- log(178.9684)
    label("Apparent peripheral volume Vp/F (L)")  # derived Vp = Q/K21 = 3.7583/0.021 = 178.9684 (Table 4 K21 = 0.021/h)

    # No population variability or residual-error model was reported. The
    # proportional error is set to the plasma AP assay precision (Table 2,
    # intra-/inter-day RSD ~= 4-7%) as a documented placeholder. See the vignette.
    propSd <- 0.05
    label("Proportional residual error, plasma AP (fraction)")  # Table 2 plasma AP assay precision (placeholder for unreported RUV)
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
