Zheng_2012_cocaine <- function() {
  description <- paste(
    "Mechanistic PK (plasma + brain striatum, Michaelis-Menten BChE",
    "elimination). Two-compartment cocaine model in human linking plasma and",
    "brain (striatum) concentrations, used to evaluate plasma",
    "cocaine-metabolizing enzyme (cocaine hydrolase / esterase) therapies."
  )
  reference <- paste(
    "Zheng F, Zhan CG. Modeling of pharmacokinetics of cocaine in human",
    "reveals the feasibility for development of enzyme therapies for drugs of",
    "abuse. PLoS Comput Biol. 2012;8(7):e1002610.",
    "doi:10.1371/journal.pcbi.1002610. PMID: 22844238; PMCID: PMC3406004."
  )
  vignette <- "Zheng_2012_cocaine"

  # The model equations (Eqs. 1-2) are written in CONCENTRATION, not amount:
  # each state holds a cocaine concentration in uM and time is in min. The
  # "dose" is the initial plasma cocaine concentration x1(0) (uM); a bolus of
  # amt = x1(0) into `central` sets the plasma concentration at t = 0 (brain
  # starts at 0). This is how the paper parameterises every simulation
  # (Table 1 uses x1(0) = 1, 5, 50, 100, 200 uM; the base-case fit uses
  # x1(0) = 3.1e-3 uM from ~11 ug [11C]cocaine divided by Vp).
  paper_specific_parameters <- c("conc_enz")
  units <- list(time = "min", dosing = "uM", concentration = "uM")

  # Cocaine enters the plasma (central) compartment as an initial concentration.
  dosing <- "central"

  population <- list(
    species = "human",
    disease_state = paste(
      "Deterministic single-profile model fitted to human PET data for",
      "[11C]cocaine uptake/clearance in the corpus striatum and relative",
      "plasma cocaine (Fowler et al., reference 37 of the paper)."
    ),
    dose_range = paste(
      "Driven by the initial plasma cocaine concentration x1(0): 3.1e-3 uM for",
      "the base-case PET fit (~11 ug [11C]cocaine); 1-200 uM spanning commonly",
      "abused (1-5 uM) through overdose/lethal (3-200 uM) exposures evaluated",
      "in Table 1."
    ),
    notes = paste(
      "No IIV and no residual error: a mechanistic, typical-value model fitted",
      "by least squares (ADAPT II and an in-house MATLAB integrator), not a",
      "population mixed-effects model. kcat, Km and the enzyme active-site",
      "concentration [E] are held at in vitro / literature values (wild-type",
      "human butyrylcholinesterase, BChE); Vp, Vb, Kpb and Kbp were optimised",
      "against the PET data. The enzyme constants (kcat, km) can be switched to",
      "any cocaine-metabolizing enzyme (CocE, CocH1, CocH2, CocH3; see the",
      "vignette and Table 1) and [E] to 0.035 uM (physiologic) or 0.5 uM",
      "(gene-therapy target). AUC2inf/AUC1inf ~ Kpb/Kbp ~ 1.1, consistent with",
      "the reported 1.02-1.38 brain:plasma AUC ratio."
    )
  )

  # What each ODE state holds, in what units, in what biological matrix.
  # Checked against Zheng 2012 Figure 1, Eqs. 1-2 and Table S1.
  compartmentData <- list(
    central = list(analyte = "cocaine", units = "uM", specimen = "plasma", verified = TRUE),
    brain_striatum = list(analyte = "cocaine", units = "uM", specimen = "tissue", verified = TRUE)
  )

  ini({
    # Enzyme constants: wild-type human BChE, held fixed from in vitro assays
    # and the physiologic plasma reference range (Results, "Model parameters").
    kcat <- fixed(4.1); label("Catalytic rate constant of BChE for cocaine (1/min)") # Results: kcat = 4.1 /min (wtBChE, ref 21)
    km <- fixed(4.5); label("Michaelis-Menten constant of BChE for cocaine (uM)") # Results: KM = 4.5 uM (wtBChE, ref 21)
    conc_enz <- fixed(0.035); label("Plasma BChE active-site concentration [E] (uM)") # Results: [E] = 0.035 uM (median of 4.6-14 KU/L range, ref 51)

    # Disposition parameters optimised against the PET data (Results, "Model
    # parameters"): Vb, Vp, Kpb, Kbp. Log-transformed as positive fitted
    # quantities; the model has no IIV, so these are typical-value point fits.
    lvc <- log(11.89); label("Effective plasma (central) volume Vp (L)") # Results: Vp = 11.89 L (fitted)
    lv_brain_striatum <- log(0.3292); label("Effective brain (striatum) volume Vb (L)") # Results: Vb = 0.3292 L (fitted)
    lk_central_brain_striatum <- log(0.01898); label("Cocaine diffusion rate constant, plasma to brain (1/min)") # Results: Kpb = 0.01898 /min (fitted)
    lk_brain_striatum_central <- log(0.01780); label("Cocaine diffusion rate constant, brain to plasma (1/min)") # Results: Kbp = 0.01780 /min (fitted)
  })
  model({
    vc <- exp(lvc)
    v_brain_striatum <- exp(lv_brain_striatum)
    k_central_brain_striatum <- exp(lk_central_brain_striatum)
    k_brain_striatum_central <- exp(lk_brain_striatum_central)
    # Maximum enzymatic velocity Vmax = kcat * [E] (uM/min); Methods.
    vmax <- kcat * conc_enz
    # Eq. 1: plasma cocaine, with Michaelis-Menten BChE elimination.
    d/dt(central) <- -(vmax / (km + central) + k_central_brain_striatum) * central + k_brain_striatum_central * brain_striatum
    # Eq. 2: brain (striatum) cocaine; the Vp/Vb factor converts the plasma
    # diffusive flux into the (smaller) brain volume.
    d/dt(brain_striatum) <- (vc / v_brain_striatum) * (k_central_brain_striatum * central - k_brain_striatum_central * brain_striatum)
    Cc <- central # plasma cocaine concentration (uM)
    Cbrain_striatum <- brain_striatum # brain (striatum) cocaine concentration (uM)
  })
}
