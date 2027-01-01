Chen_2017_atenolol_rat <- function() {
  description <- paste(
    "Preclinical (rat, male Sprague-Dawley). Integrated arterial-venous-brain",
    "microdialysis population PK model for S-atenolol (the active enantiomer),",
    "built to estimate blood-brain barrier permeability clearances (Chen 2017).",
    "The central space is split into an arterial compartment (sampled as total",
    "plasma) and a venous compartment (sampled as unbound venous microdialysate),",
    "assumed to share one unbound volume (VA = VV = V1/2) and to exchange at a",
    "clearance QAV; a peripheral compartment (Q, V2) completes the systemic model.",
    "A brain extracellular-fluid compartment is linked to the arterial compartment",
    "by an influx clearance CLin and an efflux clearance CLout = CLin / Kp,uu,brain,",
    "both expressed per gram brain. Three observations are predicted as the authors",
    "fitted them - total arterial plasma, uncorrected blood microdialysate",
    "(unbound venous x relative recovery) and uncorrected brain microdialysate",
    "(unbound brain ECF x relative recovery). The estimated Kp,uu,brain of 0.040 is",
    "far below unity, indicating active efflux of S-atenolol at the BBB. The plasma",
    "fraction unbound is fixed at 1 (no plasma binding) and the unbound brain volume",
    "of distribution at 0.686 mL/g brain."
  )
  reference <- paste(
    "Chen X, Loryan I, Payan M, Keep RF, Smith DE, Hammarlund-Udenaes M.",
    "Revisiting atenolol as a low passive permeability marker.",
    "Fluids Barriers CNS. 2017;14(1):30. doi:10.1186/s12987-017-0078-x."
  )
  vignette <- "Chen_2017_atenolol_rat"

  units <- list(time = "min", dosing = "ng", concentration = "ng/mL")
  dosing <- "arterial"

  # Brain weight scales the per-gram-brain BBB clearances (CLin, CLout) to the
  # whole-brain mass flux exchanged with the arterial compartment. The paper
  # reports CLin / CLout per gram brain and Vu,brain per gram brain but does not
  # state the brain weight used; 1.8 g is the standard adult Sprague-Dawley
  # value (~0.6% of a 250-310 g body weight, matching Chiang 2024). The brain
  # concentration prediction is independent of this value (both the brain influx
  # and the brain amount scale with it, so the ECF concentration cancels it), and
  # the plasma-brain exchange is < 0.3% of systemic clearance, so the choice is
  # immaterial. Declared paper-specific because it is a scaling constant, not a
  # canonical PK parameter.
  paper_specific_parameters <- c("w_brain")

  compartmentData <- list(
    arterial = list(analyte = "S-atenolol", units = "ng", specimen = "plasma", verified = TRUE),
    venous = list(analyte = "S-atenolol", units = "ng", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "S-atenolol", units = "ng", specimen = "tissue", verified = TRUE),
    ecf = list(analyte = "S-atenolol", units = "ng", specimen = "brain ISF", verified = TRUE)
  )

  population <- list(
    species = "rat (male Sprague-Dawley)",
    n_subjects = 13L,
    n_studies = 1L,
    weight_range = "250-310 g",
    disease_state = "healthy",
    dose_range = paste(
      "Group 1 (n = 9): S-atenolol 0.4 mg/min/kg i.v. for 15 min then",
      "0.182 mg/min/kg for 165 min. Group 2 (n = 4): S-atenolol 0.167 mg/min/kg",
      "i.v. constant infusion for 180 min."
    ),
    regions = "Sweden (Uppsala University)",
    notes = paste(
      "Microdialysis study: unbound S-atenolol sampled in brain striatal ECF and",
      "jugular-vein plasma, plus total arterial plasma. Relative recoveries",
      "determined by retrodialysis with atenolol-D7 as calibrator. Model developed",
      "in NONMEM 7.3.0 (FOCEI), adapted from the Uppsala integrated plasma-brain",
      "model for oxymorphone / oxycodone / DAMGO (refs 13, 19, 20). The central",
      "compartment is split into arterial (total-plasma sampling) and venous",
      "(microdialysis) halves with VA = VV = V1/2."
    )
  )

  ini({
    # ---- Systemic disposition (Table 1) ----
    lcl <- log(10.2)
    label("Systemic total clearance CL (mL/min)") # Table 1 CL = 10.2 (RSE 2.4%)
    lvc <- log(215)
    label("Total arterial and venous volume V1, with VA = VV = V1/2 (mL)") # Table 1 V1 = 215 (RSE 10.8%)
    lq <- log(5.56)
    label("Arterial-peripheral inter-compartmental clearance Q (mL/min)") # Table 1 Q = 5.56 (RSE 8.9%)
    lvp <- log(402)
    label("Peripheral volume V2 (mL)") # Table 1 V2 = 402 (RSE 4.8%)
    lq_arterial_venous <- log(15.4)
    label("Arterial-venous inter-compartmental clearance QAV (mL/min)") # Table 1 QAV = 15.4 (RSE 9.2%)

    # ---- Blood-brain barrier transport (Table 1; Eqs. 7-9) ----
    lcl_influx_brain <- log(0.017)
    label("Influx clearance into brain CLin, per gram brain (mL/min/g)") # Table 1 CLin = 17.0 uL/min/gbrain = 0.017 mL/min/g (RSE 48.8%)
    lkpuu_ecf <- log(0.040)
    label("Unbound brain-ECF-to-plasma partition Kp,uu,brain, CLout = CLin/Kp,uu,brain (unitless)") # Table 1 Kp,uu,brain = 0.040 (RSE 11.3%)

    # ---- Fixed structural constants (Table 1) ----
    fu <- fixed(1.0)
    label("Plasma fraction unbound fu,p (unitless)") # Table 1 fu,p = 1.0 Fixed
    lv_brain_unbound <- fixed(log(0.686))
    label("Unbound brain distribution volume Vu,brain, per gram brain (mL/g)") # Table 1 Vu,brain = 0.686 Fixed (Eq. 10)
    w_brain <- fixed(1.8)
    label("Rat brain weight scaling per-gram-brain BBB clearances to whole-brain flux (g)") # standard adult SD-rat brain weight; not in source (see file comment)

    # ---- Relative recoveries of the microdialysis probes (Table 1) ----
    lrr_md_blood <- log(0.499)
    label("Relative recovery of the venous (blood) microdialysis probe (fraction)") # Table 1 RECblood = 49.9% (RSE 3.5%)
    lrr_md_brain <- log(0.0673)
    label("Relative recovery of the brain-ECF microdialysis probe (fraction)") # Table 1 RECbrain = 6.73% (RSE 9.5%)

    # ---- Inter-individual variability (Table 1 IIV column, exponential model
    # Eq. 6; reported as CV%, so omega^2 = log(1 + CV^2) for a log-normal) ----
    etalcl ~ log(1 + 0.075^2) # Table 1 IIV CL = 7.5% (RSE 16.9%)
    etalvc ~ log(1 + 0.303^2) # Table 1 IIV V1 = 30.3% (RSE 28.4%)
    etalcl_influx_brain ~ log(1 + 1.342^2) # Table 1 IIV CLin = 134.2% (RSE 27.5%)
    etalkpuu_ecf ~ log(1 + 0.355^2) # Table 1 IIV Kp,uu,brain = 35.5% (RSE 18.0%)
    etalrr_md_blood ~ log(1 + 0.122^2) # Table 1 IIV RECblood = 12.2% (RSE 24.8%)
    etalrr_md_brain ~ log(1 + 0.279^2) # Table 1 IIV RECbrain = 27.9% (RSE 17.2%)

    # ---- Residual error. Table 1 reports the sigma estimates as VARIANCES
    # (table footnote: 'sigma variances of the proportional or additive residual
    # errors'), so the SD passed to prop()/add() is sqrt(variance). ----
    propSd <- sqrt(0.184)
    label("Total-plasma proportional residual SD (fraction)") # Table 1 sigma_proportional,plasma = 0.184 variance (RSE 20.3%)
    propSd_Cmd_blood <- sqrt(0.112)
    label("Blood-microdialysate proportional residual SD (fraction)") # Table 1 sigma_proportional,blood = 0.112 variance (RSE 8.8%)
    propSd_Cmd_brain <- sqrt(0.0741)
    label("Brain-microdialysate proportional residual SD (fraction)") # Table 1 sigma_proportional,brain = 0.0741 variance (RSE 12.3%)
    addSd_Cmd_brain <- sqrt(0.22)
    label("Brain-microdialysate additive residual SD (ng/mL)") # Table 1 sigma_additive,brain = 0.22 variance (RSE 20.2%)
  })

  model({
    # Individual parameters
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    qav <- exp(lq_arterial_venous)
    v_brain_unbound <- exp(lv_brain_unbound)
    cl_influx_brain <- exp(lcl_influx_brain + etalcl_influx_brain) # mL/min/g brain
    kpuu <- exp(lkpuu_ecf + etalkpuu_ecf)
    clout <- cl_influx_brain / kpuu # mL/min/g brain (Eq. 8)
    rr_md_blood <- exp(lrr_md_blood + etalrr_md_blood)
    rr_md_brain <- exp(lrr_md_brain + etalrr_md_brain)

    # Split central: arterial and venous share one unbound volume (VA = VV = V1/2)
    va <- vc / 2
    vv <- vc / 2

    # Whole-brain BBB clearances (per-gram-brain value x brain weight)
    clin_abs <- cl_influx_brain * w_brain # mL/min
    clout_abs <- clout * w_brain # mL/min

    # Unbound concentrations. The arterial and venous compartments carry unbound
    # drug; total plasma = unbound / fu,p (fu,p fixed at 1). The ecf compartment
    # carries whole-brain amount; Cu,ECF = amount / (Vu,brain x brain weight).
    Cc_unbound <- arterial / va
    c_venous_unbound <- venous / vv
    c_peripheral1_unbound <- peripheral1 / vp
    c_ecf_unbound <- ecf / (v_brain_unbound * w_brain)

    # Dose enters the arterial compartment (Fig. 2)
    d/dt(arterial) <- -cl * Cc_unbound - q * (Cc_unbound - c_peripheral1_unbound) -
      qav * (Cc_unbound - c_venous_unbound) - clin_abs * Cc_unbound + clout_abs * c_ecf_unbound
    d/dt(venous) <- qav * (Cc_unbound - c_venous_unbound)
    d/dt(peripheral1) <- q * (Cc_unbound - c_peripheral1_unbound)
    d/dt(ecf) <- clin_abs * Cc_unbound - clout_abs * c_ecf_unbound

    # Observations (Fig. 2, Fig. 6): total arterial plasma and the two
    # uncorrected microdialysate concentrations (unbound x relative recovery)
    Cc <- Cc_unbound / fu
    Cmd_blood <- rr_md_blood * c_venous_unbound
    Cmd_brain <- rr_md_brain * c_ecf_unbound

    Cc ~ prop(propSd)
    Cmd_blood ~ prop(propSd_Cmd_blood)
    Cmd_brain ~ prop(propSd_Cmd_brain) + add(addSd_Cmd_brain)
  })
}
