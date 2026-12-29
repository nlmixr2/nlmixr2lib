Yogi_2026_A201Fcneurotensin <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). Two-compartment serum population PK model",
    "with intravenous bolus input and first-order linear elimination for",
    "A20.1Fc-neurotensin, a non-blood-brain-barrier-crossing control fusion of the",
    "anti-Clostridium-difficile-toxin-A single-domain antibody A20.1, a human Fc",
    "and neurotensin, dosed to male cynomolgus monkeys as the negative control for",
    "the BBB-crossing carrier FC5. Parameters were obtained by a naive-pooled",
    "two-compartment analysis of the serum concentration-time data (Yogi 2026",
    "Table 2), so there is no between-animal variability and the tabulated %CV is",
    "the precision of each pooled estimate, not an IIV. Clearances and volumes are",
    "body-weight-normalised (CL and Q in mL/h/kg, V1 and V2 in mL/kg); doses are",
    "entered per kilogram (nmol/kg) so simulated serum concentrations are in",
    "nmol/mL. The companion BBB-crossing carrier model is",
    "Yogi_2026_FC5Fcneurotensin."
  )
  reference <- paste(
    "Yogi A, Stanimirovic DB, et al.",
    "Changes in Core Temperature Following Administration of FC5, a Blood-Brain",
    "Carrier Fused with Neurotensin in Mice, Rats and Non-Human Primates.",
    "Cells. 2026;15(19):1770. doi:10.3390/cells15191770. PMID:42882467."
  )
  vignette <- "Yogi_2026_neurotensin_fusion_nhp"
  units <- list(time = "h", dosing = "nmol", concentration = "nmol/mL")

  # Issue #482: what each compartment holds, in what amount units, in what
  # biological matrix. Yogi 2026 measured serum drug concentrations by
  # nanoLC-SRM mass spectrometry (Methods 2.6, 2.8), so the matrix is serum.
  # Every dose is an intravenous bolus into the central compartment; the model
  # is solved with linCmt(), so `central` is the only named state and the
  # peripheral compartment (V2 = 72 mL/kg reached through Q = 3.6 mL/h/kg) is
  # internal to the analytic kernel. State amounts are per kilogram body weight.
  compartmentData <- list(
    central = list(
      analyte = "A20.1Fc-neurotensin fusion protein",
      units = "nmol/kg",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "cynomolgus monkey (male Macaca fascicularis)",
    n_subjects = 3L,
    n_studies = 1L,
    age_range = "2.75-4 years",
    weight_range = "2.9-3.6 kg",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = paste(
      "Three 120 nmol/kg intravenous bolus doses (over 1-2 min into the",
      "saphenous vein), administered 60 min apart"
    ),
    regions = "Canada (Charles River Laboratories, Laval QC)",
    notes = paste(
      "Methods 2.4, 2.5, 2.8: male cynomolgus monkeys implanted with telemetry",
      "transmitters at least 12 days before dosing. Serum sampled up to 7 days",
      "post-injection and quantified by multiplexed nanoLC-SRM-ILIS. Table 2 PK",
      "parameters come from a naive-pooled two-compartment fit (IV bolus input,",
      "first-order elimination, macro-rate constants); because of the very small",
      "sample (n = 3 per construct) no between-group statistical differences in PK",
      "could be established. Parameters are body-weight-normalised."
    )
  )

  ini({
    # ---- Structural PK: Yogi 2026 Table 2, A20.1Fc-Neurotensin column. Values
    # are the naive-pooled two-compartment estimates. CL / Q are in mL/h/kg and
    # V1 / V2 in mL/kg, so with a per-kg dose in nmol the concentration Cc is in
    # nmol/mL, the unit of every serum concentration in the paper. The tabulated
    # %CV is the precision of the pooled estimate (RSE), not an IIV, so no eta is
    # carried. The four macro-constants reproduce the tabulated half-lives:
    # k10 = CL/V1 = 0.0424, k12 = Q/V1 = 0.109, k21 = Q/V2 = 0.050 /h give
    # t1/2a = 3.7 h and t1/2b = 62 h (Table 2: 3.7 h and 61 h).
    lcl <- log(1.4)
    label("Linear clearance CL (mL/h/kg)") # Table 2, row 'CL' A20.1Fc = 1.4 (%CV 3.1)
    lvc <- log(33)
    label("Central volume of distribution V1 (mL/kg)") # Table 2, row 'V1' A20.1Fc = 33 (%CV 4.2)
    lq <- log(3.6)
    label("Intercompartmental clearance CLD (mL/h/kg)") # Table 2, row 'CLD' A20.1Fc = 3.6 (%CV 14)
    lvp <- log(72)
    label("Peripheral volume of distribution V2 (mL/kg)") # Table 2, row 'V2' A20.1Fc = 72 (%CV 9.0)

    # ---- Residual error. Yogi 2026 reports no residual-error model for the
    # naive-pooled fit (Methods 2.8 lists only the structural and secondary
    # parameters). This small proportional SD is a simulation placeholder, not a
    # paper-derived value; see the vignette Errata.
    propSd <- fixed(0.1)
    label("Proportional residual error; placeholder, not paper-derived (fraction)") # Placeholder
  })

  model({
    # Two-compartment disposition with IV bolus input into the central
    # compartment and first-order elimination (Yogi 2026 Methods 2.8). The
    # four-parameter cl / vc / q / vp set is exactly rxode2's two-compartment
    # analytic kernel, so linCmt() is used explicitly rather than writing
    # d/dt() bodies that rxode2 would silently replace with the same closed form.
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    Cc <- linCmt()

    Cc ~ prop(propSd)
  })
}
