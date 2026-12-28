Hsu_2026_isoflurane_mixedvenous <- function() {
  description <- paste(
    "Preclinical (piglet). Two-compartment pharmacokinetic model for the",
    "pulmonary-artery MIXED-VENOUS blood concentration of isoflurane in",
    "piglets (Hsu 2026), with a zero-order input approximating the 2-h",
    "inhalational uptake phase (fixed 2% inspired isoflurane) and first-",
    "order two-compartment disposition thereafter. Concentrations are gas-",
    "equivalent vapor concentrations measured by headspace gas",
    "chromatography. Fitted site-by-site in WinNonlin; the arterial,",
    "mixed-venous (pulmonary artery) and end-tidal profiles were each fit",
    "with their own independent two-compartment model. No between-animal or",
    "residual variability was estimated; the model is deterministic."
  )
  reference <- paste(
    "Hsu C-H, Lu C-C, Tsai Y-F, et al. (2026). Pharmacokinetics of",
    "isoflurane uptake and disposition in piglets. Front Pharmacol",
    "17:1858313. doi:10.3389/fphar.2026.1858313.",
    sep = " "
  )
  vignette <- "Hsu_2026_isoflurane"
  units <- list(time = "min", dosing = "mg", concentration = "mg/dL")

  compartmentData <- list(
    central = list(
      analyte = "isoflurane",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "isoflurane",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "piglet (domestic, male)",
    n_subjects = 7L,
    n_studies = 1L,
    age_range = "5 months (juvenile)",
    weight_range = "29.6 +/- 7.1 kg (mean +/- SD)",
    sex_female_pct = 0,
    disease_state = paste(
      "healthy; anaesthetised, tracheostomised and mechanically ventilated",
      "with 40% oxygen; background total intravenous anaesthesia with",
      "propofol and fentanyl and neuromuscular block with pancuronium"
    ),
    dose_range = paste(
      "inhaled isoflurane at a fixed 2% inspired concentration (approx. 1",
      "MAC for piglets) delivered for a 2-h uptake phase, followed by a 2-h",
      "washout (disposition) phase"
    ),
    regions = "Taiwan",
    notes = paste(
      "Pulmonary-artery (mixed venous) blood sampled via an Opti-Q catheter",
      "at 1, 3, 5, 10, 20, 30, 40, 50, 60, 80, 100 and 120 min during both",
      "the uptake and the disposition phase; isoflurane assayed by headspace",
      "gas chromatography with flame-ionisation detection. Blood/gas",
      "partition coefficient 0.97 +/- 0.01. See Table 1 (concentrations) and",
      "Table 3 (fitted parameters)."
    )
  )

  ini({
    # Structural parameters derived from the pulmonary-artery (mixed venous)
    # blood column of Table 3 (two-compartment, zero-order input, first-order
    # disposition). Table 3 reports the macro-constants Alpha, Beta, K21 and
    # the central volume V; the clearance-style parameters below are the exact
    # algebraic transform of those printed values:
    #   kel = Alpha * Beta / K21           (= 0.48 * 0.020 / 0.0340 = 0.2824 /min)
    #   k12 = Alpha + Beta - K21 - kel     (= 0.1836 /min)
    #   vc  = V                            (= 0.0239 dL, Table 3 'V')
    #   cl  = kel * vc,  q = k12 * vc,  vp = q / K21
    # The transform round-trips: these cl/vc/q/vp reproduce Alpha = 0.480,
    # Beta = 0.0200 and the Table 3 AUC (D/cl = 1127 vs 1125 mg/dL*min).
    lcl <- log(0.006748); label("Clearance (dL/min)") # Table 3, pulmonary-artery: cl = (Alpha*Beta/K21)*V = 0.2824*0.0239
    lvc <- log(0.02390); label("Central volume (dL)") # Table 3, pulmonary-artery 'V (dl)' = 0.0239
    lq <- log(0.004389); label("Intercompartmental clearance (dL/min)") # Table 3, pulmonary-artery: q = k12*V = 0.1836*0.0239
    lvp <- log(0.12909); label("Peripheral volume (dL)") # Table 3, pulmonary-artery: vp = q/K21 = 0.004389/0.0340

    # Two-stage analysis (individual WinNonlin fits summarised as mean (SD)
    # across 7 piglets); no NLME between-animal or residual error model was
    # reported. Encoded deterministically, matching the paper.
    addSd <- fixed(0); label("Additive residual error; not estimated (mg/dL)")
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Zero-order inhalational uptake enters `central` as a constant-rate
    # (zero-order) infusion supplied by the event table over the 2-h uptake
    # phase; disposition is first-order two-compartment.
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
