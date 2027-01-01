Megarbane_2007_R_methadone <- function() {
  description <- paste(
    "Single-patient toxicokinetic/toxicodynamic (TK/TD) model of the",
    "pharmacologically active R-methadone enantiomer in acute methadone",
    "poisoning (Megarbane 2007; a 44-year-old methadone-maintained man who",
    "ingested a 240 mg racemic overdose, i.e. about 120 mg R-methadone, and",
    "was treated with a titrated intravenous naloxone infusion). Plasma",
    "R-methadone declined mono-exponentially (first-order toxicokinetics),",
    "reconstructed here as a one-compartment model with the apparent oral dose",
    "administered directly to the central compartment (absorption was not",
    "characterised; the first sample was drawn at 2.7 h near the observed",
    "peak). The naloxone infusion rate required to keep the respiratory rate",
    "above 12 breaths/min is used as a surrogate toxicodynamic marker and",
    "related to plasma R-methadone concentration by a direct sigmoidal Emax",
    "model. Clearance and volume are apparent (CL/F, Vz/F) from",
    "noncompartmental analysis; the model carries no between-subject",
    "variability and no residual error (a single patient). The racemic",
    "sibling model is in Megarbane_2007_methadone.R."
  )
  reference <- paste(
    "Megarbane B, Decleves X, Bloch V, Bardin C, Chast F, Baud FJ (2007).",
    "Case report: quantification of methadone-induced respiratory depression",
    "using toxicokinetic/toxicodynamic relationships.",
    "Crit Care 11(1):R5. doi:10.1186/cc5150",
    sep = " "
  )
  vignette <- "Megarbane_2007_methadone"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "R-methadone", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 1L,
    n_studies = 1L,
    age_range = "44 years (single case)",
    age_median = "44 years",
    weight_range = "approximately 76 kg (back-calculated from 240 mg racemic = 3.14 mg/kg)",
    weight_median = "approximately 76 kg",
    sex_female_pct = 0,
    disease_state = paste(
      "Acute methadone poisoning (self-poisoning). Methadone-maintained",
      "patient (70 mg/day) presenting comatose with respiratory depression."
    ),
    dose_range = paste(
      "Single oral 240 mg (3.14 mg/kg) racemic R,S-methadone overdose",
      "(approximately 120 mg R-methadone). Treated with an intravenous",
      "naloxone infusion over 31 h (cumulative 9.1 mg)."
    ),
    regions = "France (intensive care unit)",
    notes = paste(
      "R-methadone accounts for most, if not all, of the opioid effect of",
      "methadone. Toxicokinetics by noncompartmental analysis (WinNonlin Pro",
      "3.0) of eight samples at 2.7-30.5 h after ingestion; R-methadone",
      "enantiomer measured by a validated chiral HPLC assay. R-methadone",
      "toxicokinetics in Table 1; TK/TD parameters (EC50, Hill coefficient) in",
      "Table 2; naloxone infusion rate versus R-methadone concentration in",
      "Figure 2b."
    )
  )

  ini({
    # ----- Toxicokinetics (Megarbane 2007 Table 1, R-methadone; apparent oral
    #       parameters from noncompartmental analysis) -----
    lcl   <- log(9.1); label("Apparent total plasma clearance Clt/F (L/h)")                 # Table 1 'R-methadone Clt/F = 9.1 l/h'
    lvc   <- log(211); label("Apparent volume of distribution Vz/F (L)")                    # Table 1 'R-methadone Vz/F = 211 l'; one-compartment, Vz/F used as central volume

    # ----- Toxicodynamics: sigmoidal Emax of naloxone infusion rate versus
    #       plasma R-methadone concentration (Megarbane 2007) -----
    # E = E0 + Emax * C^hill / (EC50^hill + C^hill)  (Results, TK/TD paragraph)
    lemax <- log(0.36);  label("Maximum naloxone infusion rate Emax (mg/h)")                # digitised from Figure 2b plateau (naloxone-rate asymptote approx 0.36 mg/h); not tabulated
    lec50 <- log(0.173); label("R-methadone concentration at half-maximum naloxone infusion rate EC50 (mg/L)")  # Table 2 'R-methadone EC50 = 173 ng/ml' = 0.173 mg/L
    hill  <- 7.8;        label("Hill coefficient of the naloxone-rate versus concentration curve (unitless)")    # Table 2 'R-methadone gamma = 7.8'
    e0    <- fixed(0);   label("Baseline naloxone infusion rate E0; figure-derived (mg/h)")                      # digitised from Figure 2b: naloxone rate approx 0 at low R-methadone concentration; value not tabulated

    # ----- Residual error: none reported (single patient; NCA + curve fit) -----
    propSd             <- fixed(0); label("Proportional residual error on plasma methadone; not reported (fraction)")  # single-patient case report; no residual error estimated
    addSd_naloxoneRate <- fixed(0); label("Additive residual error on naloxone infusion rate; not reported (mg/h)")    # single-patient case report; no residual error estimated
  })

  model({
    cl   <- exp(lcl)
    vc   <- exp(lvc)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # One-compartment first-order toxicokinetics; apparent oral dose into
    # central (absorption not characterised). Dose in mg, volume in L =>
    # concentration in mg/L (1 mg/L = 1000 ng/mL; the paper reports ng/mL).
    kel  <- cl / vc
    d/dt(central) <- -kel * central
    Cc   <- central / vc

    # Direct sigmoidal Emax (no effect compartment; minimal hysteresis).
    naloxoneRate <- e0 + emax * Cc^hill / (ec50^hill + Cc^hill)

    Cc           ~ prop(propSd)
    naloxoneRate ~ add(addSd_naloxoneRate)
  })
}
