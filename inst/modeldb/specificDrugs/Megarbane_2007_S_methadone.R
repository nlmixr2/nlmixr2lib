Megarbane_2007_S_methadone <- function() {
  description <- paste(
    "Single-patient toxicokinetic (TK) model of the S-methadone enantiomer in",
    "acute methadone poisoning (Megarbane 2007; a 44-year-old",
    "methadone-maintained man who ingested a 240 mg racemic overdose, i.e.",
    "about 120 mg S-methadone). Plasma S-methadone declined mono-exponentially",
    "(first-order toxicokinetics), reconstructed here as a one-compartment",
    "model with the apparent oral dose administered directly to the central",
    "compartment (absorption was not characterised; the first sample was drawn",
    "at 2.7 h near the observed peak). No toxicokinetic/toxicodynamic",
    "relationship was fitted for S-methadone: the authors considered the",
    "respiratory effects of the S-enantiomer to mirror those of the",
    "pharmacologically active R-enantiomer. Clearance and volume are apparent",
    "(CL/F, Vz/F) from noncompartmental analysis; the model carries no",
    "between-subject variability and no residual error (a single patient). The",
    "racemic and R-enantiomer TK/TD sibling models are in",
    "Megarbane_2007_methadone.R and Megarbane_2007_R_methadone.R."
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
    central = list(analyte = "S-methadone", units = "mg", specimen = "plasma", verified = TRUE)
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
      "(approximately 120 mg S-methadone)."
    ),
    regions = "France (intensive care unit)",
    notes = paste(
      "Toxicokinetics by noncompartmental analysis (WinNonlin Pro 3.0) of",
      "eight samples at 2.7-30.5 h after ingestion; S-methadone enantiomer",
      "measured by a validated chiral HPLC assay. S-methadone toxicokinetics",
      "in Table 1. No TK/TD relationship was reported for S-methadone."
    )
  )

  ini({
    # ----- Toxicokinetics (Megarbane 2007 Table 1, S-methadone; apparent oral
    #       parameters from noncompartmental analysis) -----
    lcl   <- log(9.0); label("Apparent total plasma clearance Clt/F (L/h)")                 # Table 1 'S-methadone Clt/F = 9.0 l/h'
    lvc   <- log(170); label("Apparent volume of distribution Vz/F (L)")                    # Table 1 'S-methadone Vz/F = 170 l'; one-compartment, Vz/F used as central volume

    # ----- Residual error: none reported (single patient; NCA) -----
    propSd <- fixed(0); label("Proportional residual error on plasma methadone; not reported (fraction)")  # single-patient case report; no residual error estimated
  })

  model({
    cl   <- exp(lcl)
    vc   <- exp(lvc)

    # One-compartment first-order toxicokinetics; apparent oral dose into
    # central (absorption not characterised). Dose in mg, volume in L =>
    # concentration in mg/L (1 mg/L = 1000 ng/mL; the paper reports ng/mL).
    kel  <- cl / vc
    d/dt(central) <- -kel * central
    Cc   <- central / vc

    Cc ~ prop(propSd)
  })
}
