Megarbane_2007_methadone <- function() {
  description <- paste(
    "Single-patient toxicokinetic/toxicodynamic (TK/TD) model of acute",
    "racemic (R,S)-methadone poisoning (Megarbane 2007; a 44-year-old",
    "methadone-maintained man who intentionally ingested a 240 mg",
    "(3.14 mg/kg) oral overdose and co-ingested 2 mg flunitrazepam, found",
    "comatose with respiratory depression and treated with a titrated",
    "intravenous naloxone infusion). Plasma R,S-methadone declined",
    "mono-exponentially (first-order toxicokinetics), reconstructed here as a",
    "one-compartment model with the apparent oral dose administered directly",
    "to the central compartment (absorption was not characterised; the first",
    "sample was drawn at 2.7 h near the observed peak). The naloxone infusion",
    "rate required to keep the respiratory rate above 12 breaths/min is used",
    "as a surrogate toxicodynamic marker and related to plasma R,S-methadone",
    "concentration by a direct sigmoidal Emax model. Clearance and volume are",
    "apparent (CL/F, Vz/F) from noncompartmental analysis; the model carries",
    "no between-subject variability and no residual error (a single patient)."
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

  # Issue #482: what the ODE state holds, in what amount units, in what
  # biological matrix. Verified against Megarbane 2007 (plasma R,S-methadone
  # measured by chiral HPLC).
  compartmentData <- list(
    central = list(analyte = "R,S-methadone", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 1L,
    n_studies = 1L,
    age_range = "44 years (single case)",
    age_median = "44 years",
    weight_range = "approximately 76 kg (back-calculated from 240 mg = 3.14 mg/kg)",
    weight_median = "approximately 76 kg",
    sex_female_pct = 0,
    disease_state = paste(
      "Acute methadone poisoning (self-poisoning). Methadone-maintained",
      "patient (70 mg/day) with a history of heroin addiction, depression and",
      "treated hyperthyroidism; presented comatose (Glasgow Coma Score 3) with",
      "pinpoint pupils, respiratory rate 10 breaths/min and SpO2 75%."
    ),
    dose_range = paste(
      "Single oral 240 mg (3.14 mg/kg) racemic R,S-methadone overdose, with",
      "co-ingestion of 2 mg flunitrazepam. Treated with an intravenous",
      "naloxone infusion over 31 h (cumulative 9.1 mg) titrated to maintain a",
      "respiratory rate above 12 breaths/min."
    ),
    regions = "France (intensive care unit)",
    notes = paste(
      "Toxicokinetics determined by noncompartmental analysis (WinNonlin Pro",
      "3.0) of eight venous samples at 2.7, 10.5, 14.5, 18.5, 20.5, 22.5, 26.5",
      "and 30.5 h after ingestion; R- and S-methadone enantiomers measured by",
      "a validated chiral HPLC assay. R,S-methadone toxicokinetics in Table 1;",
      "TK/TD parameters (EC50, Hill coefficient) in Table 2; the naloxone",
      "infusion rate versus concentration relationship in Figure 2a. The",
      "racemic (R,S) assay is the clinically measured quantity; R- and",
      "S-enantiomer sibling models are in Megarbane_2007_R_methadone.R and",
      "Megarbane_2007_S_methadone.R."
    )
  )

  ini({
    # ----- Toxicokinetics (Megarbane 2007 Table 1, R,S-methadone; apparent
    #       oral parameters from noncompartmental analysis) -----
    lcl   <- log(9.1); label("Apparent total plasma clearance Clt/F (L/h)")                 # Table 1 'R,S-methadone Clt/F = 9.1 l/h'
    lvc   <- log(189); label("Apparent volume of distribution Vz/F (L)")                    # Table 1 'R,S-methadone Vz/F = 189 l'; one-compartment, Vz/F used as central volume

    # ----- Toxicodynamics: sigmoidal Emax of naloxone infusion rate versus
    #       plasma R,S-methadone concentration (Megarbane 2007) -----
    # E = E0 + Emax * C^hill / (EC50^hill + C^hill)  (Results, TK/TD paragraph)
    lemax <- log(0.34);  label("Maximum naloxone infusion rate Emax (mg/h)")                # digitised from Figure 2a plateau (naloxone-rate asymptote approx 0.34 mg/h); not tabulated
    lec50 <- log(0.334); label("R,S-methadone concentration at half-maximum naloxone infusion rate EC50 (mg/L)")  # Table 2 'R,S-methadone EC50 = 334 ng/ml' = 0.334 mg/L
    hill  <- 10.0;       label("Hill coefficient of the naloxone-rate versus concentration curve (unitless)")      # Table 2 'R,S-methadone gamma = 10.0'
    e0    <- fixed(0);   label("Baseline naloxone infusion rate E0; figure-derived (mg/h)")                        # digitised from Figure 2a: naloxone rate approx 0 at low methadone concentration; value not tabulated

    # ----- Residual error: none reported (single patient; NCA + curve fit) -----
    propSd             <- fixed(0); label("Proportional residual error on plasma methadone; not reported (fraction)")  # single-patient case report; no residual error estimated
    addSd_naloxoneRate <- fixed(0); label("Additive residual error on naloxone infusion rate; not reported (mg/h)")    # single-patient case report; no residual error estimated
  })

  model({
    # ----- Individual parameters (no between-subject variability) -----
    cl   <- exp(lcl)
    vc   <- exp(lvc)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # ----- One-compartment first-order toxicokinetics -----
    # Apparent oral dose administered directly to central: the absorption
    # phase was not characterised (first sample at 2.7 h, near the observed
    # peak), so the model reproduces the characterised mono-exponential
    # elimination phase. Dose in mg, volume in L => concentration in mg/L
    # (1 mg/L = 1000 ng/mL; the paper reports ng/mL).
    kel  <- cl / vc
    d/dt(central) <- -kel * central
    Cc   <- central / vc

    # ----- Toxicodynamics: direct sigmoidal Emax (no effect compartment;
    #       minimal hysteresis reported) -----
    naloxoneRate <- e0 + emax * Cc^hill / (ec50^hill + Cc^hill)

    Cc           ~ prop(propSd)
    naloxoneRate ~ add(addSd_naloxoneRate)
  })
}
