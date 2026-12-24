Villesen_2007_morphine <- function() {
  description <- paste(
    "Two-compartment PK model for intravenous morphine in elderly patients",
    "(over 70 years) awaiting elective hip replacement (Villesen 2007).",
    "Deterministic typical-value model (no IIV, no residual error): each",
    "patient's serum profile after a 0.05 mg/kg 15-minute IV infusion was fitted",
    "separately in WinNonlin and the paper reports the per-patient estimates",
    "and their arithmetic mean +/- SD (n = 8), not a population variance model.",
    "Typical values are the arithmetic means of the eight individual estimates.",
    "DOSES ARE IN NMOL OF MORPHINE and concentrations in nmol/L, as in the paper.",
    "Companion model: Villesen_2007_oxycodone."
  )
  reference <- paste(
    "Villesen HH, Banning AM, Petersen RH, Weinelt S, Poulsen JB, Hansen SH,",
    "Christrup LL. Pharmacokinetics of morphine and oxycodone following",
    "intravenous administration in elderly patients. Ther Clin Risk Manag.",
    "2007;3(5):961-967. PMID 18473019; PMCID PMC2376067."
  )
  vignette <- "Villesen_2007_morphine_oxycodone"

  # Concentrations are reported in nmol/L (Results; Table 1 AUC in
  # nmol/L*hr) and the mean dose in nmol (Results: 'Mean dose of morphine ...
  # was 10744 +/- 3017 ... nmol'), so the model is dosed in nmol.
  units <- list(time = "h", dosing = "nmol", concentration = "nmol/L")

  # linCmt() solves the two-compartment disposition; the only named state is
  # the central compartment (serum morphine, LC-MS; Methods 'LC-MS analyses').
  compartmentData <- list(
    central = list(analyte = "morphine", units = "nmol", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "70-84 years (morphine arm mean 76.25 +/- 4.83, Table 1)",
    weight_range = "49-118 kg (morphine arm mean 79.63 +/- 23.19, Table 1)",
    sex_female_pct = 50,
    disease_state = paste(
      "Elderly patients scheduled for elective hip replacement, studied the day",
      "before surgery; no regular opioid treatment, no dialysis and no deviant",
      "liver or kidney laboratory values (creatinine clearance normal except",
      "two mildly reduced, across both arms)."
    ),
    dose_range = "Morphine hydrochloride 0.05 mg/kg as a 15-minute IV infusion (mean 10744 +/- 3017 nmol).",
    regions = "Denmark",
    notes = paste(
      "Randomized, non-blinded, two-arm study of 16 patients (8 morphine, 8",
      "oxycodone; Table 1). Serum sampled to 24 h; morphine fell below the",
      "3.5 nmol/L LOQ after about 4.3 h. Individual fits of 1-, 2- and",
      "3-compartment models in WinNonlin 3.3; a 2-compartment model was",
      "selected by AIC, F-test and residuals. Metabolites M3G and M6G were",
      "measured but not modelled."
    )
  )

  ini({
    # Arithmetic means of the individual WinNonlin estimates, Villesen 2007
    # Table 1, morphine 'Mean' row. Table 1's V1 is the central volume: from
    # each patient's Alpha, Beta, V1 and Cl the standard 2-compartment
    # relations (k10 = CL/V1, k21 = alpha*beta/k10, k12 = alpha+beta-k10-k21)
    # give V1*k12/k21 equal to the printed V2 to within 1.5%, and the means of
    # those k12/k21 (29.03 and 1.88 1/h) reproduce the 29.0 and 1.9 1/h quoted
    # in Results. The Methods sentence that calls V2 central has the labels
    # swapped.
    lcl <- log(104.898); label("Clearance CL (L/h)") # Table 1 morphine Mean Cl = 1748.30 mL/min x 0.06
    lvc <- log(26.34); label("Central volume V1 (L)") # Table 1 morphine Mean V1 = 26.34 L
    lvp <- log(216.83); label("Peripheral volume V2 (L)") # Table 1 morphine Mean V2 = 216.83 L (Mean Vss 243.17 - Mean V1)
    # Q is not printed. Each patient's Q = k12*V1 follows from that patient's
    # Table 1 Alpha, Beta, V1 and Cl as above; this is the arithmetic mean of
    # the eight per-patient values (252.3, 294.3, 377.6, 291.0, 130.9, 167.0,
    # 138.5, 160.9 L/h), the same statistic as CL, V1 and V2.
    lq <- log(226.57); label("Intercompartmental clearance Q (L/h)") # Derived: mean of per-patient k12*V1 from Table 1
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    # Infusion into the central compartment; Cc in nmol/L with doses in nmol.
    Cc <- linCmt()
  })
}
