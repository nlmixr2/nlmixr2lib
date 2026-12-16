Morfini_2024_efmoroctocogAlfa <- function() {
  description <- paste(
    "Two-compartment pharmacokinetic model of factor VIII clotting activity",
    "(FVIII:C, one-stage assay) after a single intravenous dose of",
    "efmoroctocog alfa (recombinant FVIII Fc fusion protein, rFVIIIFc,",
    "Elocta) in previously treated patients with severe or moderately severe",
    "haemophilia A (Morfini 2024, Italian multicentre ClinPhaGenE study).",
    "Morfini 2024 fitted a two-compartment model with bolus input to each",
    "patient's decay curve in Phoenix WinNonlin 7.0 and reported only the mean",
    "+/- SD of the individual estimates (Table 1a, the 106 of 173 patients",
    "whose curves fitted the two-compartment model), so no between-subject",
    "variability or residual-error magnitude is available: every parameter is",
    "fixed at the published mean and the proportional residual SD is fixed at",
    "zero. Clearance, intercompartmental clearance (CLD2) and the sum of the",
    "volumes (Vss) are the Table 1a means; the central volume, which the paper",
    "does not tabulate, is the mean K10 half-life times the mean clearance",
    "divided by ln 2, and the peripheral volume is Vss minus the central",
    "volume. All states are per kg body weight (dose in IU/kg, volumes in",
    "mL/kg), and the output Cc is FVIII:C in IU/dL above the pre-dose",
    "baseline. The one-compartment fit of all 173 patients is",
    "modellib('Morfini_2024_efmoroctocogAlfa_1cmt') and the comparator",
    "standard half-life recombinant FVIII is",
    "modellib('Morfini_2024_factorviii_1cmt')."
  )
  reference <- paste(
    "Morfini M, Peyvandi F, Mancuso ME, Marchesini E, Tagliaferri A,",
    "Gualtierotti R, Castaman G, Pollio B, Santoro C, Banov L, Napolitano M,",
    "Preti PS, Santoro RC, Coppola A, Linari S, Santagostino E, Bernardi F",
    "(2024). Pharmacokinetics of Efmoroctocog alfa by Two-Compartment Model",
    "Highlights Hemophilia A Patients with Biphasic Decay, Long Mean Residence",
    "Time, and Beta Half-Life. J Clin Med 13(17):4986.",
    "doi:10.3390/jcm13174986"
  )
  vignette <- "Morfini_2024_efmoroctocogAlfa"
  units <- list(time = "h", dosing = "IU/kg", concentration = "IU/dL")

  compartmentData <- list(
    central = list(analyte = "efmoroctocog alfa (FVIII:C)", units = "IU/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "efmoroctocog alfa (FVIII:C)", units = "IU/kg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 106,
    n_studies = 1,
    disease_state = paste(
      "Severe (FVIII < 1 IU/dL) or moderately severe (FVIII < 2 IU/dL)",
      "haemophilia A without current or past FVIII inhibitors, switched to",
      "efmoroctocog alfa from a standard half-life recombinant FVIII some",
      "months before the pharmacokinetic study."
    ),
    dose_range = paste(
      "Single intravenous infusion of 40-50 IU/kg efmoroctocog alfa over 2-3",
      "min after a washout of at least 96 h."
    ),
    regions = "Italy (11 haemophilia treatment centres)",
    notes = paste(
      "Morfini 2024 Subjects and Methods and Results 3.1: 173 patients (131",
      "severe, 42 moderately severe) underwent a single-dose",
      "pharmacokinetic study; all 173 decay curves fitted the",
      "non-compartmental and one-compartment analyses and 106 (61%) fitted",
      "the two-compartment model (this file). Blood group O n = 80 versus",
      "non-O n = 93 (Results 3.4; VWF:Ag 85.8 +/- 21.1 vs 125.3 +/- 44.5",
      "IU/dL). FVIII:C was measured by one-stage clotting assay in every",
      "patient at 0, 0.25, 6 or 9, 24, 48, 72 and 96 h. Age, body weight and",
      "race were collected but are not reported; haemophilia A is X-linked",
      "and the cohort is presumed male, but sex is not stated."
    )
  )

  ini({
    # Table 1a, TCM row (n = 106), means of the individual WinNonlin
    # estimates; units mL/h/kg and mL/kg as printed.
    lcl <- fixed(log(2.50)); label("Clearance CL (mL/h/kg)") # Table 1a TCM 'Cl (mL/h/kg)' mean = 2.50
    lq <- fixed(log(4.82)); label("Intercompartmental clearance CLD2 (mL/h/kg)") # Table 1a TCM 'CLD2 (mL/h/kg)' mean = 4.82

    # The central volume V1 is not tabulated. It is the mean K10 half-life
    # (13.72 h) times the mean CL (2.50 mL/h/kg) divided by ln 2:
    # 13.72 * 2.50 / 0.6931 = 49.48 mL/kg. V2 = Vss - V1 = 59.32 - 49.48 =
    # 9.84 mL/kg, so V1 + V2 equals the Table 1a mean Vss exactly.
    lvc <- fixed(log(49.48)); label("Central volume of distribution V1 (mL/kg)") # Table 1a TCM 'K1_0 HL (h)' 13.72 x 'Cl' 2.50 / ln 2
    lvp <- fixed(log(9.84)); label("Peripheral volume of distribution V2 (mL/kg)") # Table 1a TCM 'Vss (mL/kg)' 59.32 minus V1 49.48

    # WinNonlin weighting and residual magnitude are not reported.
    propSd <- fixed(0); label("Proportional residual SD; not reported (fraction)") # not reported; fixed at 0
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # central / vc is IU/mL (IU/kg over mL/kg); x 100 gives IU/dL.
    Cc <- 100 * central / vc

    Cc ~ prop(propSd)
  })
}
