Morfini_2024_efmoroctocogAlfa_1cmt <- function() {
  description <- paste(
    "One-compartment pharmacokinetic model of factor VIII clotting activity",
    "(FVIII:C, one-stage assay) after a single intravenous dose of",
    "efmoroctocog alfa (recombinant FVIII Fc fusion protein, rFVIIIFc,",
    "Elocta) in previously treated patients with severe or moderately severe",
    "haemophilia A (Morfini 2024, Italian multicentre ClinPhaGenE study).",
    "Morfini 2024 fitted a one-compartment model with bolus input to each of",
    "the 173 patients' decay curves in Phoenix WinNonlin 7.0 and reported only",
    "the mean +/- SD of the individual estimates (Table 1a), so no",
    "between-subject variability or residual-error magnitude is available:",
    "clearance and volume are fixed at the Table 1a means and the",
    "proportional residual SD is fixed at zero. All states are per kg body",
    "weight (dose in IU/kg, volume in mL/kg), and the output Cc is FVIII:C in",
    "IU/dL above the pre-dose baseline. The paper's preferred two-compartment",
    "fit (106 of the 173 patients) is",
    "modellib('Morfini_2024_efmoroctocogAlfa')."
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
    central = list(analyte = "efmoroctocog alfa (FVIII:C)", units = "IU/kg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 173,
    n_studies = 1,
    disease_state = paste(
      "Severe (FVIII < 1 IU/dL) or moderately severe (FVIII < 2 IU/dL)",
      "haemophilia A without current or past FVIII inhibitors."
    ),
    dose_range = paste(
      "Single intravenous infusion of 40-50 IU/kg efmoroctocog alfa over 2-3",
      "min after a washout of at least 96 h."
    ),
    regions = "Italy (11 haemophilia treatment centres)",
    notes = paste(
      "Morfini 2024 Subjects and Methods and Results 3.1: 173 patients (131",
      "severe, 42 moderately severe), all switched to efmoroctocog alfa from a",
      "standard half-life recombinant FVIII some months before the study. Blood",
      "group O n = 80 versus non-O n = 93 (Results 3.4). FVIII:C was measured",
      "by one-stage clotting assay in every patient at 0, 0.25, 6 or 9, 24, 48,",
      "72 and 96 h. Age, body weight and race were collected but are not",
      "reported; haemophilia A is X-linked and the cohort is presumed male, but",
      "sex is not stated."
    )
  )

  ini({
    # Table 1a, OCM row (n = 173), means of the individual WinNonlin
    # estimates; units mL/h/kg and mL/kg as printed. In a one-compartment
    # model Vss is the volume of distribution.
    lcl <- fixed(log(2.76)); label("Clearance CL (mL/h/kg)") # Table 1a OCM 'Cl (mL/h/kg)' mean = 2.76
    lvc <- fixed(log(49.04)); label("Volume of distribution V (mL/kg)") # Table 1a OCM 'Vss (mL/kg)' mean = 49.04

    # WinNonlin weighting and residual magnitude are not reported.
    propSd <- fixed(0); label("Proportional residual SD; not reported (fraction)") # not reported; fixed at 0
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)

    kel <- cl / vc

    d/dt(central) <- -kel * central

    # central / vc is IU/mL (IU/kg over mL/kg); x 100 gives IU/dL.
    Cc <- 100 * central / vc

    Cc ~ prop(propSd)
  })
}
