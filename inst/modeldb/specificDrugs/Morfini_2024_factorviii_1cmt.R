Morfini_2024_factorviii_1cmt <- function() {
  description <- paste(
    "One-compartment pharmacokinetic model of factor VIII clotting activity",
    "(FVIII:C, one-stage assay) after a single intravenous dose of a standard",
    "half-life (SHL) recombinant FVIII concentrate in previously treated",
    "patients with severe or moderately severe haemophilia A: the comparator",
    "arm of the within-patient SHL-rFVIII versus efmoroctocog alfa comparison",
    "in Morfini 2024 (Italian multicentre ClinPhaGenE study). The individual",
    "SHL products are not named. Morfini 2024 fitted a one-compartment model",
    "with bolus input to each of the 50 patients' decay curves in Phoenix",
    "WinNonlin 7.0 and reported only the mean +/- SD of the individual",
    "estimates (Table 4), so clearance and volume are fixed at the Table 4",
    "means and the proportional residual SD is fixed at zero. The",
    "two-compartment SHL-rFVIII summaries of Table 4 are internally",
    "inconsistent and are not packaged. All states are per kg body weight",
    "(dose in IU/kg, volume in mL/kg), and the output Cc is FVIII:C in IU/dL",
    "above the pre-dose baseline. The efmoroctocog alfa models are",
    "modellib('Morfini_2024_efmoroctocogAlfa') and",
    "modellib('Morfini_2024_efmoroctocogAlfa_1cmt')."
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
    central = list(
      analyte = "standard half-life recombinant factor VIII (FVIII:C)",
      units = "IU/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 50,
    n_studies = 1,
    disease_state = paste(
      "Severe (FVIII < 1 IU/dL) or moderately severe (FVIII < 2 IU/dL)",
      "haemophilia A without current or past FVIII inhibitors."
    ),
    dose_range = paste(
      "Single intravenous infusion of 40-50 IU/kg standard half-life",
      "recombinant FVIII over 2-3 min after a washout of at least 96 h."
    ),
    regions = "Italy (11 haemophilia treatment centres)",
    notes = paste(
      "Morfini 2024 Results 3.3: 50 of the 173 patients had a comparative",
      "pharmacokinetic study with their previous SHL recombinant FVIII before",
      "switching to efmoroctocog alfa; sampling after the SHL product ran to 48,",
      "72 or 96 h in 15, 24 and 11 patients (Subjects and Methods 2.2). Age,",
      "body weight and race were collected but are not reported; haemophilia A",
      "is X-linked and the cohort is presumed male, but sex is not stated."
    )
  )

  ini({
    # Table 4, OCM 'SHL rFVIII' row (n = 50), means of the individual
    # WinNonlin estimates; units mL/h/kg and mL/kg as printed. In a
    # one-compartment model Vss is the volume of distribution.
    lcl <- fixed(log(3.44)); label("Clearance CL (mL/h/kg)") # Table 4 OCM SHL rFVIII 'Cl (mL/h/kg)' mean = 3.44
    lvc <- fixed(log(47.72)); label("Volume of distribution V (mL/kg)") # Table 4 OCM SHL rFVIII 'Vss (mL/kg)' mean = 47.72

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
