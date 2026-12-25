Greene_2020_S_ketoprofen_tilapia <- function() {
  description <- paste(
    "Preclinical (Nile tilapia).",
    "One-compartment PK model with first-order absorption and first-order",
    "elimination for the S-enantiomer of ketoprofen in Nile tilapia",
    "(Oreochromis niloticus) following a single 8 mg/kg intramuscular (IM)",
    "injection of 50:50 racemic ketoprofen (= 4 mg/kg = 4000 ug/kg",
    "S-ketoprofen; Greene 2020, Table 2, S-Enantiomer). Individual fish",
    "profiles were fitted in Phoenix WinNonlin v8.4 and summarised by a",
    "standard two-stage (STS) approach as arithmetic mean, SD, and CV%.",
    "The log-normal medians and inter-individual variances in ini() are",
    "moment-matched directly to the Table 2 means and CV% values",
    "(median = mean / sqrt(1 + CV^2), omega^2 = log(1 + CV^2)) using",
    "K01 (ka), Clearance (CL/F), and VD/F (vc). Per-kg normalisation:",
    "dosing in ug/kg of S-ketoprofen (4000 ug/kg for an 8 mg/kg racemic",
    "dose) over VD/F in mL/kg gives plasma concentrations directly in",
    "ug/mL. Residual error was not reported and is fixed at zero. See",
    "sibling models Greene_2020_R_ketoprofen_tilapia (R-enantiomer),",
    "Greene_2020_ketoprofen_trout_iv, and Greene_2020_ketoprofen_trout_im.",
    sep = " "
  )
  reference <- paste(
    "Greene W, Mylniczenko ND, Storms T, Burns CM, Lewbart GA, Byrd L,",
    "Papich MG.",
    "Pharmacokinetics of Ketoprofen in Nile Tilapia (Oreochromis niloticus)",
    "and Rainbow Trout (Oncorhynchus mykiss).",
    "Front Vet Sci. 2020;7:585324.",
    "doi:10.3389/fvets.2020.585324.",
    sep = " "
  )
  vignette <- "Greene_2020_ketoprofen"

  # Per-kg normalisation: Table 2 reports VD/F in mL/kg and Clearance in
  # mL/h/kg, so dosing in ug/kg (4000 ug/kg S-ketoprofen from 8 mg/kg 50:50
  # racemate) yields central / vc directly in ug/mL.
  units <- list(
    time = "h",
    dosing = "ug/kg",
    concentration = "ug/mL"
  )

  compartmentData <- list(
    depot = list(
      analyte = "S-ketoprofen",
      units = "ug/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "S-ketoprofen",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "Nile tilapia (Oreochromis niloticus)",
    n_subjects = 12L,
    n_studies = 1L,
    weight_range = "mean 733 g (range not reported)",
    disease_state = "Clinically healthy",
    dose_range = paste(
      "Single 8 mg/kg IM injection of 50:50 racemic ketoprofen",
      "(Ketofen 100 mg/mL injectable solution, Zoetis Inc.), corresponding",
      "to 4 mg/kg (4000 ug/kg) of S-ketoprofen"
    ),
    regions = "United States (Mote Marine Laboratory, Florida)",
    water_temperature = "28 C",
    co_medication = "None (manual restraint without anesthesia during sampling)",
    notes = paste(
      "12 Nile tilapia acclimated 36 h in individually labelled floating",
      "baskets inside a 6,814 L recirculating tank at 28 C. Serial caudal",
      "tail-vein blood sampling at 0, 0.5, 1, 2, 4, 8, 12, and 24 h.",
      "Chiral HPLC assay separating R- and S-ketoprofen enantiomers.",
      "Higher S-enantiomer exposure vs R-enantiomer reflects either slower",
      "elimination of S-ketoprofen or chiral inversion from R to S.",
      "Minor transient skin darkening around injection site in 2/12 fish,",
      "resolved after 1 h. Standard two-stage (STS) one-compartment fits",
      "in Phoenix WinNonlin v8.4. See Greene 2020 Methods and Table 2."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Structural parameters -- Greene 2020 Table 2, 'S-Enantiomer' block.
    # WinNonlin STS reports arithmetic mean, SD, and CV% across n = 12
    # fish. For a log-normal distribution with arithmetic mean m and CV,
    # the log-scale median is log(m / sqrt(1 + CV^2)) and log-scale
    # variance is log(1 + CV^2). Using CL/F ('Clearance') and VD/F with
    # K01 preserves the dose/AUC identity (4000 ug/kg racemic half-dose
    # confirmed by 4000/510.37 * (1 + 0.5575^2) = 10.27 vs Table 2
    # Clearance = 10.29 mL/h/kg).
    # ------------------------------------------------------------------
    lka <- log(4.80 / sqrt(1 + 1.8508^2)); label("First-order IM absorption rate constant K01 (1/h)") # Table 2, S-Enantiomer: K01 mean = 4.80 1/hr, SD = 8.89, CV = 185.08%
    lcl <- log(10.29 / sqrt(1 + 0.6257^2)); label("Apparent clearance CL/F (mL/h/kg)") # Table 2, S-Enantiomer: Clearance mean = 10.29 mL/hr/kg, SD = 6.44, CV = 62.57%
    lvc <- log(80.16 / sqrt(1 + 0.4530^2)); label("Apparent volume of distribution VD/F (mL/kg)") # Table 2, S-Enantiomer: VD/F mean = 80.16 mL/kg, SD = 36.31, CV = 45.30%

    # ------------------------------------------------------------------
    # Inter-individual variability -- diagonal log-normal variances
    # moment-matched to Table 2 STS CV% values via omega^2 = log(1 + CV^2).
    # STS does not estimate parameter-parameter correlations.
    # ------------------------------------------------------------------
    etalka ~ log(1 + 1.8508^2) # Table 2, S-Enantiomer: K01 CV = 185.08%
    etalcl ~ log(1 + 0.6257^2) # Table 2, S-Enantiomer: Clearance CV = 62.57%
    etalvc ~ log(1 + 0.4530^2) # Table 2, S-Enantiomer: VD/F CV = 45.30%

    # ------------------------------------------------------------------
    # Residual error -- not reported by the WinNonlin STS summary in
    # Table 2; fixed at zero rather than inventing a variance.
    # ------------------------------------------------------------------
    propSd <- fixed(0); label("Proportional residual error; not reported (fraction)") # Residual error not reported in Table 2 STS summary
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # ug/kg divided by mL/kg gives ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
