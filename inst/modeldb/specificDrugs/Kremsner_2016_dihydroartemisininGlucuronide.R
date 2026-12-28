Kremsner_2016_dihydroartemisininGlucuronide <- function() {
  description <- paste(
    "One-compartment population PK model of dihydroartemisinin glucuronide (DHAG) after intravenous",
    "or intramuscular artesunate in African children aged 0.5-10 years with",
    "severe falciparum malaria (Kremsner 2016, base model, Table 3). The",
    "authors assumed 100% conversion of artesunate to dihydroartemisinin and",
    "fitted each analyte with its own one-compartment model: the artesunate",
    "dose enters the DHAG compartment in molar equivalents as an instantaneous",
    "bolus for both routes, with first-order elimination. The same molar dose is the input (the paper prints no formation fraction; Figure 7 curves start at molar dose / V). Volume and",
    "clearance take route-specific typical values and are absolute (not",
    "weight-normalised), so the model describes a child of the cohort mean",
    "weight (14.4 kg). Doses are mg of artesunate and concentrations nmol/L.",
    "Between-subject variability and the additive residual error were",
    "estimated but their magnitudes are not reported, so no etas are declared",
    "and addSd is fixed to 0. Companion models: Kremsner_2016_artesunate (parent) and Kremsner_2016_dihydroartemisinin."
  )
  reference <- paste(
    "Kremsner PG, Adegnika AA, Hounkpatin AB, Zinsou JF, Taylor TE, Chimalizeni Y,",
    "Liomba A, Kombila M, Bouyou-Akotet MK, Mawili Mboumba DP, Agbenyega T,",
    "Ansong D, Sylverken J, Ogutu BR, Otieno GA, Wangwe A, Bojang KA, Okomo U,",
    "Sanya-Isijola F, Newton CR, Njuguna P, Kazungu M, Kerb R, Geditz M,",
    "Schwab M, Velavan TP, Nguetse C, Koehler C, Issifou S, Bolte S, Engleitner T,",
    "Mordmueller B, Krishna S.",
    "Intramuscular Artesunate for Severe Malaria in African Children: A",
    "Multicenter Randomized Controlled Trial.",
    "PLoS Med. 2016;13(1):e1001938. doi:10.1371/journal.pmed.1001938.",
    sep = " "
  )
  vignette <- "Kremsner_2016_artesunate"
  units <- list(time = "h", dosing = "mg", concentration = "nmol/L")

  # The dose record is artesunate in mg. f(central) converts it to umol with
  # the artesunate molar mass; under the authors' complete-conversion
  # assumption one umol of artesunate gives one umol of DHAG, so central holds
  # umol of DHAG and 1000 * central / vc is nmol/L, the unit of the paper's
  # assay and Figure 7.
  compartmentData <- list(
    central = list(analyte = "dihydroartemisinin glucuronide", units = "umol", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    ROUTE_IV = list(
      description = "Administration route indicator (1 = intravenous, 0 = intramuscular)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (intramuscular)",
      notes = paste(
        "Selects the route-specific typical volume and clearance of Kremsner",
        "2016 Table 3: 'Three-dose i.v.' for ROUTE_IV = 1 and 'Three-dose or",
        "five-dose i.m' for ROUTE_IV = 0. The two intramuscular regimens",
        "(4 mg/kg at 0, 24, 48 h and 2.4 mg/kg at 0, 12, 24, 48, 72 h) share one",
        "parameter set. Both routes dose into central as a bolus; the",
        "intramuscular parameters are apparent values (V/F, CL/F; the Results",
        "speak of 'volume of distribution/bioavailability' after i.m. dosing).",
        "The comparator non-IV route is intramuscular, not SC."
      ),
      source_name = "route of administration (Methods, Population PK analysis)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 288L,
    n_studies = 1L,
    age_range = "0.5-10 years",
    age_mean = "3.8 years",
    weight_range = "not reported for the PK subset; ITT cohort mean 14.4 kg (SD 5.5)",
    weight_mean = "14.4 kg (ITT cohort, Table 2)",
    sex_female_pct = 46.9,
    disease_state = paste(
      "Children with severe Plasmodium falciparum malaria (SMAC definition;",
      "parasitemia >= 5,000/uL; 87% also met one or more WHO severe malaria",
      "criteria). ITT geometric mean parasitemia 121,000/uL; mean hemoglobin",
      "8.6 g/dL (Table 2)."
    ),
    dose_range = paste(
      "Total 12 mg/kg artesunate (Artesun, Guilin) as three 4 mg/kg doses at",
      "0, 24 and 48 h intravenously (97 PK patients) or intramuscularly (99), or",
      "five 2.4 mg/kg intramuscular doses at 0, 12, 24, 48 and 72 h (92)."
    ),
    regions = "Gabon (Lambarene, 116 PK patients), Kenya (Kisumu, 84), Ghana (Kumasi, 88)",
    notes = paste(
      "PK substudy of a 1,047-child randomized trial at seven sites in five",
      "African countries (PACTR201102000277177). 851 venous samples, one",
      "randomly allocated time (30, 60, 120, 240 or 360 min) after each of three",
      "doses; LC-MS assay linear over 4-10,000 nM for DHAG. Phoenix NLME 1.2."
    )
  )

  ini({
    # Kremsner 2016 Table 3 ('Population pharmacokinetic analysis of
    # parenteral artesunate in severe malaria', base models), row DHAG.
    lvc_iv <- log(36.6)
    label("DHAG volume of distribution after i.v. artesunate (L)") # Table 3 'Three-dose i.v.' DHAG: 36.6 L (95% CI 32.0-41.3)
    lcl_iv <- log(10.8)
    label("DHAG clearance after i.v. artesunate (L/h)") # Table 3 'Three-dose i.v.' DHAG: 10.8 L/h (95% CI 9.0-12.7)
    lvc_im <- log(66.5)
    label("DHAG apparent volume after i.m. artesunate (L)") # Table 3 'Three-dose or five-dose i.m' DHAG: 66.5 L (95% CI 58.2-74.8)
    lcl_im <- log(10.1)
    label("DHAG apparent clearance after i.m. artesunate (L/h)") # Table 3 'Three-dose or five-dose i.m' DHAG: 10.1 L/h (95% CI 8.3-11.9)

    # Methods 'Population PK analysis': 'one-compartment PK model with
    # additive residual error and an exponential term for interpatient
    # variability'. Neither magnitude is reported anywhere in the paper or
    # its supplements, so no etas are declared and the additive SD is 0.
    addSd <- fixed(0)
    label("Additive residual SD; not reported in source (nmol/L)") # Methods: additive residual error, magnitude not reported
  })

  model({
    vc <- exp(lvc_iv) * ROUTE_IV + exp(lvc_im) * (1 - ROUTE_IV)
    cl <- exp(lcl_iv) * ROUTE_IV + exp(lcl_im) * (1 - ROUTE_IV)

    kel <- cl / vc

    d/dt(central) <- -kel * central

    # Dose in mg of artesunate; 1000 / 384.4 converts mg to umol (artesunate
    # C19H28O8, 384.4 g/mol), the authors' 100% molar conversion. The Figure 7
    # DHAG population-mean curves start at molar dose / V for every arm.
    f(central) <- 1000 / 384.4

    # umol / L -> nmol/L
    Cc <- 1000 * central / vc

    Cc ~ add(addSd)
  })
}
