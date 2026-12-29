Wang_2023_rifaximin_mouse <- function() {
  description <- "Preclinical (mouse, lactating CD-1). Two-compartment model for rifaximin in the mammary gland after a single intramammary injection into the fourth gland (Wang 2023). The gland tissue is the central compartment: the dose enters it as a bolus and the observation is the gland-tissue concentration in ug/g, so the volumes are in g of tissue and the clearances in g/h. Wang 2023 fitted the two-compartment model in WinNonlin separately to the naive-pooled concentrations of each of four dose groups (50, 100, 200 and 400 ug/gland, six glands per time point) and printed the four fits with their mean and SD in Table 3; this model carries the mean row (V1 = 2.11 g, CL1 = 0.27 g/h, V2 = 0.56 g, CL2 = 0.97 g/h). The mean is the parameter set the paper carried into its PK/PD integration: solving this model for the 12 dosing regimens of the infection study and dividing AUC0-24 by the MIC90 of 8 ug/mL reproduces every AUC/MIC value of Supplementary Table 8 to within 0.1%. Table 3 prints the CL1 mean as '2.07 +/- 0.04', a misprint for 0.27: the four per-dose CL1 values (0.29, 0.21, 0.30, 0.29) average 0.2725 with SD 0.044, and only 0.27 reproduces Supplementary Table 8. Wang 2023 reports no between-animal variability or residual error, so the model has no etas and propSd is held at zero. Companion PK/PD-index model from the same paper: Wang_2023_rifaximin_aucmic."
  reference <- paste(
    "Wang H, Chen C, Liu C, Chen X, Zhang J, Wang Y, Han M, Liu Y, Li X. (2023).",
    "A PK/PD model for the evaluation of clinical rifaximin dosage for the treatment of",
    "dairy cow mastitis induced by Escherichia coli.",
    "BMC Veterinary Research 19:16.",
    "doi:10.1186/s12917-022-03564-2. PMID: 36681807. PMCID: PMC9863146.",
    sep = " "
  )
  vignette <- "Wang_2023_rifaximin"
  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ug/g"
  )

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "rifaximin",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "rifaximin",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (lactating CD-1)",
    n_subjects = 120L,
    n_studies = 1L,
    weight_range = "30-45 g",
    sex_female_pct = 100,
    disease_state = "healthy lactating mice (PK study); the offspring were removed before dosing",
    dose_range = "single intramammary injection of 50, 100, 200 or 400 ug/gland into a gland of the fourth pair",
    regions = "China (Beijing)",
    notes = "Wang 2023 Materials and methods (Animals; Pharmacokinetics): 120 lactating CD-1 mice, 30 per dose group, anaesthetised with pentobarbital and injected with a micro-syringe under a dissecting microscope. Gland tissue was sampled destructively at 5, 10, 15, 30 and 45 min and 1, 4, 8, 10, 12 and 24 h (six glands per time point; Supplementary Tables 4-7 list the concentrations at 0.08-24 h) and assayed by HPLC-UV (LOQ 0.4 ug/g). The two glands of the fourth pair are treated as independent samples. Each dose group was fitted separately by naive pooling in WinNonlin; the model was chosen over one compartment on AIC and goodness of fit."
  )

  ini({
    # Wang 2023 Table 3, 'two-compartment models', mean +/- SD across the
    # four dose groups (last column). Units are not printed; they follow
    # from the gland-tissue concentration in ug/g and the dose in ug, and
    # Dose / V1 reproduces the Table 3 2-cmt Cmax of each group (for
    # example 50 / 1.85 = 27.03 versus 27.08).
    lvc <- log(2.11)
    label("Central (gland) volume of distribution V1 (g)") # Wang 2023 Table 3, V1 mean = 2.11 +/- 0.28
    lcl <- log(0.27)
    label("Elimination clearance from the gland CL1 (g/h)") # Wang 2023 Table 3, CL1 per dose 0.29, 0.21, 0.30, 0.29; mean printed as 2.07 +/- 0.04 (misprint for 0.27, see description)
    lvp <- log(0.56)
    label("Peripheral volume of distribution V2 (g)") # Wang 2023 Table 3, V2 mean = 0.56 +/- 0.15
    lq <- log(0.97)
    label("Intercompartmental clearance CL2 (g/h)") # Wang 2023 Table 3, CL2 mean = 0.97 +/- 0.38

    # Wang 2023 reports no residual-error model for the WinNonlin fits.
    propSd <- fixed(0)
    label("Proportional residual SD on gland concentration; not reported in Wang 2023 (fraction)") # Wang 2023 Results, Pharmacokinetics: no residual error printed
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # The intramammary dose is a bolus into the gland (central).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
