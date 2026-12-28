Koole_2023_padsevonil <- function() {
  description <- "Exposure-occupancy model for brain synaptic vesicle glycoprotein 2A (SV2A) occupancy by padsevonil in healthy volunteers, measured by [11C]-UCB-J PET after single oral doses (Koole 2023). Hyperbolic Emax function of the average plasma padsevonil concentration over the PET scan (CAV). Typical-value model: the source reports the population EC50 only, with no inter-individual variability and no residual error. The output ro is the occupancy in percent; maximal occupancy is not printed in the source and is fixed at 100 percent."
  reference <- paste(
    "Koole M, Lacroix B, Tang C, Chanteux H, Maguire RP, Van Laere K.",
    "Evaluating the pharmacodynamic effects of padsevonil in healthy volunteers",
    "using simultaneous [11C]-UCB-J PET and MR Arterial Spin Labeling",
    "measurements. Neurosci Appl. 2023;2:101133.",
    "doi:10.1016/j.nsa.2023.101133.",
    sep = " "
  )
  vignette <- "Koole_2023_padsevonil"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    CAV = list(
      description = "Average plasma padsevonil concentration over the PET-MR scan",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Cavg = AUC / delta-t from the plasma samples taken at the start, the middle and the end of the 90-min post-dose PET-MR scan, AUC by the trapezoidal rule (Koole 2023 Data processing). The averaging window is the PET scan, not a dosing interval. Values below 0.5 ng/mL were below the limit of quantification and excluded from the fit. Set to 0 for a baseline (drug-free) scan.",
      source_name = "Cavg"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    n_observations = "15 post-dose SV2A occupancy measures with a quantifiable Cavg (17 post-dose scans, 2 below the limit of quantification)",
    age_range = "20-54 years (mean 27.6, SD 10.0)",
    sex_female_pct = 20,
    disease_state = "Healthy volunteers.",
    dose_range = "Single oral padsevonil doses of 6.25, 12.5, 25 and 100 mg.",
    studies = "Adaptive-design [11C]-UCB-J PET-MR dose-occupancy study, University Hospital Leuven.",
    notes = "Each subject had a baseline PET-MR scan and one or two post-dose scans 2 to 30 h after the dose (Koole 2023 Study design and Table 1). Occupancy was derived from the change in the [11C]-UCB-J distribution volume, estimated with arterial input. Weight is not reported."
  )

  ini({
    # Koole 2023 Results: 'population EC50 for PSL was estimated as 3.1 ng/mL
    # with a 95% confidence interval of [2.0-4.2]'; NONMEM 7.3.0 (Data processing).
    lec50 <- log(3.1); label("Average plasma concentration giving half-maximal SV2A occupancy (ng/mL)") # Results: EC50 = 3.1 ng/mL [2.0-4.2]
    # Not printed in Koole 2023; occupancy is bounded by 100 percent and the
    # observed occupancies reach 99.3 percent (Table 1, subject 05).
    lemax <- fixed(log(100)); label("Maximal SV2A occupancy (%)") # assumed; not reported in the source
  })

  model({
    ec50 <- exp(lec50)
    emax <- exp(lemax)

    # Hill coefficient 1: Results print EC90 = 27.9 ng/mL = 9 x EC50, which is
    # the hyperbolic (Hill = 1) Emax relationship.
    ro <- emax * CAV / (ec50 + CAV)
  })
}
