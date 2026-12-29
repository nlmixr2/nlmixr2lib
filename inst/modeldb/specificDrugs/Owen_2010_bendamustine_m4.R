Owen_2010_bendamustine_m4 <- function() {
  description <- paste(
    "One-compartment population PK model for M4 (N-desmethyl-bendamustine),",
    "the active CYP1A2-formed metabolite of intravenous bendamustine, in",
    "adults with rituximab-refractory indolent B-cell non-Hodgkin's",
    "lymphoma (Owen 2010). Fitted SEPARATELY from the parent model: the",
    "bendamustine dose enters the M4 compartment as a zero-order formation",
    "input of fitted duration (no lag), and clearance and volume are",
    "APPARENT (divided by the unknown fraction of the dose converted to",
    "M4). Correlated exponential IIV on CL and V, proportional residual",
    "error, no covariates."
  )
  reference <- paste(
    "Owen JS, Melhem M, Passarell JA, D'Andrea D, Darwish M, Kahl B.",
    "Bendamustine pharmacokinetic profile and exposure-response",
    "relationships in patients with indolent non-Hodgkin's lymphoma.",
    "Cancer Chemother Pharmacol. 2010;66(6):1039-1049.",
    "doi:10.1007/s00280-010-1254-8."
  )
  vignette <- "Owen_2010_bendamustine"
  dosing <- "central_m4"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    central_m4 = list(
      analyte = "N-desmethyl-bendamustine (M4)",
      units = "mg (bendamustine-dose equivalents scaled by the unknown fraction metabolised to M4)",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 74,
    n_studies = 1,
    n_observations = 254,
    age_range = "31-84 years",
    age_median = "57.5 years",
    weight_range = "44-151 kg",
    weight_median = "86.8 kg",
    bsa_median = "2.0 m^2",
    sex_female_pct = 36.5,
    race_ethnicity = c(Caucasian = 89.2, Black = 6.8, Hispanic = 0, Other = 2.7),
    disease_state = "Rituximab-refractory indolent B-cell non-Hodgkin's lymphoma",
    dose_range = "Bendamustine HCl 120 mg/m2 as a 60-minute IV infusion on Days 1 and 2 of six 21-day cycles",
    regions = "North America (multicentre phase 3 study)",
    notes = "Owen 2010 Table 1 (total dataset, M4 column)."
  )

  ini({
    # Owen 2010 Table 2, M4 column; all values apparent (CL/Fm, V/Fm).
    lcl_m4 <- log(3890); label("Apparent M4 clearance CL/Fm (L/h)") # Table 2: CL = 3890 L/h (8.5 %SEM)
    lvc_m4 <- log(3490); label("Apparent M4 volume of distribution V/Fm (L)") # Table 2: V1 = 3490 L (12.8 %SEM)
    ld1_m4 <- log(1.27); label("Duration of zero-order M4 formation (h)") # Table 2: 'Duration of metabolite formation' = 1.27 h (0.3 %SEM)

    # %CV -> omega^2 = (CV/100)^2. Table 2 prints the CL-V covariance 0.527
    # directly; with these variances it is a correlation of 0.948, whereas
    # the exact lognormal conversion log(1 + CV^2) would give an impossible
    # correlation of 1.20 -- which is how the (CV/100)^2 convention is
    # identified.
    etalcl_m4 + etalvc_m4 ~ c(0.395012, 0.527, 0.783048) # Table 2: IIV on CL 62.85 %CV, on V1 88.49 %CV, covariance 0.527 (31.1 %SEM)

    propSd_m4 <- 0.3479; label("Proportional residual error on M4 (fraction)") # Table 2: RV = 34.79 %CV (12.1 %SEM)
  })

  model({
    cl_m4 <- exp(lcl_m4 + etalcl_m4)
    vc_m4 <- exp(lvc_m4 + etalvc_m4)
    d1_m4 <- exp(ld1_m4)

    kel_m4 <- cl_m4 / vc_m4

    d/dt(central_m4) <- -kel_m4 * central_m4

    # The bendamustine dose record (amt in mg, rate = -2) is the M4
    # formation input: zero-order over d1_m4, starting at the dose time.
    dur(central_m4) <- d1_m4

    Cc_m4 <- central_m4 / vc_m4 * 1000
    Cc_m4 ~ prop(propSd_m4)
  })
}
