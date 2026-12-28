Owen_2010_bendamustine_m3 <- function() {
  description <- paste(
    "Two-compartment population PK model for M3 (gamma-hydroxy-bendamustine),",
    "the active CYP1A2-formed metabolite of intravenous bendamustine, in",
    "adults with rituximab-refractory indolent B-cell non-Hodgkin's",
    "lymphoma (Owen 2010). Fitted SEPARATELY from the parent model: the",
    "bendamustine dose enters the M3 central compartment as a zero-order",
    "formation input of fitted duration after a fitted lag time, and every",
    "clearance and volume is APPARENT (divided by the unknown fraction of",
    "the dose converted to M3). Exponential IIV on CL, Vc and Vp,",
    "proportional residual error, no covariates."
  )
  reference <- paste(
    "Owen JS, Melhem M, Passarell JA, D'Andrea D, Darwish M, Kahl B.",
    "Bendamustine pharmacokinetic profile and exposure-response",
    "relationships in patients with indolent non-Hodgkin's lymphoma.",
    "Cancer Chemother Pharmacol. 2010;66(6):1039-1049.",
    "doi:10.1007/s00280-010-1254-8."
  )
  vignette <- "Owen_2010_bendamustine"
  dosing <- "central_m3"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    central_m3 = list(
      analyte = "gamma-hydroxy-bendamustine (M3)",
      units = "mg (bendamustine-dose equivalents scaled by the unknown fraction metabolised to M3)",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_m3 = list(
      analyte = "gamma-hydroxy-bendamustine (M3)",
      units = "mg (bendamustine-dose equivalents scaled by the unknown fraction metabolised to M3)",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 77,
    n_studies = 1,
    n_observations = 302,
    age_range = "31-84 years",
    age_median = "58.0 years",
    weight_range = "44-151 kg",
    weight_median = "86.6 kg",
    bsa_median = "2.0 m^2",
    sex_female_pct = 35.1,
    race_ethnicity = c(Caucasian = 88.3, Black = 6.5, Hispanic = 1.3, Other = 2.6),
    disease_state = "Rituximab-refractory indolent B-cell non-Hodgkin's lymphoma",
    dose_range = "Bendamustine HCl 120 mg/m2 as a 60-minute IV infusion on Days 1 and 2 of six 21-day cycles",
    regions = "North America (multicentre phase 3 study)",
    notes = "Owen 2010 Table 1 (total dataset, M3 column)."
  )

  ini({
    # Owen 2010 Table 2, M3 column. Footnote b: 'All parameters for M3 and M4
    # are apparent values based on f, the fraction metabolized to each
    # moiety' (CL/Fm, V/Fm).
    lcl_m3 <- log(347); label("Apparent M3 clearance CL/Fm (L/h)") # Table 2: CL = 347 L/h (6.5 %SEM)
    lvc_m3 <- log(209); label("Apparent M3 central volume V1/Fm (L)") # Table 2: V1 = 209 L (8.4 %SEM)
    lq_m3 <- log(6.60); label("Apparent M3 intercompartmental clearance Q1/Fm (L/h)") # Table 2: Q1 = 6.60 L/h (12.1 %SEM)
    lvp_m3 <- log(26.1); label("Apparent M3 peripheral volume V2/Fm (L)") # Table 2: V2 = 26.1 L (15.9 %SEM)
    ld1_m3 <- log(1.07); label("Duration of zero-order M3 formation (h)") # Table 2: 'Duration of metabolite formation' = 1.07 h (3.3 %SEM)
    ltlag_m3 <- log(0.198); label("M3 formation lag time (h)") # Table 2: 'Formation lag time' = 0.198 h (3.4 %SEM)

    # %CV -> omega^2 = (CV/100)^2 (see Owen_2010_bendamustine.R).
    etalcl_m3 ~ 0.036902 # Table 2: IIV on CL 19.21 %CV -> 0.1921^2
    etalvc_m3 ~ 0.038416 # Table 2: IIV on V1 19.60 %CV -> 0.1960^2
    etalvp_m3 ~ 0.150001 # Table 2: IIV on V2 38.73 %CV -> 0.3873^2

    propSd_m3 <- 0.3674; label("Proportional residual error on M3 (fraction)") # Table 2: RV = 36.74 %CV (17.9 %SEM)
  })

  model({
    cl_m3 <- exp(lcl_m3 + etalcl_m3)
    vc_m3 <- exp(lvc_m3 + etalvc_m3)
    q_m3 <- exp(lq_m3)
    vp_m3 <- exp(lvp_m3 + etalvp_m3)
    d1_m3 <- exp(ld1_m3)
    tlag_m3 <- exp(ltlag_m3)

    kel_m3 <- cl_m3 / vc_m3
    k12_m3 <- q_m3 / vc_m3
    k21_m3 <- q_m3 / vp_m3

    d/dt(central_m3) <- -kel_m3 * central_m3 - k12_m3 * central_m3 + k21_m3 * peripheral1_m3
    d/dt(peripheral1_m3) <- k12_m3 * central_m3 - k21_m3 * peripheral1_m3

    # The bendamustine dose record (amt in mg, rate = -2) is the M3
    # formation input: zero-order over d1_m3 after a lag of tlag_m3.
    dur(central_m3) <- d1_m3
    alag(central_m3) <- tlag_m3

    Cc_m3 <- central_m3 / vc_m3 * 1000
    Cc_m3 ~ prop(propSd_m3)
  })
}
