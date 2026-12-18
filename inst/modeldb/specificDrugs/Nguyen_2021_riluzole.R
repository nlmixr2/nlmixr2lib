Nguyen_2021_riluzole <- function() {
  description <- "One-compartment population pharmacokinetic model with first-order absorption (ka fixed) and linear elimination for oral riluzole in adults with acute traumatic spinal cord injury (Nguyen 2021). Apparent clearance CL/F and apparent volume V/F both rise with time after the first dose as tv * exp(4 * t / (t50 + t)), with t50 = 800 h for CL/F and 7.89 h for V/F."
  reference <- paste(
    "Nguyen A, Chow DSL, Wu L, Teng YA, Sarkar M, Toups EG, Harrop JS,",
    "Schmitt KM, Johnson MM, Guest JD, Aarabi B, Shaffrey CI, Boakye M,",
    "Frankowski RF, Fehlings MG, Grossman RG. Longitudinal impact of acute",
    "spinal cord injury on clinical pharmacokinetics of riluzole, a potential",
    "neuroprotective agent. J Clin Pharmacol. 2021;61(9):1232-1242.",
    "doi:10.1002/jcph.1876.",
    sep = " "
  )
  vignette <- "Nguyen_2021_riluzole"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # What each ODE state holds, in what amount units, in what biological matrix.
  # Verified against Nguyen 2021 Methods 'Riluzole Treatment and Blood Sampling
  # Protocol' (oral tablets) and 'Liquid Chromatography-Tandem Mass
  # Spectrometry Quantification' (plasma riluzole).
  compartmentData <- list(
    depot = list(analyte = "riluzole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "riluzole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  # The final model carries no covariates; time after the first dose is the
  # solver time `t`, not a data column.
  covariateData <- list()

  covariatesDataExcluded <- list(
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Measured at baseline and on days 3, 7, 10 and 14 and explored as a covariate to explain the rise in CL/F and V/F; 'incorporating serum albumin did not improve the model fitting' (Nguyen 2021 Results, below Table 2). Not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 47L,
    n_studies = 2L,
    n_observations = 227L,
    age_range = "18-70 years (inclusion criterion; the observed range is not reported)",
    disease_state = "Acute traumatic spinal cord injury (ASIA impairment grade A, B or C; injury level C4-T12 in phase 1 and C4-C8 in phase 2/3), riluzole started within 12 hours of injury.",
    dose_range = "Oral riluzole for 14 days. Phase 1 (NCT00876889): 50 mg every 12 hours. Phase 2/3 RISCIS PK substudy (NCT01597518): 100 mg every 12 hours on day 1, then 50 mg every 12 hours for the remaining 13 days.",
    regions = "North America (multicentre)",
    notes = "34 patients from the phase 1 trial and 13 from the ongoing phase 2/3 RISCIS trial; 227 plasma concentrations. Phase 1 sampled 1 h predose and 1-2 h postdose on days 3 and 14; phase 2/3 sampled predose and about 3 h postdose on days 3, 7, 10 and 14 (Nguyen 2021 Methods). Demographic summaries (age, weight, sex) are not reported in the paper. Fitted in Phoenix NLME 8.2 with FOCE-ELS."
  )

  ini({
    # Absorption: ka could not be estimated from peak/trough sampling (99%
    # shrinkage) and was fixed to the value established in ALS patients.
    lka <- fixed(log(5)); label("First-order absorption rate constant ka (1/h)") # Table 2 'ka (h-1)' = 5 (footnote a: fixed); Results 'fixed to 5/h'

    # Apparent clearance: typical value at the first dose, and its rise with
    # time after the first dose. CL/F(t) = CL/F * exp(Imax_CL * t / (t50_CL + t)).
    lcl <- log(38.8); label("Initial apparent clearance CL/F at the first dose (L/h)") # Table 2 'CL/F (L/h)' = 38.8 (RSE 16.3%; bootstrap 95% CI 28.2-54.4)
    cl_time_max <- fixed(4); label("Maximal increase in log(CL/F) with time after first dose, Imax_CL (unitless)") # Table 2 'Imax_CL' = 4 (footnote a: fixed); Table 2 'CL equation'
    lcl_t50 <- log(800); label("Time after first dose at half of the maximal log(CL/F) increase, t50_CL (h)") # Table 2 't50_CL (h)' = 800 (RSE 14%; bootstrap 95% CI 470-1572)

    # Apparent volume: same form, much faster onset.
    lvc <- log(21.4); label("Initial apparent volume of distribution V/F at the first dose (L)") # Table 2 'V/F (L)' = 21.4 (RSE 15.3%; bootstrap 95% CI 14.8-36.0)
    vc_time_max <- fixed(4); label("Maximal increase in log(V/F) with time after first dose, Imax_V (unitless)") # Table 2 'Imax_V' = 4 (footnote a: fixed); Table 2 'V equation'
    lvc_t50 <- log(7.89); label("Time after first dose at half of the maximal log(V/F) increase, t50_V (h)") # Table 2 't50_V (h)' = 7.89 (RSE 49.4%; bootstrap 95% CI 0.62-22.8)

    # IIV, exponential. Table 2 prints CV% on the diagonal (45.1, 42.9) and
    # 41.6 for 'Covariance (CL,V)'. Variances are log(1 + CV^2). The 41.6 is
    # read as a correlation of 0.416: read as a raw covariance (0.416) it
    # implies a correlation of 2.35, which is not admissible.
    # cov = 0.416 * sqrt(0.185152 * 0.168933) = 0.073572.
    etalcl + etalvc ~ c(
      0.185152,
      0.073572, 0.168933
    ) # Table 2 'CL/F IIV (%)' = 45.1, 'V/F IIV (%)' = 42.9, 'Covariance (CL,V)' = 41.6 (read as correlation 0.416)

    # Residual error: Phoenix multiplicative model C = IPRED * (1 + eps).
    propSd <- 0.454; label("Proportional (multiplicative) residual error SD (fraction)") # Table 2 'Multiplicative residual error' = 0.454 (RSE 6.0%; bootstrap 95% CI 0.384-0.517)
  })

  model({
    # Equation 1 / Table 2: PAR(t) = tvPAR * exp(Imax * Time / (t50 + Time)) *
    # exp(eta), where Time is the time after the first dose. The solver time `t`
    # is that time when the first dose is at t = 0.
    ka <- exp(lka)
    cl_t50 <- exp(lcl_t50)
    vc_t50 <- exp(lvc_t50)
    cl <- exp(lcl + etalcl) * exp(cl_time_max * t / (cl_t50 + t))
    vc <- exp(lvc + etalvc) * exp(vc_time_max * t / (vc_t50 + t))

    # Amount-based one-compartment model: the concentration is amount / V(t),
    # so a change in V/F changes the concentration without moving drug.
    kel <- cl / vc
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg, volume in L -> mg/L; x 1000 gives ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
