Na_2022_omeprazole <- function() {
  description <- paste(
    "One-compartment population PK model for oral omeprazole in healthy",
    "elderly subjects stratified by CYP2C19 metabolizer phenotype (Na 2022,",
    "PAGE 30 Abstr 10026). First-order elimination from a single central",
    "compartment with zero-order oral absorption (duration D1 = 1.75 h)",
    "following a fixed absorption lag time (0.64 h). Apparent clearance",
    "(CL/F) differs by CYP2C19 phenotype (EM 7.26 L/h, IM 6.06 L/h, PM",
    "3.79 L/h; encoded via CYP2C19_IM and CYP2C19_PM indicators against",
    "the EM reference); apparent volume of distribution (V/F) is 15.7 L.",
    "Exponential IIV is reported on CL/F only (31.3% CV); unreported IIVs",
    "(V/F, D1, lag time) and the unreported proportional residual error",
    "magnitude are encoded as fixed(0). Dose records into central must",
    "carry rate = -2 so the modelled zero-order duration dur(central)",
    "applies.",
    sep = " "
  )
  reference <- "Na JY, Oh J, Chung JY. Population pharmacokinetic analysis of omeprazole according to CYP2C19 polymorphism in elderly subjects. PAGE 30 (2022) Abstr 10026 [www.page-meeting.org/?abstract=10026]."
  vignette <- "Na_2022_omeprazole"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "omeprazole",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    CYP2C19_IM = list(
      description = "CYP2C19 intermediate-metabolizer phenotype indicator; 1 = IM, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (extensive metabolizer EM when both CYP2C19_IM = 0 and CYP2C19_PM = 0)",
      notes = paste(
        "Time-fixed per subject (germline CYP2C19 polymorphism). Na 2022",
        "reports separate typical CL/F estimates for EM (7.26 L/h, RSE 19%),",
        "IM (6.06 L/h, RSE 10%), and PM (3.79 L/h, RSE 9%). Encoded here",
        "with EM as the reference and cov_cyp2c19_im_cl = 6.06 / 7.26 as the",
        "IM-to-EM clearance ratio so every printed estimate appears literally",
        "in ini(). Cohort distribution: 6 EM, 3 IM, 6 PM (n = 15).",
        sep = " "
      ),
      source_name = "CYP2C19 phenotype (IM)"
    ),
    CYP2C19_PM = list(
      description = "CYP2C19 poor-metabolizer phenotype indicator; 1 = PM, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (extensive metabolizer EM when both CYP2C19_IM = 0 and CYP2C19_PM = 0)",
      notes = paste(
        "Time-fixed per subject (germline CYP2C19 polymorphism). Companion",
        "to CYP2C19_IM; both indicators are 0 for EM (7.26 L/h), and",
        "CYP2C19_PM = 1 selects cov_cyp2c19_pm_cl = 3.79 / 7.26 to give",
        "typical CL/F = 3.79 L/h. Mutually exclusive with CYP2C19_IM.",
        "Cohort distribution: 6 EM, 3 IM, 6 PM (n = 15).",
        sep = " "
      ),
      source_name = "CYP2C19 phenotype (PM)"
    )
  )

  # Covariates screened in stepwise forward selection (p < 0.05) and backward
  # elimination (p < 0.001) per Methods, but not retained in the final model.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in stepwise covariate modeling (Methods; cohort range 65-73 years) and not retained; CYP2C19 phenotype was the only selected covariate (Results).",
      source_name = "age"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in stepwise covariate modeling (Methods; cohort range 147.8-175.8 cm) and not retained; CYP2C19 phenotype was the only selected covariate (Results).",
      source_name = "height"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in stepwise covariate modeling (Methods; cohort range 51.3-85.7 kg) and not retained; CYP2C19 phenotype was the only selected covariate (Results).",
      source_name = "body weight"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    n_observations = 146L,
    age_range = "65-73 years",
    height_range = "147.8-175.8 cm",
    weight_range = "51.3-85.7 kg",
    bmi_range = "21.7-27.9 kg/m^2",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported in abstract",
    cyp2c19_phenotype = c(EM = 6L, IM = 3L, PM = 6L),
    disease_state = "Healthy elderly subjects",
    dose_range = "Single oral dose of omeprazole 20 mg",
    regions = "Republic of Korea (Seoul National University College of Medicine and Hospital, Seoul; Seoul National University Bundang Hospital, Seongnam)",
    notes = paste(
      "Open-label, single-dose, single-sequence study in 15 healthy elderly",
      "subjects (6 CYP2C19 EM, 3 IM, 6 PM) contributing 146 plasma",
      "omeprazole concentrations after a single oral 20 mg dose (PAGE 30",
      "abstract Methods). Model developed in NONMEM v7.4.4 with FOCE-I.",
      "Sex distribution and exact sampling times are not reported in the",
      "abstract. Reference [1] of the abstract (Na et al. 2021, Clin",
      "Pharmacol Drug Dev 10(12):1469-1477, doi:10.1002/cpdd.966) is the",
      "companion clinical PK publication for the same study cohort.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters (PAGE 30 abstract Results). Bioavailability F
    # was not estimated from this oral-only dataset, so the printed 'CL' and
    # 'V' are apparent oral parameters CL/F and V/F.
    lcl   <- log(7.26);        label("Apparent oral clearance CL/F in CYP2C19 extensive metabolizers (L/h)") # Results: CL in EM = 7.26 L/hr (RSE 19%)
    lvc   <- log(15.7);        label("Apparent volume of distribution V/F (L)")                             # Results: V = 15.7 L (RSE 6%)
    ld1   <- log(1.75);        label("Duration of zero-order absorption D1 (h)")                            # Results: D1 = 1.75 hr (RSE 10%)
    ltlag <- fixed(log(0.64)); label("Absorption lag time (h)")                                             # Results: absorption lag time fixed to 0.64 hr

    # Covariate effects: separate typical CL/F per CYP2C19 phenotype
    # expressed as exact ratios relative to the EM reference (7.26 L/h) so
    # that all three printed CL estimates appear literally here.
    cov_cyp2c19_im_cl <- 6.06 / 7.26; label("CYP2C19 IM-to-EM ratio on apparent clearance CL/F (unitless)")   # Results: CL in IM = 6.06 L/hr (RSE 10%) / CL in EM = 7.26 L/hr
    cov_cyp2c19_pm_cl <- 3.79 / 7.26; label("CYP2C19 PM-to-EM ratio on apparent clearance CL/F (unitless)")   # Results: CL in PM = 3.79 L/hr (RSE 9%) / CL in EM = 7.26 L/hr

    # Inter-individual variability (Methods: exponential error model; Results:
    # IIV of CL = 31.3% CV). Exact log-normal variance omega^2 = log(1 + CV^2)
    # = log(1 + 0.313^2) = 0.0934621. IIV on V/F, D1, and lag time is not
    # reported in the abstract and is set to zero (see vignette Errata).
    etalcl   ~ 0.0934621 # Results: IIV of CL = 31.3% CV (exponential); log(1 + 0.313^2) = 0.0934621
    etalvc   ~ fixed(0)  # Not reported in abstract
    etald1   ~ fixed(0)  # Not reported in abstract
    etaltlag ~ fixed(0)  # Not reported in abstract

    # Residual error (Methods: proportional random-effects model; magnitude
    # not reported in the abstract, so encoded as fixed(0); see vignette Errata).
    propSd <- fixed(0); label("Proportional residual error; not published in abstract (fraction)") # Methods: proportional residual variability; magnitude not reported in abstract
  })

  model({
    # 1. Derived covariate term: CYP2C19 phenotype multiplier on CL/F.
    #    Mutually exclusive binary indicators: EM = (0, 0) -> 1;
    #    IM = (1, 0) -> 6.06 / 7.26; PM = (0, 1) -> 3.79 / 7.26.
    cyp2c19_cl <- 1 +
      (cov_cyp2c19_im_cl - 1) * CYP2C19_IM +
      (cov_cyp2c19_pm_cl - 1) * CYP2C19_PM

    # 2. Individual PK parameters
    cl   <- exp(lcl + etalcl) * cyp2c19_cl
    vc   <- exp(lvc + etalvc)
    d1   <- exp(ld1 + etald1)
    tlag <- exp(ltlag + etaltlag)

    # 3. Micro-constant
    kel <- cl / vc

    # 4. ODE system: one-compartment first-order elimination with zero-order
    #    absorption directly into central over duration d1 after lag tlag.
    #    Dose records into central must carry rate = -2 so rxode2 uses
    #    dur(central) <- d1.
    d/dt(central) <- -kel * central

    # 5. Absorption duration and lag time
    dur(central)  <- d1
    alag(central) <- tlag

    # 6. Observation and error (dose mg / volume L = mg/L = ug/mL)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
