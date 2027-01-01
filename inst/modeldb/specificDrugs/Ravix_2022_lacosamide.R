Ravix_2022_lacosamide <- function() {
  description <- paste(
    "One-compartment population PK model for oral and intravenous lacosamide",
    "in adults and children older than 4 years with epilepsy, with allometric",
    "body weight scaling on clearance and volume and a power creatinine",
    "clearance effect on clearance (PAGE 30, 2022, Abstract 10027).",
    sep = " "
  )
  reference <- paste(
    "Ravix A, Andre P, Novy J, Csajka C, Guidi M. Population pharmacokinetic",
    "study of lacosamide in children and adults with epilepsy. PAGE 30 (2022)",
    "Abstr 10027 [www.page-meeting.org/?abstract=10027].",
    sep = " "
  )
  vignette <- "Ravix_2022_lacosamide"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used for allometric scaling on CL and Vc to describe adults and",
        "children simultaneously (Methods). The abstract does not print the",
        "allometric exponents or reference weight; theory-based exponents",
        "(0.75 on CL, 1 on Vc) and a 70 kg reference weight are assumed.",
        "Cohort body-weight range is not reported in the abstract.",
        sep = " "
      ),
      source_name = "WT"
    ),
    CRCL = list(
      description = "Creatinine clearance (Cockcroft-Gault in adults, modified Schwartz in children)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Estimated with the Cockcroft-Gault formula in adults and the modified",
        "Schwartz formula in children >4 years (Methods). The abstract does not",
        "state whether pediatric Schwartz estimates were de-indexed by body",
        "surface area before pooling with adult mL/min values. Typical reference",
        "is 100 mL/min (Results: 5.5% increase in CL for a 10% increase in CrCL",
        "relative to typical CrCL 100 mL/min). Functional form is not printed;",
        "a power form (CRCL / 100)^cov_crcl_cl with cov_crcl_cl = log(1.055)/log(1.1)",
        "~= 0.562 is inferred.",
        sep = " "
      ),
      source_name = "CrCL"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "lacosamide",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "lacosamide",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 73L,
    n_observations = 154L,
    n_studies = 1L,
    age_range = ">4 years (63 adults and 10 children >4 years; exact range not reported in abstract)",
    weight_range = "not reported in abstract",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in abstract",
    disease_state = "Epilepsy (chronic epilepsy and status epilepticus under routine therapeutic drug monitoring)",
    dose_range = paste(
      "Oral or intravenous lacosamide; adults: median maintenance dose 200 mg",
      "(range 25-400 mg) once to three times daily; children >4 years: median",
      "maintenance dose 100 mg (range 20-200 mg) twice daily.",
      sep = " "
    ),
    renal_function = "CrCL estimated by Cockcroft-Gault (adults) and modified Schwartz (children); typical reference 100 mL/min (cohort range not reported in abstract)",
    regions = "Switzerland (Lausanne University Hospital)",
    notes = paste(
      "Retrospective routine TDM analysis of 130 plasma lacosamide",
      "concentrations from 63 adults and 24 from 10 children >4 years at",
      "Lausanne University Hospital (PAGE 30, 2022, Abstr 10027 Methods and",
      "Results). Baseline demographic distributions (exact age, weight, sex,",
      "race, CrCL range) are not published in the conference abstract.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters (base model estimates, PAGE 30 Abstr 10027
    # Results). Oral and IV data were analysed jointly; oral bioavailability was
    # estimated at 100%. Reference 70 kg WT (assumed) and 100 mL/min CrCL.
    lka <- log(2.1)
    label("First-order oral absorption rate constant (1/h)") # PAGE 30 Abstr 10027 Results: base model ka = 2.1 h^-1
    lcl <- log(1.5)
    label("Typical clearance at 70 kg and CrCL 100 mL/min (L/h)") # PAGE 30 Abstr 10027 Results: base model CL = 1.5 L/h
    lvc <- log(40.8)
    label("Typical central volume of distribution at 70 kg (L)") # PAGE 30 Abstr 10027 Results: base model V = 40.8 L
    lfdepot <- log(1)
    label("Absolute oral bioavailability (fraction)") # PAGE 30 Abstr 10027 Results: oral bioavailability estimated at 100%

    # Allometric body weight scaling (reference 70 kg). Abstract Methods states
    # allometric scaling of body weight on PK parameters without printing
    # exponents or reference weight; theory-based 0.75 (CL) and 1 (Vc) assumed.
    cov_wt_cl <- fixed(0.75)
    label("Allometric body weight exponent on CL, assumed theory-based (unitless)") # Assumed theory-based allometry; exponents not printed in PAGE 30 Abstr 10027
    cov_wt_vc <- fixed(1)
    label("Allometric body weight exponent on Vc, assumed theory-based (unitless)") # Assumed theory-based allometry; exponents not printed in PAGE 30 Abstr 10027

    # CrCL covariate on CL. Abstract Results reports a 5.5% increase in CL for a
    # 10% increase in CrCL relative to 100 mL/min; power form inferred:
    # 1.1^cov_crcl_cl = 1.055 => cov_crcl_cl = log(1.055) / log(1.1) ~= 0.5618.
    cov_crcl_cl <- log(1.055) / log(1.1)
    label("Power exponent of (CRCL / 100) on CL, inferred from 5.5% CL increase per 10% CrCL increase (unitless)") # PAGE 30 Abstr 10027 Results: 5.5% CL increase per 10% CrCL increase around 100 mL/min

    # Inter-individual variability on CL (base model). Log-normal variance
    # omega^2 = log(0.39^2 + 1) = 0.1416 from 39% CV. IIV on V, ka, and F were
    # not reported in the abstract and are omitted (zero-variance diagonals
    # would make OMEGA singular in rxSolve).
    etalcl ~ log(0.39^2 + 1) # PAGE 30 Abstr 10027 Results: base model IIV on CL = 39% CV

    # Residual error is not reported in the abstract; encoded as fixed(0) rather
    # than a class-typical placeholder. See vignette Assumptions and deviations.
    propSd <- fixed(0)
    label("Proportional residual error; not reported in abstract (fraction)") # Not reported in PAGE 30 Abstr 10027; encoded as zero
  })

  model({
    # Individual PK parameters
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (CRCL / 100)^cov_crcl_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc

    # Elimination micro-constant
    kel <- cl / vc

    # One-compartment ODE system: dose oral into depot, IV into central
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Oral bioavailability
    f(depot) <- exp(lfdepot)

    # Central plasma lacosamide concentration (mg/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
