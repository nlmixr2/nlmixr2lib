Choi_2019_CKD519_rat <- function() {
  description <- paste(
    "Preclinical (rat). Two-compartment PK model with Weibull-type",
    "absorption and first-order elimination for the cholesteryl ester",
    "transfer protein (CETP) inhibitor CKD519 after single intravenous or",
    "oral doses in female rats (Choi 2019). Oral bioavailability falls",
    "with the mg/kg dose as F = Fmax * (1 - DOSE / (F50 + DOSE)). Typical",
    "values only (Table 3); the paper reports neither between-animal",
    "variability nor residual error for the per-species fits."
  )
  reference <- paste(
    "Choi S, Han S, Jeon S, Yim DS. Quantitative Prediction of Human",
    "Pharmacokinetics and Pharmacodynamics of CKD519, a Potent Inhibitor of",
    "Cholesteryl Ester Transfer Protein (CETP). Pharmaceutics.",
    "2019;11(7):336. doi:10.3390/pharmaceutics11070336"
  )
  vignette <- "Choi_2019_CKD519"
  # oral doses into depot; IV doses into central.
  dosing <- c("depot", "central")
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    DOSE_CKD519_MGKG = list(
      description = "CKD519 dose of the current administration per kilogram of body weight",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the oral bioavailability F = Fmax * (1 - DOSE / (F50 + DOSE))",
        "(Choi 2019 Equation 3), with F50 in mg/kg. Must equal the oral dose",
        "amount divided by the animal's body weight. Has no effect on",
        "intravenous doses, which enter the central compartment directly."
      ),
      source_name = "dose"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "CKD519", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "CKD519", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "CKD519", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rat",
    n_subjects = 20L,
    n_studies = 1L,
    weight_range = "0.25 kg average body weight (Table 1)",
    sex_female_pct = 100,
    disease_state = "Healthy animals (preclinical PK study)",
    dose_range = "0.5 mg/kg intravenous infusion, or 5, 15 or 45 mg/kg oral solution, single dose in the fasted state",
    regions = "South Korea (ChongKunDang laboratory)",
    notes = paste(
      "Plasma sampled before and at 0.083, 0.25, 0.5, 1, 2, 4, 8 and 24 h;",
      "five rats per dose group (Table 2). Strain not reported."
    )
  )

  ini({
    lcl <- log(0.0326); label("Clearance CL (L/h)") # Table 3 rat: CL = 0.0326 L/h (RSE 5.58%)
    lvc <- log(0.0287); label("Central volume Vc (L)") # Table 3 rat: Vc = 0.0287 L (RSE 6.41%)
    lq <- log(0.0404); label("Intercompartmental clearance Q (L/h)") # Table 3 rat: Q = 0.0404 L/h (RSE 12.0%)
    lvp <- log(0.285); label("Peripheral volume Vp (L)") # Table 3 rat: Vp = 0.285 L (RSE 8.21%)
    lrate_weibull <- log(1 / 3.86); label("Weibull absorption rate-scaling parameter, 1/alpha (1/h)") # Table 3 rat: alpha = 3.86 h (RSE 3.94%); ra = 1/alpha
    lshape_weibull <- log(2.59); label("Weibull absorption shape parameter beta (unitless)") # Table 3 rat: beta = 2.59 (RSE 4.59%)
    lfdepot_max <- log(0.43); label("Maximum oral bioavailability Fmax (fraction)") # Table 3 rat: Fmax = 0.43 (RSE 18.5%)
    lfdepot_dose50 <- log(5.09); label("Dose at which bioavailability is half of Fmax, F50 (mg/kg)") # Table 3 rat: F50 = 5.09 (RSE 23.2%)

    propSd <- fixed(0); label("Proportional residual error; not reported (fraction)") # not reported for the per-species fits
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    rate_weibull <- exp(lrate_weibull)
    shape_weibull <- exp(lshape_weibull)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Weibull absorption rate WB = (beta/alpha) * (t/alpha)^(beta - 1)
    # (Equation 4), written with ra = 1/alpha and gam1 = beta. t is the time
    # since the oral dose; WB is 0 before the first oral dose.
    tOral <- tad(depot)
    wb <- 0
    if (tOral > 0) wb <- shape_weibull * rate_weibull * (rate_weibull * tOral)^(shape_weibull - 1)

    d/dt(depot) <- -wb * depot
    d/dt(central) <- wb * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Equations 3 and 5: the oral dose times F enters the absorption
    # compartment; F50 and the dose are in mg/kg.
    fdepot_max <- exp(lfdepot_max)
    d50_fdepot <- exp(lfdepot_dose50)
    f(depot) <- fdepot_max * (1 - DOSE_CKD519_MGKG / (d50_fdepot + DOSE_CKD519_MGKG))

    # Dose in mg over volume in L gives mg/L; x 1000 gives ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
