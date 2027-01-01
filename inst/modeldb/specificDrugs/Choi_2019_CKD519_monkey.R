Choi_2019_CKD519_monkey <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). Two-compartment PK model with Weibull-type",
    "absorption and first-order elimination for the cholesteryl ester",
    "transfer protein (CETP) inhibitor CKD519 after single intravenous or",
    "oral doses in female cynomolgus monkeys (Choi 2019). Oral bioavailability falls",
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
    species = "cynomolgus monkey",
    n_subjects = 16L,
    n_studies = 1L,
    weight_range = "3 kg average body weight (Table 1)",
    sex_female_pct = 100,
    disease_state = "Healthy animals (preclinical PK study)",
    dose_range = "0.1 mg/kg intravenous infusion, or 1, 5 or 30 mg/kg oral solution, single dose in the fasted state",
    regions = "South Korea (ChongKunDang laboratory)",
    notes = paste(
      "Plasma sampled before and at 0.083, 0.25, 0.5, 1, 2, 4, 6, 8, 12, 24,",
      "48 and 72 h; four monkeys per dose group (Table 2)."
    )
  )

  ini({
    lcl <- log(0.0344); label("Clearance CL (L/h)") # Table 3 monkey: CL = 0.0344 L/h (RSE 24.0%)
    lvc <- log(0.383); label("Central volume Vc (L)") # Table 3 monkey: Vc = 0.383 L (RSE 74.7%)
    lq <- log(0.0895); label("Intercompartmental clearance Q (L/h)") # Table 3 monkey: Q = 0.0895 L/h (RSE 49.9%)
    lvp <- log(3.40); label("Peripheral volume Vp (L)") # Table 3 monkey: Vp = 3.40 L (RSE 51.5%)
    lrate_weibull <- log(1 / 5.44); label("Weibull absorption rate-scaling parameter, 1/alpha (1/h)") # Table 3 monkey: alpha = 5.44 h (RSE 11.8%); ra = 1/alpha
    lshape_weibull <- log(3.54); label("Weibull absorption shape parameter beta (unitless)") # Table 3 monkey: beta = 3.54 (RSE 6.50%)
    lfdepot_max <- log(0.18); label("Maximum oral bioavailability Fmax (fraction)") # Table 3 monkey: Fmax = 0.18 (RSE 27.4%)
    lfdepot_dose50 <- log(12.3); label("Dose at which bioavailability is half of Fmax, F50 (mg/kg)") # Table 3 monkey: F50 = 12.3 (RSE 35.4%)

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
