Choi_2019_CKD519_human_brw <- function() {
  description <- paste(
    "Two-compartment PK model with Weibull-type absorption and first-order",
    "elimination for the cholesteryl ester transfer protein (CETP)",
    "inhibitor CKD519 in a 60 kg human (brain weight 1500 g), projected by",
    "brain-weight corrected allometry from the hamster, rat and cynomolgus",
    "monkey interspecies model (Choi 2019 Table 6, 'Brain weight-corrected'",
    "row; the best-fitting allometry), linked to a direct CETP",
    "inhibition model, % inhibition = 100 * C / (IC50 + C), with IC50",
    "transferred from anacetrapib. Oral bioavailability falls with the",
    "mg/kg dose as F = Fmax * (1 - DOSE / (F50 + DOSE)). The paper's",
    "first-in-human comparison found the true bioavailability about",
    "five-fold lower. Sibling projection:",
    "Choi_2019_CKD519_human_simple."
  )
  reference <- paste(
    "Choi S, Han S, Jeon S, Yim DS. Quantitative Prediction of Human",
    "Pharmacokinetics and Pharmacodynamics of CKD519, a Potent Inhibitor of",
    "Cholesteryl Ester Transfer Protein (CETP). Pharmaceutics.",
    "2019;11(7):336. doi:10.3390/pharmaceutics11070336"
  )
  vignette <- "Choi_2019_CKD519"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    DOSE_CKD519_MGKG = list(
      description = "CKD519 dose of the current administration per kilogram of body weight",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the oral bioavailability F = Fmax * (1 - DOSE / (F50 + DOSE))",
        "(Choi 2019 Equation 3 and Table 6), with F50 in mg/kg. For the",
        "60 kg projected human, supply the mg dose divided by 60 (for",
        "example 25 mg -> 0.417 mg/kg)."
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
    species = "human (projected by allometry from hamster, rat and cynomolgus monkey)",
    n_subjects = 0L,
    n_studies = 0L,
    weight_range = "60 kg (single projected subject)",
    disease_state = "Not applicable -- forward projection for a first-in-human study (CKD519 is in development for primary hypercholesterolaemia and mixed hyperlipidaemia)",
    dose_range = "Single oral doses of 5, 10, 25, 50, 125 and 250 mg simulated (Figures 4-5); 25 mg once daily predicted as the efficacious dose",
    regions = "Not applicable",
    notes = paste(
      "No human data entered the model. The PK parameters are the",
      "brain-weight corrected allometry predictions at 60 kg and 1500 g",
      "brain weight (Tables 1 and 6), equal to the Table 5 interspecies",
      "model evaluated there. The CETP-inhibition IC50 is the",
      "anacetrapib in vivo IC50 (22 nM) scaled by the 1.7-fold weaker in",
      "vitro potency of CKD519 (37 nM, 22.24 ng/mL)."
    )
  )

  ini({
    # Choi 2019 Table 6, 'Brain weight-corrected' row. Fixed: arithmetic consequences of the
    # animal fits, not estimates from human data.
    lcl <- fixed(log(0.777)); label("Clearance CL (L/h)") # Table 6 Brain weight-corrected: CL = 0.777 L/h
    lvc <- fixed(log(4.41)); label("Central volume Vc (L)") # Table 6 Brain weight-corrected: Vc = 4.41 L
    lq <- fixed(log(2.39)); label("Intercompartmental clearance Q (L/h)") # Table 6 Brain weight-corrected: Q = 2.39 L/h
    lvp <- fixed(log(48.8)); label("Peripheral volume Vp (L)") # Table 6 Brain weight-corrected: Vp = 48.8 L
    lrate_weibull <- fixed(log(1 / 4.51)); label("Weibull absorption rate-scaling parameter, 1/alpha (1/h)") # Table 6 Brain weight-corrected: alpha = 4.51 h; ra = 1/alpha
    lshape_weibull <- fixed(log(3.11)); label("Weibull absorption shape parameter beta (unitless)") # Table 6 Brain weight-corrected: beta = 3.11
    lfdepot_max <- fixed(log(0.192)); label("Maximum oral bioavailability Fmax (fraction)") # Table 6 Brain weight-corrected: Fmax = 0.192
    lfdepot_dose50 <- fixed(log(10.6)); label("Dose at which bioavailability is half of Fmax, F50 (mg/kg)") # Table 6 Brain weight-corrected: F50 = 10.6

    # CETP inhibition (Section 2.5): % inhibition = 100 * C / (IC50 + C).
    lic50 <- fixed(log(22.24)); label("CKD519 plasma concentration for 50% CETP inhibition, IC50 (ng/mL)") # Section 2.5: 37 nM = 22.24 ng/mL (anacetrapib 22 nM = 13.22 ng/mL x 1.7)

    # IIV is not reported for the projection; the Table 5 interspecies
    # omegas (Brain Weight-Corrected column) are carried forward, read as
    # SD of eta in percent.
    etalcl ~ 0.067081 # Table 5 Brain Weight-Corrected: omega CL = 25.9%
    etalq ~ 0.369664 # Table 5 Brain Weight-Corrected: omega Q = 60.8%
    etalrate_weibull ~ 0.0729 # Table 5 Brain Weight-Corrected: omega alpha = 27.0%
    etalshape_weibull ~ 0.0576 # Table 5 Brain Weight-Corrected: omega beta = 24.0%

    propSd <- fixed(0); label("Proportional residual error; not reported (fraction)") # not reported in the paper
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp)
    rate_weibull <- exp(lrate_weibull + etalrate_weibull)
    shape_weibull <- exp(lshape_weibull + etalshape_weibull)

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

    # CETP inhibition in percent (0-100); no maximum below 100% is assumed.
    ic50 <- exp(lic50)
    cetp_inh <- 100 * Cc / (ic50 + Cc)

    Cc ~ prop(propSd)
  })
}
