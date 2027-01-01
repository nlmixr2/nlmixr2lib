Choi_2019_CKD519_interspecies_simple <- function() {
  description <- paste(
    "Preclinical (hamster + rat + cynomolgus monkey). Interspecies",
    "two-compartment PK model with Weibull-type absorption and first-order",
    "elimination for the cholesteryl ester transfer protein (CETP)",
    "inhibitor CKD519, fitted jointly to single intravenous and oral doses",
    "in all three species with simple body-weight allometry on every",
    "disposition parameter: CL = a * WT^b and Q = a * WT^b with estimated",
    "exponents, Vc and Vp proportional to WT (Choi 2019, Table 5, 'Simple",
    "Allometry'). WT is the species-average body weight. Oral",
    "bioavailability falls with the mg/kg dose as F = Fmax * (1 - DOSE /",
    "(F50 + DOSE)). The brain-weight corrected sibling",
    "Choi_2019_CKD519_interspecies_brw fitted the same data better."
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
    WT = list(
      description = "Average body weight of the species",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Species-level, not individual: the paper scales by the average body",
        "weight of each species in its in vivo studies (Choi 2019 Equation 2",
        "and Table 1): hamster 0.15 kg, rat 0.25 kg, cynomolgus monkey 3 kg;",
        "the human projection used 60 kg. Enters as an unnormalised power,",
        "so the typical values are the parameter at WT = 1 kg."
      ),
      source_name = "BW"
    ),
    DOSE_CKD519_MGKG = list(
      description = "CKD519 dose of the current administration per kilogram of body weight",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the oral bioavailability F = Fmax * (1 - DOSE / (F50 + DOSE))",
        "(Choi 2019 Equation 3 and Table 5), with F50 in mg/kg. Must equal the",
        "oral dose amount divided by body weight. Has no effect on",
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
    species = "hamster + rat + cynomolgus monkey",
    n_subjects = 66L,
    n_studies = 3L,
    weight_range = "species averages 0.15 kg (hamster), 0.25 kg (rat), 3 kg (cynomolgus monkey) (Table 1)",
    sex_female_pct = 100,
    disease_state = "Healthy animals (preclinical PK studies)",
    dose_range = paste(
      "Single doses in the fasted state. Hamster 0.5 mg/kg IV or 3, 15, 45",
      "mg/kg oral (n = 30); rat 0.5 mg/kg IV or 5, 15, 45 mg/kg oral",
      "(n = 20); monkey 0.1 mg/kg IV or 1, 5, 30 mg/kg oral (n = 16)."
    ),
    regions = "South Korea (ChongKunDang laboratory)",
    notes = paste(
      "Pooled data of the three per-species studies (Choi 2019 Section 2.2,",
      "Table 2). One of the two final interspecies models; the paper",
      "projects human PK with both (Table 6)."
    )
  )

  ini({
    lcl <- log(0.0308); label("Allometric coefficient of CL: clearance at WT = 1 kg (L/h)") # Table 5 Simple Allometry: theta1 = 0.0308 (bootstrap 90% CI 0.0259-0.0379)
    cov_wt_cl <- 0.525; label("Allometric exponent of WT on CL (unitless)") # Table 5 Simple Allometry: theta2 = 0.525 (0.469-0.586)
    lvc <- log(0.0755); label("Allometric coefficient of Vc: central volume at WT = 1 kg (L)") # Table 5 Simple Allometry: theta3 = 0.0755 (0.0628-0.0943)
    cov_wt_vc <- fixed(1); label("Allometric exponent of WT on Vc (unitless)") # Table 5 Simple Allometry: theta4 = 1 (fix)
    lq <- log(0.0549); label("Allometric coefficient of Q: intercompartmental clearance at WT = 1 kg (L/h)") # Table 5 Simple Allometry: theta5 = 0.0549 (0.0392-0.0760)
    cov_wt_q <- 0.670; label("Allometric exponent of WT on Q (unitless)") # Table 5 Simple Allometry: theta6 = 0.670 (0.504-0.833)
    lvp <- log(0.829); label("Allometric coefficient of Vp: peripheral volume at WT = 1 kg (L)") # Table 5 Simple Allometry: theta7 = 0.829 (0.724-0.999)
    cov_wt_vp <- fixed(1); label("Allometric exponent of WT on Vp (unitless)") # Table 5 Simple Allometry: theta8 = 1 (fix)
    lrate_weibull <- log(1 / 4.50); label("Weibull absorption rate-scaling parameter, 1/alpha (1/h)") # Table 5 Simple Allometry: alpha = 4.50 h (4.21-4.80); ra = 1/alpha
    lshape_weibull <- log(3.01); label("Weibull absorption shape parameter beta (unitless)") # Table 5 Simple Allometry: beta = 3.01 (bootstrap median 3.10, 2.89-3.32)
    lfdepot_max <- log(0.183); label("Maximum oral bioavailability Fmax (fraction)") # Table 5 Simple Allometry: Fmax = 0.183 (0.151-0.219)
    lfdepot_dose50 <- log(11.9); label("Dose at which bioavailability is half of Fmax, F50 (mg/kg)") # Table 5 Simple Allometry: F50 = 11.9 (9.55-16.2)

    # IIV: Table 5 reports omega (%) for CL, Q, alpha and beta; read as
    # omega = SD of eta in percent, so variance = (omega/100)^2.
    etalcl ~ 0.183184 # Table 5 Simple Allometry: omega CL = 42.8%
    etalq ~ 0.057121 # Table 5 Simple Allometry: omega Q = 23.9%
    etalrate_weibull ~ 0.073441 # Table 5 Simple Allometry: omega alpha = 27.1%
    etalshape_weibull ~ 0.431649 # Table 5 Simple Allometry: omega beta = 65.7%

    propSd <- fixed(0); label("Proportional residual error; not reported (fraction)") # not reported in the paper
  })

  model({
    # Equation 2 and Table 5: parameter = a * BW^b, not normalised.
    cl <- exp(lcl + etalcl) * WT^cov_wt_cl
    vc <- exp(lvc) * WT^cov_wt_vc
    q <- exp(lq + etalq) * WT^cov_wt_q
    vp <- exp(lvp) * WT^cov_wt_vp
    # The paper puts the eta on alpha; on ra = 1/alpha it changes sign,
    # which leaves its normal distribution unchanged.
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
    Cc ~ prop(propSd)
  })
}
