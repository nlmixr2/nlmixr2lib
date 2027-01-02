Choi_2019_CKD519_interspecies_brw <- function() {
  description <- paste(
    "Preclinical (hamster + rat + cynomolgus monkey). Interspecies",
    "two-compartment PK model with Weibull-type absorption and first-order",
    "elimination for the cholesteryl ester transfer protein (CETP)",
    "inhibitor CKD519, fitted jointly to single intravenous and oral doses",
    "in all three species with brain-weight corrected allometry on the",
    "clearances, CL = a * WT^b / WT_BRAIN and Q = a * WT^b / WT_BRAIN with",
    "estimated exponents, and Vc and Vp proportional to WT (Choi 2019, Table",
    "5, 'Brain Weight-Corrected'; the best-fitting interspecies structure,",
    "Table 4). WT and WT_BRAIN are species averages. Oral bioavailability",
    "falls with the mg/kg dose as F = Fmax * (1 - DOSE / (F50 + DOSE)). The",
    "simple-allometry sibling is Choi_2019_CKD519_interspecies_simple."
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
    WT_BRAIN = list(
      description = "Average brain weight of the species",
      units = "g",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Species-level physiological constant used as a correction factor in",
        "brain-weight allometry, parameter = a * BW^b / BrW (Choi 2019",
        "Equation 10 and Table 1): hamster 1.4 g, rat 1.8 g, cynomolgus",
        "monkey 74 g, human 1500 g. Divides CL and Q only."
      ),
      source_name = "BrW"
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
    weight_range = "species averages 0.15 kg (hamster), 0.25 kg (rat), 3 kg (cynomolgus monkey); brain weights 1.4, 1.8 and 74 g (Table 1)",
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
      "Table 2). The best-fitting of six interspecies clearance structures",
      "(Table 4, OFV 4608.67 vs 4670.56 for simple allometry); the paper",
      "projects human PK with both this and the simple-allometry model",
      "(Table 6)."
    )
  )

  ini({
    lcl <- log(0.488); label("Allometric coefficient of CL: clearance x brain weight at WT = 1 kg (L/h*g)") # Table 5 Brain Weight-Corrected: theta1 = 0.488 (bootstrap 90% CI 0.420-0.588)
    cov_wt_cl <- 1.90; label("Allometric exponent of WT on CL (unitless)") # Table 5 Brain Weight-Corrected: theta2 = 1.90 (1.83-1.95)
    lvc <- log(0.0735); label("Allometric coefficient of Vc: central volume at WT = 1 kg (L)") # Table 5 Brain Weight-Corrected: theta3 = 0.0735 (0.0626-0.0954)
    cov_wt_vc <- fixed(1); label("Allometric exponent of WT on Vc (unitless)") # Table 5 Brain Weight-Corrected: theta4 = 1 (fix)
    lq <- log(0.846); label("Allometric coefficient of Q: intercompartmental clearance x brain weight at WT = 1 kg (L/h*g)") # Table 5 Brain Weight-Corrected: theta5 = 0.846 (0.595-1.16)
    cov_wt_q <- 2.04; label("Allometric exponent of WT on Q (unitless)") # Table 5 Brain Weight-Corrected: theta6 = 2.04 (1.85-2.21)
    lvp <- log(0.813); label("Allometric coefficient of Vp: peripheral volume at WT = 1 kg (L)") # Table 5 Brain Weight-Corrected: theta7 = 0.813 (0.719-0.960)
    cov_wt_vp <- fixed(1); label("Allometric exponent of WT on Vp (unitless)") # Table 5 Brain Weight-Corrected: theta8 = 1 (fix)
    lrate_weibull <- log(1 / 4.51); label("Weibull absorption rate-scaling parameter, 1/alpha (1/h)") # Table 5 Brain Weight-Corrected: alpha = 4.51 h (4.21-4.80); ra = 1/alpha
    lshape_weibull <- log(3.11); label("Weibull absorption shape parameter beta (unitless)") # Table 5 Brain Weight-Corrected: beta = 3.11 (2.79-3.38)
    lfdepot_max <- log(0.192); label("Maximum oral bioavailability Fmax (fraction)") # Table 5 Brain Weight-Corrected: Fmax = 0.192 (0.159-0.229)
    lfdepot_dose50 <- log(10.6); label("Dose at which bioavailability is half of Fmax, F50 (mg/kg)") # Table 5 Brain Weight-Corrected: F50 = 10.6 (8.89-14.8)

    # IIV: Table 5 reports omega (%) for CL, Q, alpha and beta; read as
    # omega = SD of eta in percent, so variance = (omega/100)^2.
    etalcl ~ 0.067081 # Table 5 Brain Weight-Corrected: omega CL = 25.9%
    etalq ~ 0.369664 # Table 5 Brain Weight-Corrected: omega Q = 60.8% (bootstrap median printed as 0.579)
    etalrate_weibull ~ 0.0729 # Table 5 Brain Weight-Corrected: omega alpha = 27.0%
    etalshape_weibull ~ 0.0576 # Table 5 Brain Weight-Corrected: omega beta = 24.0%

    propSd <- fixed(0); label("Proportional residual error; not reported (fraction)") # not reported in the paper
  })

  model({
    # Equations 9-10 and Table 5: volumes = a * BW^b; clearances =
    # a * BW^b / BrW (brain weight in g), not normalised.
    cl <- exp(lcl + etalcl) * WT^cov_wt_cl / WT_BRAIN
    vc <- exp(lvc) * WT^cov_wt_vc
    q <- exp(lq + etalq) * WT^cov_wt_q / WT_BRAIN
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
