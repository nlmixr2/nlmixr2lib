Walters_2021_frunevetmab_cat <- function() {
  description <- paste(
    "Preclinical/clinical veterinary (cat).",
    "Two-compartment linear population PK model for frunevetmab (a felinized",
    "anti-NGF monoclonal antibody) in osteoarthritic cats following intravenous",
    "and subcutaneous administration, with first-order subcutaneous absorption,",
    "estimated subcutaneous bioavailability (59.2%), and estimated body-weight",
    "power scaling on clearances and volumes referenced to 5.4 kg (Walters 2021)"
  )
  reference <- paste(
    "Walters RR, Boucher JF, De Toni F. Pharmacokinetics and Immunogenicity of",
    "Frunevetmab in Osteoarthritic Cats Following Intravenous and Subcutaneous",
    "Administration. Front Vet Sci. 2021;8:687448.",
    "doi:10.3389/fvets.2021.687448.",
    sep = " "
  )
  vignette <- "Walters_2021_frunevetmab_cat"
  # Clearances in Table 4 (mL/h) are converted to L/h to match the L volumes
  # (Vc, Vp). With doses in mg and volumes in L, central / vc gives mg/L,
  # which equals ug/mL (the unit of the free-frunevetmab plasma ELISA).
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/mL"
  )
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(
      analyte = "frunevetmab",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "frunevetmab",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "frunevetmab",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline body weight in kg, normalized to the median baseline body",
        "weight of 5.4 kg across the pooled feline dataset (Walters 2021",
        "Materials and Methods, 'NLME Model Building'). Applied as a power",
        "covariate (WT / 5.4)^cov_wt_cl_q on CL and Q, and (WT / 5.4)^cov_wt_vc_vp",
        "on Vc and Vp.",
        sep = " "
      ),
      source_name = "bw"
    )
  )

  population <- list(
    species = "cat (Felis catus; target veterinary species)",
    n_subjects = 265L,
    n_studies = 3L,
    n_observations = 777L,
    age_range = "5-14 years (laboratory PK study; field study age range not reported)",
    weight_range = "3.3-9.9 kg (laboratory PK study; field study weight range not reported)",
    weight_median = "5.4 kg",
    sex_female_pct = NA_real_,
    disease_state = paste(
      "Naturally-occurring osteoarthritis (10 shelter cats in the laboratory",
      "PK study) and degenerative joint disease (255 client-owned cats in the",
      "pilot and pivotal field studies)",
      sep = " "
    ),
    dose_range = paste(
      "3.0 mg/kg IV and SC crossover at a 28-day interval (laboratory PK study,",
      "n = 10); 1.0-2.8 mg/kg (1 or 2 mL of 7 mg/mL solution) every 28 days",
      "for 2 doses IV/SC (n = 39) or SC/SC (n = 39) in the pilot field study",
      "and 3 doses SC/SC/SC (n = 177) in the pivotal field study",
      sep = " "
    ),
    regions = "Canada (Quebec, laboratory PK study); multi-center field studies",
    notes = paste(
      "Pooled NLME dataset of 777 plasma samples from 265 cats across three",
      "studies (Walters 2021 Results, 'Pharmacokinetic Model' and Tables 1-3).",
      "Laboratory PK study: 10 neutered mixed-breed cats (4 males, 6 females;",
      "3.3-9.9 kg; 5-14 years) sampled up to 672 h after each crossover dose.",
      "Field studies collected trough samples at 28 +/- 3, 56 +/- 3, and (pivotal",
      "only) 84 +/- 3 days; sex distribution and weight range of field cats are",
      "not tabulated in this paper. Free frunevetmab was assayed by ELISA",
      "(range 0.2-10 ug/mL, LLOQ 0.2 ug/mL). Missing samples, BLQ samples,",
      "non-evaluable animals, and the 4/259 (1.5%) drug-treated cats with",
      "treatment-emergent or exposure-affecting immunogenicity were excluded",
      "from the NLME analysis.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters at the 5.4 kg reference body weight
    # (Walters 2021 Table 4 and Results, 'NLME Parameter Estimates').
    # CL and Q are tabulated in mL/h and converted here to L/h (/ 1000) so
    # all disposition rates and volumes share consistent L and h units.
    lka <- log(0.0139)
    label("Subcutaneous absorption rate constant (1/h)") # Table 4, row 'Ka (1/h)' = 0.0139 (SE 0.00968, RSE 69.6%)

    lcl <- log(0.000648)
    label("Systemic clearance at 5.4 kg body weight (L/h)") # Table 4, row 'CL (mL/h)' = 0.648 (SE 0.0954, RSE 14.7%); 0.648 mL/h = 0.000648 L/h

    lvc <- log(0.127)
    label("Central volume of distribution at 5.4 kg body weight (L)") # Table 4, row 'Vc (L)' = 0.127 (SE 0.0422, RSE 33.2%)

    lq <- log(0.00527)
    label("Inter-compartmental clearance at 5.4 kg body weight (L/h)") # Table 4, row 'Q (mL/h)' = 5.27 (SE 3.55, RSE 67.4%); 5.27 mL/h = 0.00527 L/h

    lvp <- log(0.0852)
    label("Peripheral volume of distribution at 5.4 kg body weight (L)") # Table 4, row 'Vp (L)' = 0.0852 (SE 0.00265, RSE 3.11%)

    lfdepot <- log(0.592)
    label("Subcutaneous absolute bioavailability (fraction)") # Table 4, row 'F' = 0.592 (SE 0.0283, RSE 4.78%)

    # Estimated body-weight power exponents (Walters 2021 Equation E1 and Table 4)
    cov_wt_cl_q <- 1.18
    label("Body-weight power exponent on CL and Q (unitless)") # Table 4, row 'Theta_bw,cl' = 1.18 (SE 0.0121, RSE 1.03%)

    cov_wt_vc_vp <- 1.29
    label("Body-weight power exponent on Vc and Vp (unitless)") # Table 4, row 'Theta_bw,V' = 1.29 (SE 0.00272, RSE 0.211%)

    # Inter-individual variability (Walters 2021 Table 4, 'BSV (% CV)').
    # Methods ('NLME Model Building') specifies a full 5x5 variance-covariance
    # matrix Omega on (ka, CL, Vc, Q, Vp) with log-normal random effects
    # exp(eta), and no BSV on F (could not be estimated with acceptable
    # precision). Off-diagonal covariances were not published in Table 4 or
    # text (no supplementary material exists), so diagonal variances
    # omega^2 = log(CV^2 + 1) are encoded here.
    etalka ~ 0.074960 # Table 4, row 'Ka (1/h)', BSV = 27.9% CV; log(0.279^2 + 1) = 0.074960
    etalcl ~ 0.105761 # Table 4, row 'CL (mL/h)', BSV = 33.4% CV; log(0.334^2 + 1) = 0.105761
    etalvc ~ 0.012688 # Table 4, row 'Vc (L)', BSV = 11.3% CV; log(0.113^2 + 1) = 0.012688
    etalq ~ 0.077043 # Table 4, row 'Q (mL/h)', BSV = 28.3% CV; log(0.283^2 + 1) = 0.077043
    etalvp ~ 0.004050 # Table 4, row 'Vp (L)', BSV = 6.37% CV; log(0.0637^2 + 1) = 0.004050

    # Residual unexplained variability (Walters 2021 Methods and Table 4).
    # Exponential error model Y = Cc * exp(eps), eps ~ N(0, sigma^2), reported
    # as 25.4% CV -> sigma = sqrt(log(0.254^2 + 1)) = 0.25004.
    expSd <- 0.25004
    label("Exponential residual error SD on log-concentration scale (unitless)") # Table 4, row 'Exponential Residual Error (% CV)' = 25.4; sqrt(log(0.254^2 + 1))
  })

  model({
    # 1. Body-weight allometric scaling factors (reference median weight 5.4 kg)
    wt_cl <- (WT / 5.4)^cov_wt_cl_q
    wt_v <- (WT / 5.4)^cov_wt_vc_vp

    # 2. Individual PK parameters (Walters 2021 Methods, Equation E1)
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * wt_cl
    vc <- exp(lvc + etalvc) * wt_v
    q <- exp(lq + etalq) * wt_cl
    vp <- exp(lvp + etalvp) * wt_v

    # 3. Micro-constants (1/h)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment linear ODE system with first-order SC absorption
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Subcutaneous bioavailability (IV doses enter central with F = 1)
    f(depot) <- exp(lfdepot)

    # 6. Observation and exponential (log-normal) residual error
    # central in mg / vc in L = mg/L = ug/mL
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
