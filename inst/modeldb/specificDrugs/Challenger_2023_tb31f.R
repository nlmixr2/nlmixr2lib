Challenger_2023_tb31f <- function() {
  description <- "Three-compartment population PK model with first-order subcutaneous absorption for the anti-Pfs48/45 transmission-blocking monoclonal antibody TB31F in healthy malaria-naive adults, with allometric weight scaling (age-dependent clearance exponent for the paediatric extrapolation) and the sigmoid transmission-reducing activity (TRA) of the central concentration"
  reference <- paste(
    "Challenger JD, van Beek SW, ter Heine R, van der Boor SC, Charles GD, Smit MJ,",
    "Ockenhouse C, Aponte JJ, McCall MBB, Jore MM, Churcher TS, Bousema T. Modeling the",
    "Impact of a Highly Potent Plasmodium falciparum Transmission-Blocking Monoclonal",
    "Antibody in Areas of Seasonal Malaria Transmission. J Infect Dis. 2023;228(2):212-223.",
    "doi:10.1093/infdis/jiad101"
  )
  vignette <- "Challenger_2023_tb31f"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling to 70 kg was built into the model from the start of development",
        "(Supplementary Methods): exponent 1 on V1, V2 and V3 and 0.75 on CL, Q and Q2 in",
        "the fitted adult model (control stream WTV = (WT/70)**1, WTCL = (WT/70)**0.75).",
        "Baseline weight of the first-in-human participants."
      ),
      source_name = "WT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Selects the allometric exponent on the clearance parameters (CL, Q, Q2) for the",
        "paediatric extrapolation (Supplementary Methods, after Mahmood 2020): 0.75 from 5",
        "years of age, 0.9 for 2 to 5 years and 1.0 for 6 months to 2 years. All fitted",
        "participants were adults, so AGE does not change the fitted model; it only selects",
        "the exponent used in the paper's simulations in children."
      ),
      source_name = "AGE"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "TB31F", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "TB31F", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "TB31F", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "TB31F", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "adults (healthy volunteers; demographics in van der Boor 2022)",
    weight_range = "not reported in Challenger 2023",
    disease_state = "healthy malaria-naive adult volunteers",
    dose_range = "0.1, 1, 3 and 10 mg/kg IV, and 100 mg SC (two injection sites); single dose",
    regions = "Netherlands (single-centre first-in-human trial)",
    notes = paste(
      "First-in-human dose-escalation trial of TB31F (van der Boor 2022, Lancet Infect Dis):",
      "25 participants in five arms of 5; one SC participant was excluded for implausibly low",
      "concentrations, leaving 275 PK samples from 24 participants (Challenger 2023 Methods",
      "'Data' and Results). Samples pre-dose, at the end of infusion, 1, 3 and 6 h and days",
      "1, 2, 7, 14, 21, 28, 56 and 84. Serum TB31F by ELISA against recombinant R0.6C.",
      "The paper extrapolates the model to African children aged >= 6 months and adults",
      "using a weight-for-age model; that simulated population is not the fitted one."
    )
  )

  ini({
    # Final estimates: Supplementary NONMEM control stream for the final PK model
    # ($THETA / $OMEGA / $SIGMA), which round to Supplementary Table 1.
    lcl <- log(0.0051)
    label("Clearance for a 70 kg adult (L/h)") # $THETA(1) 0.0051; Supplementary Table 1 'Clearance (L/h)' 0.0051 (95% CI 0.0045-0.0058)
    lvc <- log(2.57)
    label("Central volume V1 for a 70 kg adult (L)") # $THETA(2) 2.57; Supplementary Table 1 'Central volume (L)' 2.57 (2.19-3.00)
    lvp <- log(0.944)
    label("First peripheral volume V2 for a 70 kg adult (L)") # $THETA(3) 0.944; Supplementary Table 1 'Peripheral volume 1 (L)' 0.94 (0.61-1.27)
    lq <- log(0.172)
    label("Intercompartmental clearance Q (central-peripheral1) for a 70 kg adult (L/h)") # $THETA(4) 0.172; Supplementary Table 1 'Inter-compartmental clearance 1 (L/h)' 0.17 (0.07-0.34)
    lfdepot <- log(0.541)
    label("Subcutaneous bioavailability (fraction)") # $THETA(5) 0.541 (F3); Supplementary Table 1 0.54 (0.45-0.67); Results 0.54
    lka <- log(0.0128)
    label("First-order subcutaneous absorption rate constant (1/h)") # $THETA(6) 0.0128; Supplementary Table 1 0.013 (0.010-0.015); MAT = 1/ka = 3.26 d, Results 'mean absorption time ... 3.2 days'
    lvp2 <- log(1.47)
    label("Second peripheral volume V3 for a 70 kg adult (L)") # $THETA(7) 1.47; Supplementary Table 1 'Peripheral volume 2 (L)' 1.47 (1.17-1.78)
    lq2 <- log(0.0078)
    label("Intercompartmental clearance Q2 (central-peripheral2) for a 70 kg adult (L/h)") # $THETA(8) 0.0078; Supplementary Table 1 'Inter-compartmental clearance 2 (L/h)' 0.0078 (0.0034-0.0164)

    # Allometric exponents (fixed; Supplementary Methods). The fitted adult model
    # uses 0.75 on every clearance term; the paediatric extrapolation switches the
    # clearance exponent by age band.
    cov_wt_vc_vp <- fixed(1)
    label("Allometric exponent on V1, V2 and V3 (unitless)") # control stream WTV = (WT/70)**1; Supplementary Methods 'exponents of respectively 1 and 0.75 for volume and clearance'
    cov_wt_cl_q_agege5 <- fixed(0.75)
    label("Allometric exponent on CL, Q and Q2 from 5 years of age (unitless)") # control stream WTCL = (WT/70)**0.75; Supplementary Methods 'An exponent of 0.75 was used from the age of 5 years onwards'
    cov_wt_cl_q_age2to5 <- fixed(0.9)
    label("Allometric exponent on CL, Q and Q2 for 2 to 5 years of age (unitless)") # Supplementary Methods 'For younger children 2 to 5 years ... exponents of 0.9'
    cov_wt_cl_q_agelt2 <- fixed(1)
    label("Allometric exponent on CL, Q and Q2 below 2 years of age (unitless)") # Supplementary Methods '6 months to 2 years of age ... 1.0'

    # Transmission-reducing activity (final PD control stream; EMAX fixed to 1 in code)
    lic50 <- log(2.18)
    label("TB31F concentration giving 50% transmission-reducing activity (mg/L)") # PD $THETA(1) EC50 2.18; Supplementary Table 1 'IC50 (mg/L)' 2.18 (2.12-2.24)
    hill <- 3.05
    label("Hill coefficient of the TRA concentration-response (unitless)") # PD $THETA(2) HILL 3.05; Supplementary Table 1 'Hill factor' 3.05 (2.94-3.15)

    # IIV: $OMEGA BLOCK(2) 0.0863 / 0.0797 / 0.117 -> 30.0% and 35.2% CV, correlation 0.79
    # (Supplementary Table 1 'IIV clearance (%CV)' 30.0, 'IIV central volume (%CV)' 35.2,
    # 'Correlation clearance-central volume (%)' 79)
    etalcl + etalvc ~ c(0.0863, 0.0797, 0.117)

    # Residual error: $SIGMA 0.0337 on Y = IPRED + IPRED*ERR(1); SD = sqrt(0.0337) = 0.183576.
    # Supplementary Table 1 'Proportional residual error (%)' 18.5 = sqrt(exp(0.0337) - 1).
    propSd <- 0.183576
    label("Proportional residual error (fraction)")
  })

  model({
    # Age-dependent allometric exponent on the clearance terms (Supplementary
    # Methods; ages in years). Adults take the fitted exponent 0.75.
    cov_wt_cl_q <- cov_wt_cl_q_agege5 * (AGE >= 5) +
      cov_wt_cl_q_age2to5 * (AGE >= 2) * (AGE < 5) +
      cov_wt_cl_q_agelt2 * (AGE < 2)
    wtcl <- (WT / 70)^cov_wt_cl_q
    wtv <- (WT / 70)^cov_wt_vc_vp

    cl <- exp(lcl + etalcl) * wtcl
    vc <- exp(lvc + etalvc) * wtv
    vp <- exp(lvp) * wtv
    q <- exp(lq) * wtcl
    vp2 <- exp(lvp2) * wtv
    q2 <- exp(lq2) * wtcl
    ka <- exp(lka)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # Control stream $DES: CMT 1 central, 2 peripheral, 3 SC depot, 4 second peripheral
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # SC doses into depot (F3 = THETA(5)); IV doses into central (F1 = 1)
    f(depot) <- exp(lfdepot)

    Cc <- central / vc

    # Transmission-reducing activity: fractional reduction of the mean oocyst count
    # in mosquitoes fed on serum at concentration Cc (Supplementary Methods; Figure 1C)
    ic50 <- exp(lic50)
    TRA <- Cc^hill / (Cc^hill + ic50^hill)

    Cc ~ prop(propSd)
  })
}
