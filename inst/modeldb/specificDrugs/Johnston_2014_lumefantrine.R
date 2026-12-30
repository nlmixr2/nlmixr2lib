# Lumefantrine pharmacokinetic / asexual-stage pharmacodynamic layer of the
# within-host Plasmodium falciparum transmission model of Johnston 2014
# (PLoS Comput Biol 10:e1003434; doi:10.1371/journal.pcbi.1003434).

Johnston_2014_lumefantrine <- function() {
  description <- paste(
    "Lumefantrine PK/PD layer of the within-host Plasmodium falciparum",
    "transmission model of Johnston 2014, used to drive the asexual-stage",
    "parasite reduction ratio (PRR) of artemether-lumefantrine. Two-compartment",
    "disposition with first-order absorption after a 2 h lag, parameterised",
    "on the macro scale (alpha, beta, k21) with the Mae La regimen-B typical",
    "values of Ezzet 2000, and a dose-specific relative bioavailability for",
    "each of the six Coartem doses (4 tablets x 120 mg lumefantrine at",
    "0, 8, 24, 32, 48 and 56 h). Between-subject variability on F, V, ka and",
    "alpha follows the authors' bounded two-sided uniform multiplier (with",
    "probability 0.5 a factor drawn uniformly in [1, upper], otherwise the",
    "reciprocal of a factor drawn uniformly in [1, lower]); each multiplier is",
    "driven by a fixed standard-normal eta through the normal CDF so the draw",
    "reproduces the published distribution exactly. Plasma concentration is",
    "transformed by a Hill function (EC50 135.9 ng/mL, slope 2.5) into the",
    "fractional drug effect and the 48 h PRR (maximum 3000). The stochastic",
    "within-host parasite, gametocyte and mosquito-infectivity model the",
    "PRR feeds is a discrete-time difference-equation model and is not",
    "encoded. Deterministic simulation model: no residual error.",
    sep = " "
  )
  reference <- paste(
    "Johnston GL, Gething PW, Hay SI, Smith DL, Fidock DA (2014).",
    "Modeling within-host effects of drugs on Plasmodium falciparum",
    "transmission and prospects for malaria elimination.",
    "PLoS Comput Biol 10(1):e1003434. doi:10.1371/journal.pcbi.1003434.",
    "PK typical values from Ezzet F, van Vugt M, Nosten F, Looareesuwan S,",
    "White NJ (2000). Pharmacokinetics and pharmacodynamics of lumefantrine",
    "(benflumetol) in acute falciparum malaria. Antimicrob Agents Chemother",
    "44(3):697-704. doi:10.1128/aac.44.3.697-704.2000.",
    sep = " "
  )
  vignette <- "Johnston_2014_lumefantrine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "lumefantrine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "lumefantrine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "lumefantrine", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 72L,
    n_studies = 1L,
    age_range = "adults (not stated in Johnston 2014)",
    disease_state = paste(
      "Acute uncomplicated Plasmodium falciparum malaria. The PK typical",
      "values are the Ezzet 2000 estimates for the 72 community-based",
      "patients from Mae La, western Thailand, treated with the six-dose",
      "artemether-lumefantrine regimen B (Text S1 section I.b)."
    ),
    dose_range = paste(
      "Artemether-lumefantrine (Coartem), 4 tablets of 20 mg artemether +",
      "120 mg lumefantrine per dose (480 mg lumefantrine), six doses at",
      "0, 8, 24, 32, 48 and 56 h (Text S1 section I.b and its parameter table)."
    ),
    regions = "Thailand (Mae La)",
    notes = paste(
      "Johnston 2014 is a simulation study: the within-host model was not",
      "fitted to patient data here. The lumefantrine variability bounds were",
      "chosen by the authors to match the Cmax and AUC distribution of",
      "Ezzet 2000 (Text S1 section III.a). The parasite model it drives",
      "represents non-immune adults (malaria-therapy patients)."
    )
  )

  # Names specific to this model: the per-dose relative bioavailabilities
  # (dose 1 is the reference, lfdepot = log(1)), the bounds of the authors'
  # two-sided uniform multipliers, and the maximum parasite reduction ratio
  # over one 48 h asexual cycle.
  paper_specific_parameters <- c(
    "lfdepot_dose2",
    "lfdepot_dose3",
    "lfdepot_dose4",
    "lfdepot_dose5",
    "lfdepot_dose6",
    "fdepot_mult_hi",
    "fdepot_mult_lo",
    "vc_mult_hi",
    "vc_mult_lo",
    "ka_mult_hi",
    "ka_mult_lo",
    "alpha_mult_hi",
    "alpha_mult_lo",
    "lprr_max"
  )

  ini({
    # Disposition and absorption: Ezzet 2000 Mae La regimen-B values as
    # reproduced in Johnston 2014 Text S1 section II.a parameter table and
    # used unchanged in the authors' MATLAB code (Dataset S1, 'PPL' block).
    lka <- fixed(log(0.17)); label("Absorption rate constant ka (1/h)") # Text S1 II.a table: Ka = rand_mult_Ka .* 0.17
    lalpha <- fixed(log(0.114)); label("Initial-phase hybrid rate constant alpha (1/h)") # Text S1 II.a table: alpha = rand_mult_alpha .* 0.114
    lbeta <- fixed(log(0.009)); label("Terminal-phase hybrid rate constant beta (1/h)") # Text S1 II.a table: beta = 0.009
    lk21 <- fixed(log(0.015)); label("Peripheral-to-central rate constant k21 (1/h)") # Text S1 II.a table: k21 = 0.015
    lvc <- fixed(log(103)); label("Apparent central volume V/F (L)") # Text S1 II.a table: V = rand_mult_V .* 103
    ltlag <- fixed(log(2)); label("Absorption lag time (h)") # Text S1 II.a table: Lag = 2 (in hours)

    # Relative bioavailability of each of the six doses, as multiples of the
    # 480 mg dose (Text S1 II.a table, F1-F6 = rand_mult_F .* (x) *(4*120*1000)).
    lfdepot <- fixed(log(1.0)); label("Relative bioavailability of dose 1 (unitless)") # Text S1 II.a table: F1 factor (1.0)
    lfdepot_dose2 <- fixed(log(0.51)); label("Relative bioavailability of dose 2 (unitless)") # Text S1 II.a table: F2 factor (.51)
    lfdepot_dose3 <- fixed(log(1.49)); label("Relative bioavailability of dose 3 (unitless)") # Text S1 II.a table: F3 factor (1.49)
    lfdepot_dose4 <- fixed(log(0.51)); label("Relative bioavailability of dose 4 (unitless)") # Text S1 II.a table: F4 factor (.51)
    lfdepot_dose5 <- fixed(log(2.54)); label("Relative bioavailability of dose 5 (unitless)") # Text S1 II.a table: F5 factor (2.54)
    lfdepot_dose6 <- fixed(log(1.68)); label("Relative bioavailability of dose 6 (unitless)") # Text S1 II.a table: F6 factor (1.68)

    # Bounds of the two-sided uniform multipliers (Text S1 III.a; Dataset S1
    # upper_lim / lower_lim): above the median up to a factor 'hi', below the
    # median down to a factor 1/'lo'.
    fdepot_mult_hi <- 1.5; label("Upper bound of the F multiplier (unitless)") # Text S1 III.a: bioavailability 'max of 1.5-fold increase'
    fdepot_mult_lo <- 3; label("Lower bound divisor of the F multiplier (unitless)") # Text S1 III.a: bioavailability 'min of 3-fold decrease'
    vc_mult_hi <- 1.5; label("Upper bound of the V multiplier (unitless)") # Text S1 III.a: volume 'max of 1.5-fold increase'
    vc_mult_lo <- 1.5; label("Lower bound divisor of the V multiplier (unitless)") # Text S1 III.a: volume 'min of 1.5-fold decrease'
    ka_mult_hi <- 1.5; label("Upper bound of the ka multiplier (unitless)") # Text S1 III.a: absorption 'max of 1.5-fold increase'
    ka_mult_lo <- 1.5; label("Lower bound divisor of the ka multiplier (unitless)") # Text S1 III.a: absorption 'min of 1.5-fold decrease'
    alpha_mult_hi <- 1.1; label("Upper bound of the alpha multiplier (unitless)") # Text S1 III.a: initial elimination 'max of 1.1-fold increase'
    alpha_mult_lo <- 2; label("Lower bound divisor of the alpha multiplier (unitless)") # Text S1 III.a: initial elimination 'min of 2-fold decrease'

    # Asexual-stage pharmacodynamics (Text S1 section IV; Dataset S1 g1()).
    lec50 <- fixed(log(350 * 66 / 170)); label("Lumefantrine EC50 for asexual killing (ng/mL)") # Text S1 IV: MFQ EC50 350 ng/mL x LMF:MFQ IC50 ratio 66:170 -> 136 ng/mL
    hill <- fixed(2.5); label("Hill slope of the asexual dose-response (unitless)") # Text S1 IV: all Hill slopes = MFQ value 2.5 (Simpson 2000)
    lprr_max <- log(3000); label("Maximum 48 h parasite reduction ratio of lumefantrine (unitless)") # Text S1 IV: 'we set the maximum PRR of LMF to 3,000'

    # Each eta is a standard-normal driver of one multiplier (variance fixed
    # at 1); phi(eta) turns it into the uniform draw the authors used.
    etalfdepot ~ fixed(1)
    etalvc ~ fixed(1)
    etalka ~ fixed(1)
    etalalpha ~ fixed(1)
  })

  model({
    # Two-sided uniform multiplier (Dataset S1 'Stochastic PK'): with
    # probability 0.5 the factor is U(1, hi), otherwise 1 / U(1, lo).
    # u = phi(eta) is U(0, 1); conditional on u < 0.5, 2u is U(0, 1), and
    # conditional on u >= 0.5, 2u - 1 is U(0, 1). eta = 0 gives a factor of 1.
    u_f <- phi(etalfdepot)
    u_v <- phi(etalvc)
    u_ka <- phi(etalka)
    u_al <- phi(etalalpha)
    m_f <- (u_f < 0.5) * (1 + (fdepot_mult_hi - 1) * 2 * u_f) +
      (u_f >= 0.5) / (1 + (fdepot_mult_lo - 1) * (2 * u_f - 1))
    m_v <- (u_v < 0.5) * (1 + (vc_mult_hi - 1) * 2 * u_v) +
      (u_v >= 0.5) / (1 + (vc_mult_lo - 1) * (2 * u_v - 1))
    m_ka <- (u_ka < 0.5) * (1 + (ka_mult_hi - 1) * 2 * u_ka) +
      (u_ka >= 0.5) / (1 + (ka_mult_lo - 1) * (2 * u_ka - 1))
    m_al <- (u_al < 0.5) * (1 + (alpha_mult_hi - 1) * 2 * u_al) +
      (u_al >= 0.5) / (1 + (alpha_mult_lo - 1) * (2 * u_al - 1))

    ka <- exp(lka) * m_ka
    alpha <- exp(lalpha) * m_al
    beta <- exp(lbeta)
    k21 <- exp(lk21)
    vc <- exp(lvc) * m_v

    # Micro-constants from the macro (hybrid) constants of a two-compartment
    # disposition: alpha * beta = kel * k21 and alpha + beta = kel + k12 + k21.
    kel <- alpha * beta / k21
    k12 <- alpha + beta - k21 - kel

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose-specific relative bioavailability. dosenum() counts the dose
    # records up to and including the one being given, so it is 1 for the
    # first dose and 6 for the last; doses beyond the sixth reuse the
    # dose-6 factor.
    dn <- dosenum()
    fdose <- (dn <= 1) * exp(lfdepot) + (dn == 2) * exp(lfdepot_dose2) +
      (dn == 3) * exp(lfdepot_dose3) + (dn == 4) * exp(lfdepot_dose4) +
      (dn == 5) * exp(lfdepot_dose5) + (dn >= 6) * exp(lfdepot_dose6)
    f(depot) <- fdose * m_f
    alag(depot) <- exp(ltlag)

    # Plasma concentration: mg / L x 1000 = ng/mL (the units of the
    # authors' code, which doses in micrograms and reports C in ng/mL).
    Cc <- 1000 * central / vc

    # Hill transform (Dataset S1 g1(); main text Methods): fractional effect
    # in [0, 1], scaling log10 of the maximum 48 h parasite reduction ratio.
    ec50 <- exp(lec50)
    ccpos <- max(Cc, 0)
    eff_asexual <- ccpos^hill / (ccpos^hill + ec50^hill)
    prr48 <- exp(lprr_max * eff_asexual)
  })
}
