Canini_2017_lonafarnib <- function() {
  description <- paste0(
    "Combined pharmacokinetic / pharmacodynamic / viral-kinetic (PK/PD/VK) model for the oral prenylation ",
    "inhibitor lonafarnib in adults with chronic hepatitis delta virus (HDV) infection (Canini 2017). PK is a ",
    "one-compartment disposition with lagged first-order absorption and first-order elimination, parameterised ",
    "by ka, ke and the apparent volume Vd/F. The viral-kinetic layer is the HDV biphasic model with target ",
    "cells held at their pre-treatment steady state, so only the productively-infected cell pool `infected` ",
    "and the serum HDV RNA pool `virus` are ODE states. Lonafarnib blocks virion production through a ",
    "sigmoid Emax effectiveness eps(t) = Emax * C^h / (C^h + EC50^h) driven by the serum concentration, so ",
    "d/dt(virus) = (1 - eps) * p * I - c * virus. Because the production rate p and infection rate beta ",
    "are not separately identifiable, `infected` carries the production-scaled pool p * I, which makes the ",
    "pre-treatment steady state p * I(0) = c * V0 and leaves V0, c and delta as the only VK parameters. ",
    "Rate constants c and delta are reported per day and converted to per hour inside model() so the system ",
    "runs on one hour-scale time axis."
  )

  reference <- paste(
    "Canini L, Koh C, Cotler SJ, Uprichard SL, Winters MA, Han MAT, Kleiner DE, Idilman R,",
    "Yurdaydin C, Glenn JS, Heller T, Dahari H. (2017). Pharmacokinetics and pharmacodynamics",
    "modeling of lonafarnib in patients with chronic hepatitis delta virus infection.",
    "Hepatology Communications 1(4):288-292. doi:10.1002/hep4.1043.",
    sep = " "
  )

  vignette <- "Canini_2017_lonafarnib"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "lonafarnib",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "lonafarnib",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    infected = list(
      analyte = "HDV-infected hepatocytes (production-scaled, p * I)",
      units = "IU/mL/h",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(
      analyte = "HDV RNA",
      units = "IU/mL",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "adults >= 18 years; median 36 years (IQR 30-42) in group 1 and 45 years (IQR 38-55) in group 2",
    weight_range = NA_character_,
    sex_female_pct = 25,
    race_ethnicity = c(Asian = 50, White = 50),
    disease_state = "Chronic hepatitis delta (anti-HDV positive, quantifiable serum HDV RNA) with compensated liver disease; median Ishak fibrosis score 3.",
    dose_range = "Lonafarnib oral 100 mg twice daily (group 1, n = 6) or 200 mg twice daily (group 2, n = 6) for 28 days.",
    regions = "United States (NIH Clinical Center)",
    notes = paste0(
      "Randomised, double-blind, placebo-controlled phase 2a trial (NCT01495585). Fourteen subjects were enrolled; ",
      "the two group-1 placebo subjects later received 200 mg bid as group-2 participants, so 12 lonafarnib-treated ",
      "patients contribute to the PK/PD fit (Canini 2017 Methods, Patients). Demographics from Supplementary Table A1: ",
      "9 of 12 male (5/6 and 4/6), median BMI 22.8 and 26.1 kg/m^2, 3 Asian and 3 Caucasian per group, 2 per group on ",
      "prior nucleoside analogues, median baseline log10 HDV RNA 6.06 and 5.92 IU/mL by the trial assay. Body weight ",
      "is not reported."
    )
  )

  ini({
    # Typical values: Canini 2017 Table 1 'Population Estimate (rse %)'. IIV is
    # reported as 'Interpatient Variability %' and is read as a coefficient of
    # variation of a log-normal parameter, omega^2 = log(1 + CV^2), the same
    # reading used for the sibling Canini 2015 and Canini 2018 models.

    # ---- PK ----
    ltlag <- log(0.56)
    label("Absorption lag time t0, the pharmacological delay (h)") # Table 1: t0 = 0.56 h (rse 16%), IIV 52%
    lka <- log(0.43)
    label("First-order absorption rate constant ka (1/h)") # Table 1: ka = 0.43 /h (rse 28%), IIV 83%
    lvc <- log(223)
    label("Apparent volume of distribution Vd/F (L)") # Table 1: Vd/F = 223 L (rse 15%), IIV 49%; Results text prints 212 L (see vignette Errata)
    lkel <- log(0.045)
    label("First-order elimination rate constant ke (1/h)") # Table 1: ke = 0.045 /h (rse 13%), IIV 39%

    etaltlag ~ log(1 + 0.52^2) # Table 1: t0 IIV 52% -> log(1 + 0.52^2) = 0.2364
    etalka ~ log(1 + 0.83^2) # Table 1: ka IIV 83% -> log(1 + 0.83^2) = 0.5241
    etalvc ~ log(1 + 0.49^2) # Table 1: Vd/F IIV 49% -> log(1 + 0.49^2) = 0.2153
    etalkel ~ log(1 + 0.39^2) # Table 1: ke IIV 39% -> log(1 + 0.39^2) = 0.1414

    # ---- PD: sigmoid Emax effectiveness on virion production ----
    lemax <- log(1.0)
    label("Maximal effectiveness in blocking HDV production Emax (fraction)") # Table 1: Emax = 1.0 (rse 1%), no IIV
    lec50 <- log(227)
    label("Lonafarnib concentration giving half-maximal effectiveness EC50 (ng/mL)") # Table 1: EC50 = 227 ng/mL (rse 26%), IIV 62%
    hill <- 1.48
    label("Hill coefficient of the effectiveness curve h (unitless)") # Table 1: h = 1.48 (rse 7%), no IIV

    etalec50 ~ log(1 + 0.62^2) # Table 1: EC50 IIV 62% -> log(1 + 0.62^2) = 0.3253

    # ---- Viral kinetics ----
    lrbase_log10_viral_load <- log(7.88)
    label("Pretreatment HDV viral load V0 on the log10 scale (log10 IU/mL)") # Table 1: V0 = 7.88 log10 IU/mL (rse 2%), IIV 5.7%
    lkel_virus <- log(0.37)
    label("Free-virus clearance rate constant c; converted to 1/h in model() (1/day)") # Table 1: c = 0.37 /day (rse 10%), IIV 21%
    lkdeath_infected <- fixed(log(0.01))
    label("Loss rate constant of productively infected cells delta; converted to 1/h in model() (1/day)") # Table 1: delta = 0.01 /day (FIXED, footnote: as in Koh 2015)

    etalrbase_log10_viral_load ~ log(1 + 0.057^2) # Table 1: V0 IIV 5.7% -> log(1 + 0.057^2) = 0.003244
    etalkel_virus ~ log(1 + 0.21^2) # Table 1: c IIV 21% -> log(1 + 0.21^2) = 0.04316

    # ---- Residual error ----
    # Canini 2017 reports no residual-error model or estimate for either
    # output; both are carried as fixed(0) so simulations reproduce the
    # individual predictions (see vignette Assumptions and deviations).
    propSd <- fixed(0)
    label("Proportional residual SD on serum lonafarnib concentration, not reported (fraction)") # not reported in Canini 2017 or its supplement
    addSd_log10_viral_load <- fixed(0)
    label("Additive residual SD on log10 HDV RNA, not reported (log10 IU/mL)") # not reported in Canini 2017 or its supplement
  })

  model({
    # Individual PK parameters (Canini 2017 Supplement, PK model)
    tlag <- exp(ltlag + etaltlag)
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    kel <- exp(lkel + etalkel)

    # Individual PD / VK parameters; c and delta converted from 1/day to 1/h
    emax <- exp(lemax)
    ec50 <- exp(lec50 + etalec50)
    rbase_log10_viral_load <- exp(lrbase_log10_viral_load + etalrbase_log10_viral_load)
    v0 <- 10^rbase_log10_viral_load
    c_h <- exp(lkel_virus + etalkel_virus) / 24
    delta_h <- exp(lkdeath_infected) / 24

    # One-compartment PK with lagged first-order absorption
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    alag(depot) <- tlag

    # Serum concentration: mg / L * 1000 = ng/mL
    Cc <- central / vc * 1000

    # Effectiveness in blocking HDV production (Supplement, The Emax model)
    eps <- emax * Cc^hill / (Cc^hill + ec50^hill)

    # HDV biphasic model (Supplement, Biphasic Model) with target cells at
    # T0 = c * delta / (beta * p). Writing the infected pool as p * I gives
    # d(pI)/dt = beta * p * T0 * V - delta * pI = c * delta * V - delta * pI.
    d/dt(infected) <- c_h * delta_h * virus - delta_h * infected
    d/dt(virus) <- (1 - eps) * infected - c_h * virus

    infected(0) <- c_h * v0
    virus(0) <- v0

    log10_viral_load <- log10(virus)

    Cc ~ prop(propSd)
    log10_viral_load ~ add(addSd_log10_viral_load)
  })
}
