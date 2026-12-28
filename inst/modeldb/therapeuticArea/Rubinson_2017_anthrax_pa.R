Rubinson_2017_anthrax_pa <- function() {
  description <- paste(
    "Human inhalational anthrax protective-antigen (PA) toxin-kinetic",
    "model (Rubinson 2017), extrapolated to humans from the rabbit model",
    "of Corey 2013. PA (a Bacillus anthracis toxin component, ng/mL) is an",
    "algebraic function of time since spore exposure, not a dosed drug:",
    "there is no ODE and no exogenous dosing. The profile is a composite",
    "modified-Gompertz plus second-exponential-growth curve (rise, plateau,",
    "second rise); after antibiotic treatment at time ttx the bacterial",
    "source is sterilised and PA is cleared monoexponentially at kel_pa (kelmPA).",
    "The shipped default (ttx very large) is the antibiotic-RESISTANT /",
    "untreated case (uninterrupted growth); set ttx to a finite time post",
    "exposure (h) for the antibiotic-SENSITIVE case. Typical values are the",
    "human median extrapolations (Table A3); between-subject variability on",
    "A and mum2 and the proportional residual error are taken from the",
    "large rabbit population of Corey 2013 (Table 2). All parameters are",
    "fixed (extrapolated or inherited, none estimated here).",
    sep = " "
  )
  reference <- paste(
    "Rubinson R, Corey A, Hanfling D. (2017).",
    "Estimation of Time Period for Effective Human Inhalational Anthrax",
    "Treatment Including Antitoxin Therapy.",
    "PLoS Curr. 2017 Jul 14;9:ecurrents.outbreaks.",
    "7896c43f69838f17ce1c2c372e79d55d.",
    "doi:10.1371/currents.outbreaks.7896c43f69838f17ce1c2c372e79d55d.",
    "PA kinetic model structure (composite modified Gompertz / second",
    "exponential growth, Equations 7-10) and the between-subject and",
    "residual variability are from Corey A, Migone TS, Bolmer S, Fiscella",
    "M, Ward C, Chen C, Meister G. (2013). Bacillus anthracis protective",
    "antigen kinetics in inhalation spore-challenged untreated or",
    "levofloxacin/raxibacumab-treated New Zealand white rabbits.",
    "Toxins (Basel) 5(1):120-138. doi:10.3390/toxins5010120.",
    sep = " "
  )

  # Gompertz and second-growth-phase constants (Corey 2013 Equations 7-10) and
  # the antibiotic treatment-time scenario switch.
  paper_specific_parameters <- c("lag_phase1", "lag_phase2", "mum", "mum2", "a_plateau", "ttx")

  compartmentData <- list(
    protective_antigen = list(
      analyte = "Bacillus anthracis protective antigen (PA)",
      units = "ng/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  units <- list(
    time = "h (time since inhaled B. anthracis spore exposure)",
    dosing = paste(
      "none (time-driven toxin-kinetic model; the antibiotic treatment",
      "time is the fixed scenario parameter ttx, not a dose)"
    ),
    concentration = "ng/mL (plasma protective antigen, PA)"
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 200L,
    n_studies = NA_integer_,
    age_range = "Adult",
    disease_state = paste(
      "Conceptual human inhalational anthrax. PA kinetic parameters were",
      "extrapolated from 219 rabbits (5 studies) and 32 cynomolgus monkeys",
      "(3 studies) challenged with B. anthracis spores; no human PA data",
      "exist. Simulated for a cross-section of the adult US population",
      "(200 replicate subjects)."
    ),
    dose_range = paste(
      "No PA dose (endogenous toxin). The companion antitoxin raxibacumab",
      "was simulated at its licensed 40 mg/kg IV 2 h infusion; that PK",
      "overlay is not part of this model (see the vignette)."
    ),
    notes = paste(
      "Human typical values are the median extrapolations of Rubinson 2017",
      "Table A3; the minimum/maximum columns of that table span the range",
      "obtained by substituting the human range of the disease-event",
      "predictors (time to first bacteremia for lambda; survival time for",
      "mum, A and lambda2) into the rabbit/monkey regressions. kelmPA is",
      "known only for rabbits and is carried across species unchanged.",
      "Inter-individual and residual variability were set equal to the",
      "rabbit population of Corey 2013 (IIV on A and mum2 only; proportional",
      "residual)."
    )
  )

  ini({
    # Human median extrapolated PA kinetic parameters (Rubinson 2017,
    # Table A3, 'Human' / 'Median' row). All fixed: extrapolated, not
    # estimated here. Natural scale (mechanistic growth constants).
    n0 <- fixed(1.20)
    label("PA concentration at time 0, N0 (ng/mL)") # Table A3, Human Median N0 = 1.20
    lag_phase1 <- fixed(112)
    label("Lag time of the first (Gompertz) growth phase, lambda (h)") # Table A3, Human Median lambda = 112
    mum <- fixed(0.332)
    label("Maximum specific growth rate, first phase, mum (1/h)") # Table A3, Human Median mum = 0.332
    a_plateau <- fixed(12.81)
    label("Plateau magnitude A = ln(Nasymptote/N0), first phase (unitless)") # Table A3, Human Median A = 12.81
    lag_phase2 <- fixed(244)
    label("Lag time of the second growth phase, lambda2 (h)") # Table A3, Human Median lambda2 = 244
    mum2 <- fixed(0.48)
    label("Maximum specific growth rate, second phase, mum2 (1/h)") # Table A3, Human Median mum,2 = 0.48
    kel_pa <- fixed(0.0368)
    label("First-order PA elimination rate after antibiotic treatment, kelmPA (1/h)") # Table A3, kelmPA = 0.0368 (rabbit value, carried to human)

    # Antibiotic treatment time (h post spore exposure). Scenario switch,
    # as Miller_2016_bacteremia uses fsep. Default 1e6 h = no treatment =
    # antibiotic-resistant / untreated case (uninterrupted growth). Set to
    # a finite value (e.g. 24*5) for the antibiotic-sensitive case.
    ttx <- fixed(1e6)
    label("Antibiotic treatment time; 1e6 = untreated/resistant (h)") # Methods: treatment times 0-14 days assessed; default = no antibiotic-induced clearance

    # Between-subject variability from the rabbit population (Corey 2013,
    # Table 2): IIV estimable only for A and mum2. Exponential IIV; omega^2
    # = ln(1 + CV^2) reproduces the reported log-normal CV% exactly. Fixed
    # (inherited from the rabbit model).
    etaa_plateau ~ fixed(0.0583) # Corey 2013 Table 2, A CV% = 24.5% -> ln(1 + 0.245^2) = 0.0583
    etamum2 ~ fixed(0.0884) # Corey 2013 Table 2, mum,2 CV% = 30.4% -> ln(1 + 0.304^2) = 0.0884

    # Proportional residual error from the rabbit population.
    propSd <- fixed(0.612)
    label("Proportional residual error on PA (fraction)") # Corey 2013 Table 2, Residual variability CV% = 61.2%
  })

  model({
    # Individual (log-normal IIV on A and mum2 only, per Corey 2013).
    a_i <- a_plateau * exp(etaa_plateau)
    mum2_i <- mum2 * exp(etamum2)

    # Composite modified-Gompertz (first phase, alpha) + second exponential
    # rising phase (beta), Corey 2013 Equations 7-9. e = exp(1) is Euler's
    # number as it appears in the Zwietering modified-Gompertz form.
    # Evaluation time tt is capped at the treatment time ttx so the frozen
    # pre-treatment value is finite even when ttx is the 1e6 default.
    tt <- min(time, ttx)
    alpha <- log(n0) + a_i * exp(-exp((mum * exp(1) / a_i) * (lag_phase1 - tt) + 1))
    beta_raw <- exp(mum2_i * (tt - lag_phase2)) - 1
    beta <- (beta_raw + abs(beta_raw)) / 2 # = max(beta_raw, 0): beta = 0 before lag_phase2
    pa_tt <- exp(alpha) + beta

    # For times after antibiotic treatment (ttx), the bacterial source is
    # sterilised and PA is cleared monoexponentially (Equation 10). Before
    # ttx, pa_tt already holds the growth value (tt = time).
    protective_antigen <- pa_tt * exp(-kel_pa * (time - min(time, ttx)))

    protective_antigen ~ prop(propSd)
  })
}
