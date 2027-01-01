Rubinson_2017_anthrax_protective_antigen <- function() {
  description <- paste(
    "Mechanistic toxin-kinetic model of serum/plasma Bacillus anthracis",
    "protective antigen (PA, 83 kDa) concentration in humans after inhaled",
    "spore exposure (Rubinson 2017). Combines a Zwietering-modified Gompertz",
    "first growth phase (lag, exponential rise, plateau) with a second",
    "exponential growth phase after a second lag time and optional",
    "post-antibiotic monoexponential PA elimination (structural equations",
    "and rabbit variability from Corey 2013, Toxins 5(1):120-138, Eqs. 7-10",
    "and Table 2; human typical parameters extrapolated from 219 rabbits and",
    "32 cynomolgus macaques in Rubinson 2017 Table A3). Non-dosed,",
    "time-driven model; set ttx to the antibiotic initiation time in hours",
    "for treated scenarios (default ttx = 1e6 h represents untreated disease,",
    "Figure A2). The companion raxibacumab human popPK model cited by",
    "Rubinson 2017 (2009 conference abstract, ref. 25) is not published in",
    "the article and is not included here.",
    sep = " "
  )
  reference <- paste(
    "Rubinson L, Corey A, Hanfling D. (2017). Estimation of Time Period for",
    "Effective Human Inhalational Anthrax Treatment Including Antitoxin",
    "Therapy. PLoS Curr. 9:ecurrents.outbreaks.7896c43f69838f17ce1c2c372e79d55d.",
    "doi:10.1371/currents.outbreaks.7896c43f69838f17ce1c2c372e79d55d.",
    "PMID:28856066; PMCID:PMC5555766.",
    "Structural PA equations (Eqs. 7-10) and rabbit inter-individual and",
    "residual variability (Table 2): Corey A, Migone TS, Bolmer S,",
    "Fiscella M, Ward C, Chen C, Meister G. (2013). Bacillus anthracis",
    "protective antigen kinetics in inhalation spore-challenged untreated or",
    "levofloxacin/raxibacumab-treated New Zealand white rabbits. Toxins",
    "(Basel). 5(1):120-138. doi:10.3390/toxins5010120. PMID:23344456;",
    "PMCID:PMC3564073.",
    sep = " "
  )
  vignette <- "Rubinson_2017_anthrax_protective_antigen"
  paper_specific_parameters <- c("lpa_plateau", "time_start_antibiotic")

  units <- list(
    time = "h",
    dosing = "n/a (non-dosed pathogen toxin kinetic model)",
    concentration = "ng/mL"
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 251L,
    n_studies = 8L,
    disease_state = "Human inhalational anthrax following Bacillus anthracis spore exposure (extrapolated from animal spore-challenge data)",
    dose_range = "Targeted 200 x LD50 inhaled B. anthracis (Ames strain) spore challenge in source animal studies; no human PA observations",
    notes = paste(
      "Human PA kinetic parameters in Rubinson 2017 Table A3 were extrapolated",
      "from 219 New Zealand White rabbits (5 studies) and 32 cynomolgus",
      "macaques (3 studies) compiled in Rubinson 2017 Table A1, using linear",
      "regressions against time to first bacteremia and survival time (Table",
      "A2, Fig. A1) for lambda, mu_m, A, and lambda_2, monkey medians for N0",
      "and mu_m,2, and rabbit elimination rate for k_elm,PA. Inter-individual",
      "and residual variability were inherited from 104 untreated rabbits in",
      "Corey 2013 Table 2. All parameters are marked fixed() because none were",
      "fitted to human PA observations. Molar PA concentration (nM) = PA",
      "(ng/mL) / 83 using recombinant PA molecular weight 83 kDa (Corey 2013",
      "Section 2.5).",
      sep = " "
    )
  )

  paper_specific_compartments <- c("protective_antigen")

  ini({
    # Human extrapolated typical PA kinetic parameters (Rubinson 2017 Table A3,
    # Human Median column). All marked fixed() as extrapolated/inherited rather
    # than estimated from human concentration data.
    lrbase <- fixed(log(1.20))
    label("Initial plasma protective antigen concentration at time zero, N0 (ng/mL)") # Rubinson 2017 Table A3 Human Median 'N0' = 1.20 ng/mL (min 0.98, max 1.59; carried from monkey)
    ltlag_growth_gompertz <- fixed(log(112))
    label("Lag time for the first protective antigen growth phase, lambda (h)") # Rubinson 2017 Table A3 Human Median 'lambda' = 112 h (min 89, max 136; extrapolated via Table A2)
    lkgrow_gompertz <- fixed(log(0.332))
    label("Maximum specific growth rate for the first phase, mu_m (1/h)") # Rubinson 2017 Table A3 Human Median 'mu_m' = 0.332 1/h (min 0.198, max 0.465; extrapolated via Table A2)
    lpa_plateau <- fixed(log(12.81))
    label("Plateau magnitude ln(N_inf/N0) of the first growth phase, A (unitless)") # Rubinson 2017 Table A3 Human Median 'A' = 12.81 (min 11.65, max 13.98)
    ltlag_growth_exponential <- fixed(log(244))
    label("Lag time for the second protective antigen growth phase, lambda_2 (h)") # Rubinson 2017 Table A3 Human Median 'lambda_2' = 244 h (min 202, max 287; extrapolated via Table A2)
    lkgrow_exponential <- fixed(log(0.48))
    label("Maximum specific growth rate for the second phase, mu_m,2 (1/h)") # Rubinson 2017 Table A3 Human Median 'mu_m,2' = 0.48 1/h (min 0.14, max 1.09; carried from monkey)
    lkel <- fixed(log(0.0368))
    label("First-order protective antigen elimination rate constant after antibiotic treatment, k_elm,PA (1/h)") # Rubinson 2017 Table A3 Human Median 'k_elm,PA' = 0.0368 1/h (carried from rabbit; Corey 2013 Table 3 levofloxacin + raxibacumab)

    # Simulation scenario parameter for antibiotic intervention time (Corey 2013 Eq. 10)
    time_start_antibiotic <- fixed(1e6)
    label("Antibiotic treatment initiation time post spore exposure; default untreated (h)") # Corey 2013 Eq. 10 't_tx'; Rubinson 2017 Methods (0-14 day treatment scenarios; 1e6 h = untreated Figure A2 default)

    # Inter-individual variability inherited from untreated rabbits (Corey 2013 Table 2, n = 104;
    # Rubinson 2017 Methods: 'set equal to that observed for a large rabbit population [21]').
    # Converted from CV% via omega^2 = log(CV^2 + 1).
    etalpa_plateau ~ fixed(0.058290) # Corey 2013 Table 2 'A' IIV CV = 24.5% (RSE 29.9%), omega^2 = log(0.245^2 + 1) = 0.058290
    etalkgrow_exponential ~ fixed(0.088396) # Corey 2013 Table 2 'mu_m,2' IIV CV = 30.4% (RSE 21.1%), omega^2 = log(0.304^2 + 1) = 0.088396

    # Residual variability inherited from untreated rabbits (Corey 2013 Table 2)
    propSd_protective_antigen <- fixed(0.612)
    label("Proportional residual error SD on plasma protective antigen (fraction)") # Corey 2013 Table 2 'Residual variability (CV%)' = 61.2% (RSE 7.4%)
  })

  model({
    # Individual PA kinetic parameters
    rbase <- exp(lrbase)
    tlag_growth_gompertz <- exp(ltlag_growth_gompertz)
    kgrow_gompertz <- exp(lkgrow_gompertz)
    pa_plateau <- exp(lpa_plateau + etalpa_plateau)
    tlag_growth_exponential <- exp(ltlag_growth_exponential)
    kgrow_exponential <- exp(lkgrow_exponential + etalkgrow_exponential)
    kel <- exp(lkel)

    # Effective growth time capped at antibiotic intervention time ttx (Corey 2013 Eq. 10)
    t_eff <- min(t, time_start_antibiotic)

    # First growth phase: Zwietering modified Gompertz equation (Corey 2013 Eq. 8)
    e_const <- exp(1)
    alpha <- log(rbase) + pa_plateau * exp(-exp((kgrow_gompertz * e_const / pa_plateau) * (tlag_growth_gompertz - t_eff) + 1))

    # Second exponential growth phase after second lag time lam2 (Corey 2013 Eq. 9)
    beta <- 0
    if (t_eff >= tlag_growth_exponential) {
      beta <- exp(kgrow_exponential * (t_eff - tlag_growth_exponential) - 1)
    }

    # Composite PA concentration prior to post-treatment decay (Corey 2013 Eq. 7)
    pa_pre <- exp(alpha) + beta

    # Post-treatment monoexponential PA elimination (Corey 2013 Eq. 10)
    t_post <- max(t - time_start_antibiotic, 0)
    protective_antigen <- pa_pre * exp(-kel * t_post)

    # Proportional residual variability (Corey 2013 Table 2)
    protective_antigen ~ prop(propSd_protective_antigen)
  })
}
