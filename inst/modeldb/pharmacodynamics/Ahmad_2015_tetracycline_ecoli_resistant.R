Ahmad_2015_tetracycline_ecoli_resistant <- function() {
  description <- paste0(
    "In vitro (tetracycline-resistant porcine commensal Escherichia coli). ",
    "Sigmoid Emax concentration-effect model for the net growth rate of E. coli ",
    "under a static tetracycline concentration. Ahmad 2015 fitted the net growth ",
    "rate of 50 randomly selected porcine commensal E. coli strains across a wide ",
    "range of tetracycline concentrations. For each strain the optical-density ",
    "growth curves were summarised into a net growth rate mu by the exponential ",
    "model Y_t = lambda * exp(mu * t) + beta (Equation 1), and mu was then related ",
    "to the tetracycline concentration c by the three-parameter sigmoid Emax model ",
    "(Equation 2): alpha(c) = alphamax - alphamax * (c/EC50)^gamma / (1 + ",
    "(c/EC50)^gamma), which simplifies to alpha(c) = alphamax / (1 + ",
    "(c/EC50)^gamma). alphamax is the maximum net growth rate (growth without drug), ",
    "EC50 is the concentration halving the growth rate, and gamma is the Hill ",
    "coefficient. Ahmad 2015 reports three findings that parameterise this model: ",
    "(i) alphamax did not differ between susceptible and resistant strains (P = ",
    "0.97, Figure 3b), about 1.85 /h; (ii) EC50 increased linearly with MIC on a ",
    "log-log scale (P < 0.00001, R^2 = 0.99, Figure 3d), so EC50 is carried as a ",
    "power function of the strain MIC; and (iii) the Hill coefficient gamma was ",
    "LARGER for resistant than susceptible strains (P < 0.00001, Figure 3c): this ",
    "file carries the resistant value, which Ahmad 2015 notes is associated with ",
    "large uncertainty (fewer data points near EC50 at high MIC). The companion ",
    "file Ahmad_2015_tetracycline_ecoli_susceptible uses the smaller susceptible ",
    "gamma; the two files share alphamax and the EC50-MIC relationship and differ ",
    "only in gamma, which is the paper's headline susceptible-versus-resistant ",
    "difference. There is NO PK component (static in-vitro concentrations), so the ",
    "tetracycline concentration enters as the exogenous covariate ",
    "CONC_TETRACYCLINE_MGL and the strain MIC as the covariate MIC. Ahmad 2015 ",
    "reports no parameter table; all values are digitised by the maintainers from ",
    "Figure 3 and reported as group means, so there are no estimated variance ",
    "components, no eta parameters, and the residual SD is held at zero for ",
    "typical-value simulation."
  )
  reference <- paste(
    "Ahmad A, Zachariasen C, Christiansen LE, Graesboll K, Toft N, Matthews L,",
    "Damborg P, Agerso Y, Olsen JE, Nielsen SS. (2015).",
    "Pharmacodynamic modelling of in vitro activity of tetracycline against a",
    "representative, naturally occurring population of porcine Escherichia coli.",
    "Acta Veterinaria Scandinavica 57:79.",
    "doi:10.1186/s13028-015-0169-0. PMCID: PMC4657295.",
    "Model equations: Equations 1-2. Parameter estimates: Figure 3 (digitised).",
    sep = " "
  )
  vignette <- "Ahmad_2015_tetracycline_ecoli"

  paper_specific_parameters <- c("cfu0", "lkgrowth", "micref")
  units <- list(
    time = "h",
    dosing = "not applicable (static in-vitro concentration supplied as the CONC_TETRACYCLINE_MGL covariate)",
    concentration = paste0(
      "ug/mL (CONC_TETRACYCLINE_MGL and MIC covariates); ",
      "observation log_cfu is log10 CFU/mL; the net growth rate alpha is in 1/h"
    )
  )

  depends <- c("MIC", "CONC_TETRACYCLINE_MGL")

  covariateData <- list(
    MIC = list(
      description = paste0(
        "Tetracycline minimum inhibitory concentration of the E. coli isolate ",
        "(broth microdilution, CLSI). Drives the strain potency EC50 through the ",
        "log-log EC50-MIC relationship of Figure 3d. Resistant isolates have MIC ",
        ">= 16 ug/mL (this file); isolates with MIC < 16 ug/mL are susceptible."
      ),
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Ahmad 2015 tested two-fold dilutions between 0.125 and 512 ug/ml; the 17 ",
        "resistant strains had MIC 16-512 ug/mL (mg/L and ug/mL are numerically ",
        "identical). Set per simulated isolate."
      ),
      source_name = "MIC"
    ),
    CONC_TETRACYCLINE_MGL = list(
      description = paste0(
        "Static (time-invariant) tetracycline concentration in the growth medium ",
        "of the in-vitro concentration-effect experiment, supplied as an exogenous ",
        "covariate. Applied experimental concentration; distinct from Cc."
      ),
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Set to 0 for the drug-free control (then alpha = alphamax). Resistant ",
        "isolates were grown in two-fold dilutions from 0.5 to 128 ug/ml."
      ),
      source_name = "tetracycline concentration (Figure 2b, Figure 3; Equation 2 c)"
    )
  )

  compartmentData <- list(
    cfu = list(
      analyte = "tetracycline-resistant porcine commensal Escherichia coli",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (tetracycline-resistant porcine commensal Escherichia coli)",
    n_subjects = 17L,
    n_studies = 1L,
    organism = paste0(
      "17 tetracycline-resistant strains (MIC >= 16 ug/mL) of the 50 randomly ",
      "selected porcine commensal Escherichia coli isolates obtained in 2010 from ",
      "160 healthy pigs at slaughter in different Danish herds (DANMAP). Isolates ",
      "confirmed as E. coli by MALDI-TOF MS; selection by computerised random ",
      "sampling, considered representative of the Danish pig population. In 2012, ",
      "36% of commensal E. coli from Danish pigs were tetracycline-resistant"
    ),
    system = paste0(
      "Automated optical-density growth curves (BioScreen C; OD at 600 nm every 5 ",
      "min, 18 h at 37 C, continuous shaking) in Cation-Adjusted Mueller-Hinton 2 ",
      "broth at about 5 x 10^4 CFU/mL, run in biological triplicate. Resistant ",
      "isolates were grown in two-fold tetracycline dilutions from 0.5 to 128 ug/ml ",
      "plus a drug-free control. The exponential phase below OD = 0.1 was fitted ",
      "for the net growth rate (Equation 1); the growth-rate-versus-concentration ",
      "relation was then fitted per strain by the sigmoid Emax model (Equation 2) ",
      "with nls() in R"
    ),
    disease_state = "Not applicable (in-vitro commensal isolates)",
    regions = "Denmark",
    notes = paste0(
      "Among the 50 isolates, 17 (34%) were resistant (MIC >= 16 ug/mL) and 33 ",
      "were susceptible. Ahmad 2015 reports no parameter table: alphamax, EC50 and ",
      "gamma are shown only as per-MIC-group means with 95% CI in Figure 3 and were ",
      "digitised by the maintainers. The resistant Hill coefficient is associated ",
      "with large uncertainty because there were fewer data points around EC50 at ",
      "the high MIC values; the authors caution that relatively high gamma in ",
      "resistant strains should be viewed with care."
    )
  )

  ini({
    # =================================================================
    # Ahmad 2015 Equation 2 sigmoid Emax net-growth-rate model.
    # Parameters digitised by the maintainers from Figure 3 (the paper
    # reports no numeric table); values are per-MIC-group means.
    #   alpha(c) = alphamax - alphamax*(c/EC50)^gamma/(1+(c/EC50)^gamma)
    #            = alphamax / (1 + (c/EC50)^gamma)
    # =================================================================
    lkgrowth <- log(1.85)
    label("Log maximum net growth rate without tetracycline alphamax (1/h)") # Figure 3b (digitised): alphamax about 1.85 /h, no susceptible-vs-resistant difference (P = 0.97)

    # EC50 increases linearly with MIC on a log-log scale (Figure 3d,
    # R^2 = 0.99): log10(EC50) = -0.307 + 1.001*log10(MIC), i.e.
    # EC50 = 0.493 * MIC^1.001. Carried as a power function of MIC with
    # the intercept as EC50 at the reference MIC of 1 ug/mL.
    lec50 <- log(0.493)
    label("Log tetracycline EC50 at the reference MIC of 1 ug/mL (ug/mL)") # Figure 3d (digitised): log-log intercept, EC50 = 0.493 ug/mL at MIC = 1 ug/mL
    cov_mic_ec50 <- 1.001
    label("Log-log slope of EC50 on MIC, power exponent (unitless)") # Figure 3d (digitised): slope 1.001 on log-log scale, R^2 = 0.99 (EC50 approximately proportional to MIC)
    micref <- fixed(1)
    label("Reference MIC for the EC50-MIC power relationship (ug/mL)") # design constant: EC50 intercept is referenced to MIC = 1 ug/mL

    lhill <- log(7.9)
    label("Log Hill coefficient gamma, resistant strains (unitless)") # Figure 3c (digitised): resistant group mean gamma about 7.9 (n-weighted; individual group means 4.1-13.7, large uncertainty). Larger than susceptible (P < 0.00001)

    cfu0 <- fixed(5e4)
    label("Initial bacterial density; design input (CFU/mL)") # Methods (Growth curves): final inoculum about 5 x 10^4 CFU/mL

    # Ahmad 2015 reports R^2 only (per-strain nls fits) and no residual
    # SD, so the residual SD is held at zero for typical-value simulation.
    addSd_log_cfu <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; 0, not reported in Ahmad 2015 (log10 CFU/mL)") # Ahmad 2015: no residual error reported (per-strain nls fits, figure-only group means)
  })

  model({
    kgrowth <- exp(lkgrowth)
    hill <- exp(lhill)

    # EC50 as a power function of the strain MIC (Figure 3d log-log line).
    ec50 <- exp(lec50) * (MIC / micref)^cov_mic_ec50

    # Ahmad 2015 Equation 2 (simplified): net E. coli growth rate under a
    # static tetracycline concentration. alpha = alphamax at zero drug and
    # declines toward zero (bacteriostatic: the net growth rate is bounded
    # below by zero, not negative) as concentration rises.
    alpha <- kgrowth / (1 + (CONC_TETRACYCLINE_MGL / ec50)^hill)

    # Equation 1 growth: with a constant net rate the exponential-phase
    # count (OD taken proportional to CFU) grows as cfu0 * exp(alpha * t),
    # so log10(cfu) rises linearly at alpha / ln(10) per hour.
    d/dt(cfu) <- alpha * cfu
    cfu(0) <- cfu0
    log_cfu <- log10(cfu)
    log_cfu ~ add(addSd_log_cfu)
  })
}
