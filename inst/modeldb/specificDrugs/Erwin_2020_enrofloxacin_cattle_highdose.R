Erwin_2020_enrofloxacin_cattle_highdose <- function() {
  description <- paste(
    "Preclinical (cattle). Semi-mechanistic PK/PD model of enrofloxacin plus",
    "ciprofloxacin (modelled as one total drug) and faecal Escherichia coli in",
    "healthy steers given a single 12.5 mg/kg subcutaneous dose (high-dose",
    "cohort, fitted separately from the low-dose cohort). First-order",
    "subcutaneous absorption into plasma, first-order net transfer from plasma",
    "to the spiral colon, and first-order loss from the colon. Total faecal E.",
    "coli and the subpopulation with MIC above the ECOFF (0.125 ug/mL) are",
    "followed on the log10 CFU/g scale with shared logistic growth toward a",
    "carrying capacity and Emax (Emax = 1/h) killing by colon drug with",
    "separate C50 values below and above the ECOFF. An optional fitness cost",
    "of the above-ECOFF bacteria (system 2 of the paper) is fixed at 0, which",
    "gives the fitted system 1."
  )
  reference <- paste(
    "Erwin S, Foster DM, Jacob ME, Papich MG, Lanzas C. The effect of",
    "enrofloxacin on enteric Escherichia coli: Fitting a mathematical model to",
    "in vivo data. PLoS One. 2020;15(1):e0228138.",
    "doi:10.1371/journal.pone.0228138. PMID: 32004337. PMCID: PMC6993981.",
    "Structural equations: Eq 1 (fitted model) and Eq 2 (fitness cost);",
    "S2 Appendix (Monolix code). Population estimates: Table 1 (HD columns)."
  )
  vignette <- "Erwin_2020_enrofloxacin_cattle"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  paper_specific_parameters <- c("fitcost", "log10_cfu0_resistant")
  paper_specific_compartments <- c("log_cfu_resistant")

  covariateData <- list(
    STOOL_BL_LOG10CFU = list(
      description = "Measured pre-treatment (time-zero) faecal E. coli count",
      units = "log10 CFU/g",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sets the initial condition of total E. coli, log_cfu(0) =",
        "STOOL_BL_LOG10CFU, as a Monolix regressor (S2 Appendix: f = {use =",
        "regressor}; E0 = f). High-dose cohort range 5.50-7.07, mean 6.17",
        "(S1 Data column m_f). For population-typical simulations use the",
        "cohort mean 6.17."
      ),
      source_name = "m_f"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "enrofloxacin + ciprofloxacin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "enrofloxacin + ciprofloxacin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    colon = list(
      analyte = "enrofloxacin + ciprofloxacin (unbound)",
      units = "ug/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    log_cfu = list(
      analyte = "Escherichia coli (total)",
      units = "log10 CFU/g",
      specimen = "faeces",
      verified = TRUE
    ),
    log_cfu_resistant = list(
      analyte = "Escherichia coli with enrofloxacin MIC above the ECOFF (0.125 ug/mL)",
      units = "log10 CFU/g",
      specimen = "faeces",
      verified = TRUE
    )
  )

  population <- list(
    species = "cattle (steer)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "about 6 months",
    weight_range = "173.5-241 kg (dose / 12.5 mg/kg, S1 Data); 124-241 kg across both cohorts",
    sex_female_pct = 0,
    disease_state = "Healthy steers with ultrafiltration probes in the ileum and spiral colon",
    dose_range = "Enrofloxacin 12.5 mg/kg single subcutaneous dose",
    regions = "United States (North Carolina State University)",
    notes = paste(
      "Data from Foster et al. 2016 (twelve steers, two cohorts of six). Drug",
      "concentrations are enrofloxacin + ciprofloxacin combined, measured in",
      "plasma and in spiral-colon ultrafiltrate; faecal E. coli counts and",
      "the fraction of 8 isolates per time point with MIC above the ECOFF",
      "(0.125 ug/mL) give total and above-ECOFF counts. Each steer was fitted",
      "in Monolix 2018 R1 (SAEM), and population estimates were then obtained",
      "for each cohort separately; this file is the high-dose cohort. Most",
      "high-dose steers had no E. coli above the ECOFF at baseline."
    )
  )

  ini({
    # ---- Drug PK (Eq 1; Table 1 HD columns; S2 Appendix) --------------------
    # Paper: dS/dt = -k S; dP/dt = beta k S - alpha P with S in mg (S1 Data
    # DOSE is the total dose in mg, 12.5 mg/kg x body weight) and P in ug/mL.
    # beta k S is k S / V with V = 1 / beta (L), so the plasma state is carried
    # as an amount with vc = 1 / beta; the solution is identical and
    # etalvc = -eta_beta has the same N(0, omega^2) distribution.
    lka <- fixed(log(0.44)); label("Absorption rate constant from the subcutaneous depot (1/h)") # Table 1: k = 0.44 1/hr, fixed (from ref 14); S2 Appendix: k=0.44
    lvc <- log(1 / 0.00127); label("Apparent plasma volume, 1/beta (L)") # Table 1 HD: beta = 0.00127 (drug conversion factor into plasma); vc = 1/beta = 787 L
    lk_central_colon <- log(0.163); label("Net transfer rate constant from plasma to colon (1/h)") # Table 1 HD: alpha = 0.163 1/hr
    lkel_colon <- log(0.0464); label("Elimination rate constant of drug from the colon (1/h)") # Table 1 HD: eta = 0.0464 1/hr

    # ---- E. coli dynamics (Eq 1 and Eq 2; Table 1 HD columns) ---------------
    lkgrow <- log(0.211); label("Logistic growth rate constant of faecal E. coli (1/h)") # Table 1 HD: sigma = 0.211 1/hr
    log10_cfumax <- 5.52; label("Carrying capacity of faecal E. coli (log10 CFU/g)") # Table 1 HD: Nmax = 5.52 log CFU/g
    lec50_s <- log(6.05); label("Colon drug concentration for half-maximal killing of E. coli below the ECOFF (ug/mL)") # Table 1 HD: Cs50 = 6.05 ug/mL
    lec50_r <- fixed(log(5.91)); label("Colon drug concentration for half-maximal killing of E. coli above the ECOFF (ug/mL)") # Table 1 HD: Cr50 = 5.91 ug/mL, fixed to the low-dose estimate
    log10_cfu0_resistant <- 5.74e-5; label("Initial faecal E. coli above the ECOFF (log10 CFU/g)") # Table 1 HD: r0 = 5.74 x 10^-5 log CFU/g
    fitcost <- fixed(0); label("Fitness cost of E. coli above the ECOFF, system 2 (fraction)") # Eq 2: c; c = 0 gives the fitted Eq 1 (Fig 11 varies c from 0 to 1)

    # ---- Inter-individual variability (Table 1 HD omega) --------------------
    # Table 1 legend and Methods: X(i) = mu * exp(eta_i), eta_i ~ N(0, omega^2),
    # omega the untransformed log-scale SD; ini() takes the variance omega^2.
    etalvc ~ 0.31^2 # Table 1 HD: omega beta = 0.31
    etalk_central_colon ~ 0.316^2 # Table 1 HD: omega alpha = 0.316
    etalkel_colon ~ 0.605^2 # Table 1 HD: omega eta = 0.605
    etalkgrow ~ 0.371^2 # Table 1 HD: omega sigma = 0.371
    etalog10_cfumax ~ 0.044^2 # Table 1 HD: omega Nmax = 0.044
    etalec50_s ~ 0.546^2 # Table 1 HD: omega Cs50 = 0.546
    etalog10_cfu0_resistant ~ 7.27^2 # Table 1 HD: omega r0 = 7.27

    # ---- Residual error (S2 Appendix: constant error on P, C, E and R) ------
    # The final residual SDs are not reported; the S2 Appendix project lists
    # only starting values (a1 = 1, a2 = 0.066, a3 = 0.228, a4 = 0.239).
    addSd <- fixed(0); label("Additive residual SD of plasma drug concentration, not reported (ug/mL)") # S2 Appendix: y1 errorModel=constant(a1); final a1 not reported
    addSd_Ccolon <- fixed(0); label("Additive residual SD of colon drug concentration, not reported (ug/mL)") # S2 Appendix: y2 errorModel=constant(a2); final a2 not reported
    addSd_log_cfu <- fixed(0); label("Additive residual SD of total faecal E. coli, not reported (log10 CFU/g)") # S2 Appendix: y3 errorModel=constant(a3); final a3 not reported
    addSd_log_cfu_resistant <- fixed(0); label("Additive residual SD of faecal E. coli above the ECOFF, not reported (log10 CFU/g)") # S2 Appendix: y4 errorModel=constant(a4); final a4 not reported
  })

  model({
    # Individual parameters (log-normal, Table 1 legend)
    ka <- exp(lka)
    vc <- exp(lvc + etalvc)
    k_central_colon <- exp(lk_central_colon + etalk_central_colon)
    kel_colon <- exp(lkel_colon + etalkel_colon)
    kgrow <- exp(lkgrow + etalkgrow)
    cfumax <- log10_cfumax * exp(etalog10_cfumax)
    ec50_s <- exp(lec50_s + etalec50_s)
    ec50_r <- exp(lec50_r)
    cfu0_resistant <- log10_cfu0_resistant * exp(etalog10_cfu0_resistant)

    # Drug: subcutaneous depot (S, mg) -> plasma (P = central / vc, ug/mL)
    # -> colon (C, ug/mL), Eq 1
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - k_central_colon * central
    Cc <- central / vc
    d/dt(colon) <- k_central_colon * Cc - kel_colon * colon
    Ccolon <- colon

    # Bacteria on the log10 CFU/g scale (E = log_cfu, R = log_cfu_resistant);
    # Eq 2, which is Eq 1 when fitcost = 0. Killing fractions C/(C + C50) per h.
    kill_s <- Ccolon / (Ccolon + ec50_s)
    kill_r <- Ccolon / (Ccolon + ec50_r)
    crowd <- 1 - log_cfu / cfumax
    d/dt(log_cfu) <- kgrow * crowd * (log_cfu - fitcost * log_cfu_resistant) -
      kill_s * (log_cfu - log_cfu_resistant) - kill_r * log_cfu_resistant
    d/dt(log_cfu_resistant) <- (1 - fitcost) * kgrow * crowd * log_cfu_resistant -
      kill_r * log_cfu_resistant

    log_cfu(0) <- STOOL_BL_LOG10CFU
    log_cfu_resistant(0) <- cfu0_resistant

    Cc ~ add(addSd)
    Ccolon ~ add(addSd_Ccolon)
    log_cfu ~ add(addSd_log_cfu)
    log_cfu_resistant ~ add(addSd_log_cfu_resistant)
  })
}
