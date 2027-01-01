Drusano_2014_linezolid_rifampicin <- function() {
  description <- paste(
    "In vitro (Mycobacterium tuberculosis H37Rv). Mechanistic QSP hollow-fiber",
    "infection model (HFIM) PK/PD model of linezolid (Drug 1) and rifampicin",
    "(Drug 2) alone and in combination against log-phase M. tuberculosis H37Rv.",
    "Two linear one-compartment IV infusion PK states (2-h infusion q24h) drive",
    "three bacterial subpopulations (fully susceptible S, linezolid-resistant",
    "R_lzd, and rifampicin-resistant R_rif) with logistic carrying-capacity",
    "growth (POPMAX) and drug kill governed by Greco's implicit Universal",
    "Response Surface Approach (URSA), solved inside model() via an unrolled",
    "14-step bracketed bisection plus 4-step safeguarded Newton-Raphson",
    "root-finder. Parameter values are the NPAG non-parametric Table 1 medians",
    "(deterministic typical-value model; no parametric OMEGA or residual error",
    "reported). CAUTION: with Table 1 literal subscripts (Drug 1 = linezolid,",
    "Drug 2 = rifampicin), monotherapy kill of linezolid 150 mg and rifampicin",
    "900 mg diverges from Figure 1A and Table 1 negative alpha_r1 triggers",
    "Greco's high-concentration antagonism collapse; see vignette."
  )
  reference <- paste(
    "Drusano GL, Neely M, Van Guilder M, Schumitzky A, Brown D, Fikes S,",
    "Peloquin C, Louie A. Analysis of combination drug therapy to develop",
    "regimens with shortened duration of treatment for tuberculosis.",
    "PLoS ONE. 2014;9(7):e101311. doi:10.1371/journal.pone.0101311.",
    "PMID: 25003557. PMCID: PMC4086932.",
    "Structural equations: Materials and Methods, 'Population Combination",
    "Therapy Model', Equations 1-5 and Greco URSA (Greco et al., Pharmacol Rev",
    "1995;47:331-385). Parameter estimates: Table 1 (NPAG median vector used",
    "for Bayesian posterior outputs; Table 1 mean and SD and Table 2 alpha",
    "95% CIs documented in vignette)."
  )
  vignette <- "Drusano_2014_linezolid_rifampicin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("central_lzd", "central_rif")

  compartmentData <- list(
    central_lzd = list(
      analyte = "linezolid",
      units = "mg",
      specimen = "culture medium",
      verified = TRUE
    ),
    central_rif = list(
      analyte = "rifampicin",
      units = "mg",
      specimen = "culture medium",
      verified = TRUE
    ),
    S = list(
      analyte = "Mycobacterium tuberculosis H37Rv (susceptible to linezolid and rifampicin)",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    R_lzd = list(
      analyte = "Mycobacterium tuberculosis H37Rv (linezolid-resistant, rifampicin-susceptible)",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    R_rif = list(
      analyte = "Mycobacterium tuberculosis H37Rv (rifampicin-resistant, linezolid-susceptible)",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (Mycobacterium tuberculosis H37Rv, log-phase)",
    n_subjects = 16L,
    n_studies = 1L,
    organism = "Mycobacterium tuberculosis strain H37Rv (log-phase growth in 7H9 Middlebrook broth + 10% ADC + 0.3% DMSO)",
    mic_values = c(linezolid = "1.0 mg/L", rifampicin = "0.25 mg/L"),
    mutation_frequency = c(
      linezolid = "-6.93 +/- 0.44 log10 CFU at 2 mg/L (2x MIC)",
      rifampicin = "-5.77 +/- 0.48 log10 CFU at 1 mg/L (4x MIC critical concentration)"
    ),
    model_system = paste(
      "In vitro hollow-fiber infection model (HFIM) with 16 arms: 1 no-treatment",
      "control, 6 monotherapy arms (linezolid 150, 300, 600 mg daily; rifampicin",
      "200, 600, 900 mg daily), and all 9 two-drug combinations over 28 days",
      "(672 h; Figure 3 Monte Carlo horizon 27 days = 648 h). Free-drug",
      "exposures administered as 2-h infusions q24h; simulated half-lives 8.5 h",
      "(linezolid) and 3 h (rifampicin) via the Blaser method."
    ),
    initial_inoculum = paste(
      "~1e6 CFU/mL total (6.0 log10 CFU/mL in Figures 1A, 1B, 3A, 3B; not",
      "tabulated in Table 1); pre-existing resistant subpopulations estimated in",
      "Table 1 as INIT4 median 2.72 CFU/mL (linezolid-resistant) and INIT5",
      "median 1.98 CFU/mL (rifampicin-resistant)."
    ),
    dose_range = "linezolid 150, 300, 600 mg q24h (2-h infusion); rifampicin 200, 600, 900 mg q24h (2-h infusion); alone and in all 9 combinations",
    disease_state = "not applicable (in vitro tuberculosis HFIM)",
    notes = paste(
      "Fitted in NPAG (Non-Parametric Adaptive Grid) across the 16 HFIM arms;",
      "Results states the median parameter vector was employed to obtain the",
      "Bayesian posterior estimates for each system output (Table 1 reports",
      "mean, median, and marginal SD; no parametric covariance matrix or assay",
      "error polynomial is published). The paper's 1,000-subject clinical Monte",
      "Carlo simulations (Figure 3 and ELF target attainment) additionally used",
      "external human ELF PK from McGee et al., Honeybourne et al., Boselli et",
      "al., Goutelle et al., and Boeree et al., which are not tabulated in this",
      "article."
    )
  )

  ini({
    # --- Linezolid (Drug 1) one-compartment HFIM PK (Table 1 medians) ---
    lvc_lzd <- log(81.9); label("Linezolid central volume of distribution V1 (L)") # Table 1: V1 median 81.9 L (mean 83.5, SD 22.4)
    lcl_lzd <- log(6.19); label("Linezolid clearance CL1 (L/h)") # Table 1: CL1 median 6.19 L/h (mean 6.20, SD 0.748)

    # --- Rifampicin (Drug 2) one-compartment HFIM PK (Table 1 medians) ---
    lvc_rif <- log(141);  label("Rifampicin central volume of distribution V2 (L)") # Table 1: V2 median 141 L (mean 139, SD 10.9)
    lcl_rif <- log(31.5); label("Rifampicin clearance CL2 (L/h)") # Table 1: CL2 median 31.5 L/h (mean 30.8, SD 1.77)

    # --- Shared carrying capacity and initial inocula (Table 1 & Figures 1/3) ---
    lbmax <- log(7.24e8); label("Maximum bacterial carrying capacity POPMAX (CFU/mL)") # Table 1: POPMAX median 7.24e8 CFU/mL (mean 7.85e9, SD 1.75e10)
    linoculum_susceptible <- fixed(log(1e6)); label("Initial susceptible bacterial inoculum; figure-derived from Figures 1 and 3 (CFU/mL)") # Figures 1A, 1B, 3A, 3B: t=0 total/susceptible count = 6.0 log10 CFU/mL = 1e6 CFU/mL (not tabulated in Table 1)
    linoculum_linezolid_resistant <- log(2.72); label("Initial linezolid-resistant subpopulation inoculum INIT4 (CFU/mL)") # Table 1: INIT4 median 2.72 CFU/mL (mean 1.88, SD 1.87)
    linoculum_rifampicin_resistant <- log(1.98); label("Initial rifampicin-resistant subpopulation inoculum INIT5 (CFU/mL)") # Table 1: INIT5 median 1.98 CFU/mL (mean 1.50, SD 1.14)

    # --- Fully susceptible subpopulation S (Table 1 medians) ---
    lkgrow <- log(0.107); label("Maximal growth rate constant of susceptible subpopulation Kgs (1/h)") # Table 1: Kgs median 0.107 h^-1 (mean 0.100, SD 0.0464)
    lemax <- log(0.170); label("Maximal kill rate constant of susceptible subpopulation Kks (1/h)") # Table 1: Kks median 0.170 h^-1 (mean 0.235, SD 0.130)
    lec50_lzd <- log(0.358); label("Linezolid concentration for half-maximal kill of susceptible subpopulation E501s (mg/L)") # Table 1: E501s median 0.358 mg/L (mean 0.527, SD 0.389)
    lec50_rif <- log(2.33); label("Rifampicin concentration for half-maximal kill of susceptible subpopulation E502s (mg/L)") # Table 1: E502s median 2.33 mg/L (mean 2.72, SD 2.38)
    hill_lzd <- 4.64; label("Linezolid Hill coefficient on susceptible subpopulation H1s (unitless)") # Table 1: H1s median 4.64 (mean 4.60, SD 1.85)
    hill_rif <- 2.35; label("Rifampicin Hill coefficient on susceptible subpopulation H2s (unitless)") # Table 1: H2s median 2.35 (mean 2.26, SD 1.07)
    greco_int <- -0.232; label("Greco URSA interaction parameter for susceptible subpopulation alpha_s (unitless)") # Table 1: alpha_s median -0.232 (mean -0.954, SD 4.73); Table 2: median -0.232 (95% CI -8.701 to 7.295)

    # --- Linezolid-resistant, rifampicin-susceptible subpopulation R_lzd (Table 1 medians) ---
    lkgrow_lzd <- log(0.0198); label("Maximal growth rate constant of linezolid-resistant subpopulation Kgr1 (1/h)") # Table 1: Kgr1 median 0.0198 h^-1 (mean 0.0232, SD 0.0116)
    lemax_lzd <- log(0.318); label("Maximal kill rate constant of linezolid-resistant subpopulation Kkr1 (1/h)") # Table 1: Kkr1 median 0.318 h^-1 (mean 0.274, SD 0.113)
    lec50_lzd_r <- log(13.8); label("Linezolid concentration for half-maximal kill of linezolid-resistant subpopulation E50_1r1 (mg/L)") # Table 1: E50_1r1 median 13.8 mg/L (mean 13.5, SD 2.49)
    hill_lzd_r <- 20.3; label("Linezolid Hill coefficient on linezolid-resistant subpopulation H1r1 (unitless)") # Table 1: H1r1 median 20.3 (mean 18.4, SD 6.73)
    greco_int_lzd <- -6.11; label("Greco URSA interaction parameter for linezolid-resistant subpopulation alpha_r1 (unitless)") # Table 1: alpha_r1 median -6.11 (mean -4.55, SD 3.39); Table 2: median -5.725 (95% CI -11.309 to 2.615)

    # --- Rifampicin-resistant, linezolid-susceptible subpopulation R_rif (Table 1 medians) ---
    lkgrow_rif <- log(0.133); label("Maximal growth rate constant of rifampicin-resistant subpopulation Kgr2 (1/h)") # Table 1: Kgr2 median 0.133 h^-1 (mean 0.127, SD 0.0757)
    lemax_rif <- log(0.190); label("Maximal kill rate constant of rifampicin-resistant subpopulation Kkr2 (1/h)") # Table 1: Kkr2 median 0.190 h^-1 (mean 0.251, SD 0.112)
    lec50_rif_r <- log(6.01); label("Rifampicin concentration for half-maximal kill of rifampicin-resistant subpopulation E50_2r2 (mg/L)") # Table 1: E50_2r2 median 6.01 mg/L (mean 5.92, SD 0.829)
    hill_rif_r <- 15.8; label("Rifampicin Hill coefficient on rifampicin-resistant subpopulation H2r2 (unitless)") # Table 1: H2r2 median 15.8 (mean 15.3, SD 3.23)
    greco_int_rif <- -0.950; label("Greco URSA interaction parameter for rifampicin-resistant subpopulation alpha_r2 (unitless)") # Table 1: alpha_r2 median -0.950 (mean -0.431, SD 2.48); Table 2: median -0.917 (95% CI -4.85 to 4.422)

    # --- Residual error placeholders (not reported in paper; NPAG assay error omitted) ---
    addSd_lzd <- fixed(0); label("Additive residual SD on linezolid concentration; placeholder not reported in paper (mg/L)") # not reported in paper; set to 0
    addSd_rif <- fixed(0); label("Additive residual SD on rifampicin concentration; placeholder not reported in paper (mg/L)") # not reported in paper; set to 0
    addSd_log_cfu <- fixed(0); label("Additive residual SD on log10 total bacterial count; placeholder not reported in paper (log10 CFU/mL)") # not reported in paper; set to 0
    addSd_log_cfu_lzd <- fixed(0); label("Additive residual SD on log10 linezolid-resistant count; placeholder not reported in paper (log10 CFU/mL)") # not reported in paper; set to 0
    addSd_log_cfu_rif <- fixed(0); label("Additive residual SD on log10 rifampicin-resistant count; placeholder not reported in paper (log10 CFU/mL)") # not reported in paper; set to 0
  })

  model({
    # 1. Back-transform positive parameters
    vc_lzd <- exp(lvc_lzd)
    cl_lzd <- exp(lcl_lzd)
    vc_rif <- exp(lvc_rif)
    cl_rif <- exp(lcl_rif)
    bmax <- exp(lbmax)

    kgrow <- exp(lkgrow)
    emax <- exp(lemax)
    ec50_lzd <- exp(lec50_lzd)
    ec50_rif <- exp(lec50_rif)

    kgrow_lzd <- exp(lkgrow_lzd)
    emax_lzd <- exp(lemax_lzd)
    ec50_lzd_r <- exp(lec50_lzd_r)

    kgrow_rif <- exp(lkgrow_rif)
    emax_rif <- exp(lemax_rif)
    ec50_rif_r <- exp(lec50_rif_r)

    # 2. Drug PK ODEs (Equations 1 and 2; piecewise 2-h infusion inputs via event table)
    d/dt(central_lzd) <- -(cl_lzd / vc_lzd) * central_lzd
    d/dt(central_rif) <- -(cl_rif / vc_rif) * central_rif
    Cc_lzd <- central_lzd / vc_lzd
    Cc_rif <- central_rif / vc_rif

    # Guard against tiny negative integrator undershoot before log/power
    c_lzd_pos <- max(Cc_lzd, 0)
    c_rif_pos <- max(Cc_rif, 0)

    # 3. Greco URSA fractional kill multiplier M = 1 - E (Econ = 1.0)
    # Standard Greco (1995) URSA implicit equation in u = M / (1 - M) = exp(lu):
    #   f(lu) = x1 * exp(-a * lu) + x2 * exp(-b * lu)
    #         + alpha * x1 * x2 * exp(-0.5 * (a + b) * lu) - 1 = 0
    # where x1 = C1 / EC50_1, x2 = C2 / EC50_2, a = 1 / H1, b = 1 / H2, and
    # M = expit(lu). Solved per subpopulation by 14 unrolled bisection steps on
    # [-60, 60] followed by 4 safeguarded Newton-Raphson iterations (smooth to
    # ~1e-13 for LSODA). Single-drug limits use exact overflow-safe expit().

    # 3a. Susceptible subpopulation S (MS)
    ms_m <- 0
    if (c_lzd_pos > 1e-12 && c_rif_pos <= 1e-12) {
      ms_m <- expit(hill_lzd * log(c_lzd_pos / ec50_lzd))
    } else if (c_lzd_pos <= 1e-12 && c_rif_pos > 1e-12) {
      ms_m <- expit(hill_rif * log(c_rif_pos / ec50_rif))
    } else if (c_lzd_pos > 1e-12 && c_rif_pos > 1e-12) {
      ms_lx1 <- log(c_lzd_pos / ec50_lzd)
      ms_lx2 <- log(c_rif_pos / ec50_rif)
      ms_a <- 1 / hill_lzd
      ms_b <- 1 / hill_rif
      ms_ab <- 0.5 * (ms_a + ms_b)
      ms_lo <- -60
      ms_hi <- 60
      # 14 bracketed bisection steps (width 120 -> 0.0073)
      ms_lu <- 0.5 * (ms_lo + ms_hi)
      ms_fv <- exp(min(ms_lx1 - ms_a * ms_lu, 80)) + exp(min(ms_lx2 - ms_b * ms_lu, 80)) + greco_int * exp(min(ms_lx1 + ms_lx2 - ms_ab * ms_lu, 80)) - 1
      if (ms_fv > 0) { ms_lo <- ms_lu } else { ms_hi <- ms_lu }
      ms_lu <- 0.5 * (ms_lo + ms_hi)
      ms_fv <- exp(min(ms_lx1 - ms_a * ms_lu, 80)) + exp(min(ms_lx2 - ms_b * ms_lu, 80)) + greco_int * exp(min(ms_lx1 + ms_lx2 - ms_ab * ms_lu, 80)) - 1
      if (ms_fv > 0) { ms_lo <- ms_lu } else { ms_hi <- ms_lu }
      ms_lu <- 0.5 * (ms_lo + ms_hi)
      ms_fv <- exp(min(ms_lx1 - ms_a * ms_lu, 80)) + exp(min(ms_lx2 - ms_b * ms_lu, 80)) + greco_int * exp(min(ms_lx1 + ms_lx2 - ms_ab * ms_lu, 80)) - 1
      if (ms_fv > 0) { ms_lo <- ms_lu } else { ms_hi <- ms_lu }
      ms_lu <- 0.5 * (ms_lo + ms_hi)
      ms_fv <- exp(min(ms_lx1 - ms_a * ms_lu, 80)) + exp(min(ms_lx2 - ms_b * ms_lu, 80)) + greco_int * exp(min(ms_lx1 + ms_lx2 - ms_ab * ms_lu, 80)) - 1
      if (ms_fv > 0) { ms_lo <- ms_lu } else { ms_hi <- ms_lu }
      ms_lu <- 0.5 * (ms_lo + ms_hi)
      ms_fv <- exp(min(ms_lx1 - ms_a * ms_lu, 80)) + exp(min(ms_lx2 - ms_b * ms_lu, 80)) + greco_int * exp(min(ms_lx1 + ms_lx2 - ms_ab * ms_lu, 80)) - 1
      if (ms_fv > 0) { ms_lo <- ms_lu } else { ms_hi <- ms_lu }
      ms_lu <- 0.5 * (ms_lo + ms_hi)
      ms_fv <- exp(min(ms_lx1 - ms_a * ms_lu, 80)) + exp(min(ms_lx2 - ms_b * ms_lu, 80)) + greco_int * exp(min(ms_lx1 + ms_lx2 - ms_ab * ms_lu, 80)) - 1
      if (ms_fv > 0) { ms_lo <- ms_lu } else { ms_hi <- ms_lu }
      ms_lu <- 0.5 * (ms_lo + ms_hi)
      ms_fv <- exp(min(ms_lx1 - ms_a * ms_lu, 80)) + exp(min(ms_lx2 - ms_b * ms_lu, 80)) + greco_int * exp(min(ms_lx1 + ms_lx2 - ms_ab * ms_lu, 80)) - 1
      if (ms_fv > 0) { ms_lo <- ms_lu } else { ms_hi <- ms_lu }
      ms_lu <- 0.5 * (ms_lo + ms_hi)
      ms_fv <- exp(min(ms_lx1 - ms_a * ms_lu, 80)) + exp(min(ms_lx2 - ms_b * ms_lu, 80)) + greco_int * exp(min(ms_lx1 + ms_lx2 - ms_ab * ms_lu, 80)) - 1
      if (ms_fv > 0) { ms_lo <- ms_lu } else { ms_hi <- ms_lu }
      ms_lu <- 0.5 * (ms_lo + ms_hi)
      ms_fv <- exp(min(ms_lx1 - ms_a * ms_lu, 80)) + exp(min(ms_lx2 - ms_b * ms_lu, 80)) + greco_int * exp(min(ms_lx1 + ms_lx2 - ms_ab * ms_lu, 80)) - 1
      if (ms_fv > 0) { ms_lo <- ms_lu } else { ms_hi <- ms_lu }
      ms_lu <- 0.5 * (ms_lo + ms_hi)
      ms_fv <- exp(min(ms_lx1 - ms_a * ms_lu, 80)) + exp(min(ms_lx2 - ms_b * ms_lu, 80)) + greco_int * exp(min(ms_lx1 + ms_lx2 - ms_ab * ms_lu, 80)) - 1
      if (ms_fv > 0) { ms_lo <- ms_lu } else { ms_hi <- ms_lu }
      ms_lu <- 0.5 * (ms_lo + ms_hi)
      ms_fv <- exp(min(ms_lx1 - ms_a * ms_lu, 80)) + exp(min(ms_lx2 - ms_b * ms_lu, 80)) + greco_int * exp(min(ms_lx1 + ms_lx2 - ms_ab * ms_lu, 80)) - 1
      if (ms_fv > 0) { ms_lo <- ms_lu } else { ms_hi <- ms_lu }
      ms_lu <- 0.5 * (ms_lo + ms_hi)
      ms_fv <- exp(min(ms_lx1 - ms_a * ms_lu, 80)) + exp(min(ms_lx2 - ms_b * ms_lu, 80)) + greco_int * exp(min(ms_lx1 + ms_lx2 - ms_ab * ms_lu, 80)) - 1
      if (ms_fv > 0) { ms_lo <- ms_lu } else { ms_hi <- ms_lu }
      ms_lu <- 0.5 * (ms_lo + ms_hi)
      ms_fv <- exp(min(ms_lx1 - ms_a * ms_lu, 80)) + exp(min(ms_lx2 - ms_b * ms_lu, 80)) + greco_int * exp(min(ms_lx1 + ms_lx2 - ms_ab * ms_lu, 80)) - 1
      if (ms_fv > 0) { ms_lo <- ms_lu } else { ms_hi <- ms_lu }
      ms_lu <- 0.5 * (ms_lo + ms_hi)
      ms_fv <- exp(min(ms_lx1 - ms_a * ms_lu, 80)) + exp(min(ms_lx2 - ms_b * ms_lu, 80)) + greco_int * exp(min(ms_lx1 + ms_lx2 - ms_ab * ms_lu, 80)) - 1
      if (ms_fv > 0) { ms_lo <- ms_lu } else { ms_hi <- ms_lu }
      # 4 safeguarded Newton-Raphson polishing steps
      ms_lu <- 0.5 * (ms_lo + ms_hi)
      ms_t1 <- exp(min(ms_lx1 - ms_a * ms_lu, 80))
      ms_t2 <- exp(min(ms_lx2 - ms_b * ms_lu, 80))
      ms_t3 <- greco_int * exp(min(ms_lx1 + ms_lx2 - ms_ab * ms_lu, 80))
      ms_fv <- ms_t1 + ms_t2 + ms_t3 - 1
      if (ms_fv > 0) { ms_lo <- ms_lu } else { ms_hi <- ms_lu }
      ms_df <- -ms_a * ms_t1 - ms_b * ms_t2 - ms_ab * ms_t3
      if (abs(ms_df) > 1e-12) { ms_cand <- ms_lu - ms_fv / ms_df } else { ms_cand <- 0.5 * (ms_lo + ms_hi) }
      if (ms_cand > ms_lo && ms_cand < ms_hi) { ms_lu <- ms_cand } else { ms_lu <- 0.5 * (ms_lo + ms_hi) }
      ms_t1 <- exp(min(ms_lx1 - ms_a * ms_lu, 80))
      ms_t2 <- exp(min(ms_lx2 - ms_b * ms_lu, 80))
      ms_t3 <- greco_int * exp(min(ms_lx1 + ms_lx2 - ms_ab * ms_lu, 80))
      ms_fv <- ms_t1 + ms_t2 + ms_t3 - 1
      if (ms_fv > 0) { ms_lo <- ms_lu } else { ms_hi <- ms_lu }
      ms_df <- -ms_a * ms_t1 - ms_b * ms_t2 - ms_ab * ms_t3
      if (abs(ms_df) > 1e-12) { ms_cand <- ms_lu - ms_fv / ms_df } else { ms_cand <- 0.5 * (ms_lo + ms_hi) }
      if (ms_cand > ms_lo && ms_cand < ms_hi) { ms_lu <- ms_cand } else { ms_lu <- 0.5 * (ms_lo + ms_hi) }
      ms_t1 <- exp(min(ms_lx1 - ms_a * ms_lu, 80))
      ms_t2 <- exp(min(ms_lx2 - ms_b * ms_lu, 80))
      ms_t3 <- greco_int * exp(min(ms_lx1 + ms_lx2 - ms_ab * ms_lu, 80))
      ms_fv <- ms_t1 + ms_t2 + ms_t3 - 1
      if (ms_fv > 0) { ms_lo <- ms_lu } else { ms_hi <- ms_lu }
      ms_df <- -ms_a * ms_t1 - ms_b * ms_t2 - ms_ab * ms_t3
      if (abs(ms_df) > 1e-12) { ms_cand <- ms_lu - ms_fv / ms_df } else { ms_cand <- 0.5 * (ms_lo + ms_hi) }
      if (ms_cand > ms_lo && ms_cand < ms_hi) { ms_lu <- ms_cand } else { ms_lu <- 0.5 * (ms_lo + ms_hi) }
      ms_t1 <- exp(min(ms_lx1 - ms_a * ms_lu, 80))
      ms_t2 <- exp(min(ms_lx2 - ms_b * ms_lu, 80))
      ms_t3 <- greco_int * exp(min(ms_lx1 + ms_lx2 - ms_ab * ms_lu, 80))
      ms_fv <- ms_t1 + ms_t2 + ms_t3 - 1
      if (ms_fv > 0) { ms_lo <- ms_lu } else { ms_hi <- ms_lu }
      ms_df <- -ms_a * ms_t1 - ms_b * ms_t2 - ms_ab * ms_t3
      if (abs(ms_df) > 1e-12) { ms_cand <- ms_lu - ms_fv / ms_df } else { ms_cand <- 0.5 * (ms_lo + ms_hi) }
      if (ms_cand > ms_lo && ms_cand < ms_hi) { ms_lu <- ms_cand } else { ms_lu <- 0.5 * (ms_lo + ms_hi) }
      ms_m <- expit(ms_lu)
    }

    # 3b. Linezolid-resistant, rifampicin-susceptible subpopulation R_lzd (MR1)
    # Uses resistant linezolid E50_1r1 / H1r1 and susceptible rifampicin E502s / H2s.
    mr1_m <- 0
    if (c_lzd_pos > 1e-12 && c_rif_pos <= 1e-12) {
      mr1_m <- expit(hill_lzd_r * log(c_lzd_pos / ec50_lzd_r))
    } else if (c_lzd_pos <= 1e-12 && c_rif_pos > 1e-12) {
      mr1_m <- expit(hill_rif * log(c_rif_pos / ec50_rif))
    } else if (c_lzd_pos > 1e-12 && c_rif_pos > 1e-12) {
      mr1_lx1 <- log(c_lzd_pos / ec50_lzd_r)
      mr1_lx2 <- log(c_rif_pos / ec50_rif)
      mr1_a <- 1 / hill_lzd_r
      mr1_b <- 1 / hill_rif
      mr1_ab <- 0.5 * (mr1_a + mr1_b)
      mr1_lo <- -60
      mr1_hi <- 60
      # 14 bracketed bisection steps
      mr1_lu <- 0.5 * (mr1_lo + mr1_hi)
      mr1_fv <- exp(min(mr1_lx1 - mr1_a * mr1_lu, 80)) + exp(min(mr1_lx2 - mr1_b * mr1_lu, 80)) + greco_int_lzd * exp(min(mr1_lx1 + mr1_lx2 - mr1_ab * mr1_lu, 80)) - 1
      if (mr1_fv > 0) { mr1_lo <- mr1_lu } else { mr1_hi <- mr1_lu }
      mr1_lu <- 0.5 * (mr1_lo + mr1_hi)
      mr1_fv <- exp(min(mr1_lx1 - mr1_a * mr1_lu, 80)) + exp(min(mr1_lx2 - mr1_b * mr1_lu, 80)) + greco_int_lzd * exp(min(mr1_lx1 + mr1_lx2 - mr1_ab * mr1_lu, 80)) - 1
      if (mr1_fv > 0) { mr1_lo <- mr1_lu } else { mr1_hi <- mr1_lu }
      mr1_lu <- 0.5 * (mr1_lo + mr1_hi)
      mr1_fv <- exp(min(mr1_lx1 - mr1_a * mr1_lu, 80)) + exp(min(mr1_lx2 - mr1_b * mr1_lu, 80)) + greco_int_lzd * exp(min(mr1_lx1 + mr1_lx2 - mr1_ab * mr1_lu, 80)) - 1
      if (mr1_fv > 0) { mr1_lo <- mr1_lu } else { mr1_hi <- mr1_lu }
      mr1_lu <- 0.5 * (mr1_lo + mr1_hi)
      mr1_fv <- exp(min(mr1_lx1 - mr1_a * mr1_lu, 80)) + exp(min(mr1_lx2 - mr1_b * mr1_lu, 80)) + greco_int_lzd * exp(min(mr1_lx1 + mr1_lx2 - mr1_ab * mr1_lu, 80)) - 1
      if (mr1_fv > 0) { mr1_lo <- mr1_lu } else { mr1_hi <- mr1_lu }
      mr1_lu <- 0.5 * (mr1_lo + mr1_hi)
      mr1_fv <- exp(min(mr1_lx1 - mr1_a * mr1_lu, 80)) + exp(min(mr1_lx2 - mr1_b * mr1_lu, 80)) + greco_int_lzd * exp(min(mr1_lx1 + mr1_lx2 - mr1_ab * mr1_lu, 80)) - 1
      if (mr1_fv > 0) { mr1_lo <- mr1_lu } else { mr1_hi <- mr1_lu }
      mr1_lu <- 0.5 * (mr1_lo + mr1_hi)
      mr1_fv <- exp(min(mr1_lx1 - mr1_a * mr1_lu, 80)) + exp(min(mr1_lx2 - mr1_b * mr1_lu, 80)) + greco_int_lzd * exp(min(mr1_lx1 + mr1_lx2 - mr1_ab * mr1_lu, 80)) - 1
      if (mr1_fv > 0) { mr1_lo <- mr1_lu } else { mr1_hi <- mr1_lu }
      mr1_lu <- 0.5 * (mr1_lo + mr1_hi)
      mr1_fv <- exp(min(mr1_lx1 - mr1_a * mr1_lu, 80)) + exp(min(mr1_lx2 - mr1_b * mr1_lu, 80)) + greco_int_lzd * exp(min(mr1_lx1 + mr1_lx2 - mr1_ab * mr1_lu, 80)) - 1
      if (mr1_fv > 0) { mr1_lo <- mr1_lu } else { mr1_hi <- mr1_lu }
      mr1_lu <- 0.5 * (mr1_lo + mr1_hi)
      mr1_fv <- exp(min(mr1_lx1 - mr1_a * mr1_lu, 80)) + exp(min(mr1_lx2 - mr1_b * mr1_lu, 80)) + greco_int_lzd * exp(min(mr1_lx1 + mr1_lx2 - mr1_ab * mr1_lu, 80)) - 1
      if (mr1_fv > 0) { mr1_lo <- mr1_lu } else { mr1_hi <- mr1_lu }
      mr1_lu <- 0.5 * (mr1_lo + mr1_hi)
      mr1_fv <- exp(min(mr1_lx1 - mr1_a * mr1_lu, 80)) + exp(min(mr1_lx2 - mr1_b * mr1_lu, 80)) + greco_int_lzd * exp(min(mr1_lx1 + mr1_lx2 - mr1_ab * mr1_lu, 80)) - 1
      if (mr1_fv > 0) { mr1_lo <- mr1_lu } else { mr1_hi <- mr1_lu }
      mr1_lu <- 0.5 * (mr1_lo + mr1_hi)
      mr1_fv <- exp(min(mr1_lx1 - mr1_a * mr1_lu, 80)) + exp(min(mr1_lx2 - mr1_b * mr1_lu, 80)) + greco_int_lzd * exp(min(mr1_lx1 + mr1_lx2 - mr1_ab * mr1_lu, 80)) - 1
      if (mr1_fv > 0) { mr1_lo <- mr1_lu } else { mr1_hi <- mr1_lu }
      mr1_lu <- 0.5 * (mr1_lo + mr1_hi)
      mr1_fv <- exp(min(mr1_lx1 - mr1_a * mr1_lu, 80)) + exp(min(mr1_lx2 - mr1_b * mr1_lu, 80)) + greco_int_lzd * exp(min(mr1_lx1 + mr1_lx2 - mr1_ab * mr1_lu, 80)) - 1
      if (mr1_fv > 0) { mr1_lo <- mr1_lu } else { mr1_hi <- mr1_lu }
      mr1_lu <- 0.5 * (mr1_lo + mr1_hi)
      mr1_fv <- exp(min(mr1_lx1 - mr1_a * mr1_lu, 80)) + exp(min(mr1_lx2 - mr1_b * mr1_lu, 80)) + greco_int_lzd * exp(min(mr1_lx1 + mr1_lx2 - mr1_ab * mr1_lu, 80)) - 1
      if (mr1_fv > 0) { mr1_lo <- mr1_lu } else { mr1_hi <- mr1_lu }
      mr1_lu <- 0.5 * (mr1_lo + mr1_hi)
      mr1_fv <- exp(min(mr1_lx1 - mr1_a * mr1_lu, 80)) + exp(min(mr1_lx2 - mr1_b * mr1_lu, 80)) + greco_int_lzd * exp(min(mr1_lx1 + mr1_lx2 - mr1_ab * mr1_lu, 80)) - 1
      if (mr1_fv > 0) { mr1_lo <- mr1_lu } else { mr1_hi <- mr1_lu }
      mr1_lu <- 0.5 * (mr1_lo + mr1_hi)
      mr1_fv <- exp(min(mr1_lx1 - mr1_a * mr1_lu, 80)) + exp(min(mr1_lx2 - mr1_b * mr1_lu, 80)) + greco_int_lzd * exp(min(mr1_lx1 + mr1_lx2 - mr1_ab * mr1_lu, 80)) - 1
      if (mr1_fv > 0) { mr1_lo <- mr1_lu } else { mr1_hi <- mr1_lu }
      # 4 safeguarded Newton-Raphson polishing steps
      mr1_lu <- 0.5 * (mr1_lo + mr1_hi)
      mr1_t1 <- exp(min(mr1_lx1 - mr1_a * mr1_lu, 80))
      mr1_t2 <- exp(min(mr1_lx2 - mr1_b * mr1_lu, 80))
      mr1_t3 <- greco_int_lzd * exp(min(mr1_lx1 + mr1_lx2 - mr1_ab * mr1_lu, 80))
      mr1_fv <- mr1_t1 + mr1_t2 + mr1_t3 - 1
      if (mr1_fv > 0) { mr1_lo <- mr1_lu } else { mr1_hi <- mr1_lu }
      mr1_df <- -mr1_a * mr1_t1 - mr1_b * mr1_t2 - mr1_ab * mr1_t3
      if (abs(mr1_df) > 1e-12) { mr1_cand <- mr1_lu - mr1_fv / mr1_df } else { mr1_cand <- 0.5 * (mr1_lo + mr1_hi) }
      if (mr1_cand > mr1_lo && mr1_cand < mr1_hi) { mr1_lu <- mr1_cand } else { mr1_lu <- 0.5 * (mr1_lo + mr1_hi) }
      mr1_t1 <- exp(min(mr1_lx1 - mr1_a * mr1_lu, 80))
      mr1_t2 <- exp(min(mr1_lx2 - mr1_b * mr1_lu, 80))
      mr1_t3 <- greco_int_lzd * exp(min(mr1_lx1 + mr1_lx2 - mr1_ab * mr1_lu, 80))
      mr1_fv <- mr1_t1 + mr1_t2 + mr1_t3 - 1
      if (mr1_fv > 0) { mr1_lo <- mr1_lu } else { mr1_hi <- mr1_lu }
      mr1_df <- -mr1_a * mr1_t1 - mr1_b * mr1_t2 - mr1_ab * mr1_t3
      if (abs(mr1_df) > 1e-12) { mr1_cand <- mr1_lu - mr1_fv / mr1_df } else { mr1_cand <- 0.5 * (mr1_lo + mr1_hi) }
      if (mr1_cand > mr1_lo && mr1_cand < mr1_hi) { mr1_lu <- mr1_cand } else { mr1_lu <- 0.5 * (mr1_lo + mr1_hi) }
      mr1_t1 <- exp(min(mr1_lx1 - mr1_a * mr1_lu, 80))
      mr1_t2 <- exp(min(mr1_lx2 - mr1_b * mr1_lu, 80))
      mr1_t3 <- greco_int_lzd * exp(min(mr1_lx1 + mr1_lx2 - mr1_ab * mr1_lu, 80))
      mr1_fv <- mr1_t1 + mr1_t2 + mr1_t3 - 1
      if (mr1_fv > 0) { mr1_lo <- mr1_lu } else { mr1_hi <- mr1_lu }
      mr1_df <- -mr1_a * mr1_t1 - mr1_b * mr1_t2 - mr1_ab * mr1_t3
      if (abs(mr1_df) > 1e-12) { mr1_cand <- mr1_lu - mr1_fv / mr1_df } else { mr1_cand <- 0.5 * (mr1_lo + mr1_hi) }
      if (mr1_cand > mr1_lo && mr1_cand < mr1_hi) { mr1_lu <- mr1_cand } else { mr1_lu <- 0.5 * (mr1_lo + mr1_hi) }
      mr1_t1 <- exp(min(mr1_lx1 - mr1_a * mr1_lu, 80))
      mr1_t2 <- exp(min(mr1_lx2 - mr1_b * mr1_lu, 80))
      mr1_t3 <- greco_int_lzd * exp(min(mr1_lx1 + mr1_lx2 - mr1_ab * mr1_lu, 80))
      mr1_fv <- mr1_t1 + mr1_t2 + mr1_t3 - 1
      if (mr1_fv > 0) { mr1_lo <- mr1_lu } else { mr1_hi <- mr1_lu }
      mr1_df <- -mr1_a * mr1_t1 - mr1_b * mr1_t2 - mr1_ab * mr1_t3
      if (abs(mr1_df) > 1e-12) { mr1_cand <- mr1_lu - mr1_fv / mr1_df } else { mr1_cand <- 0.5 * (mr1_lo + mr1_hi) }
      if (mr1_cand > mr1_lo && mr1_cand < mr1_hi) { mr1_lu <- mr1_cand } else { mr1_lu <- 0.5 * (mr1_lo + mr1_hi) }
      mr1_m <- expit(mr1_lu)
    }

    # 3c. Rifampicin-resistant, linezolid-susceptible subpopulation R_rif (MR2)
    # Uses susceptible linezolid E501s / H1s and resistant rifampicin E50_2r2 / H2r2.
    mr2_m <- 0
    if (c_lzd_pos > 1e-12 && c_rif_pos <= 1e-12) {
      mr2_m <- expit(hill_lzd * log(c_lzd_pos / ec50_lzd))
    } else if (c_lzd_pos <= 1e-12 && c_rif_pos > 1e-12) {
      mr2_m <- expit(hill_rif_r * log(c_rif_pos / ec50_rif_r))
    } else if (c_lzd_pos > 1e-12 && c_rif_pos > 1e-12) {
      mr2_lx1 <- log(c_lzd_pos / ec50_lzd)
      mr2_lx2 <- log(c_rif_pos / ec50_rif_r)
      mr2_a <- 1 / hill_lzd
      mr2_b <- 1 / hill_rif_r
      mr2_ab <- 0.5 * (mr2_a + mr2_b)
      mr2_lo <- -60
      mr2_hi <- 60
      # 14 bracketed bisection steps
      mr2_lu <- 0.5 * (mr2_lo + mr2_hi)
      mr2_fv <- exp(min(mr2_lx1 - mr2_a * mr2_lu, 80)) + exp(min(mr2_lx2 - mr2_b * mr2_lu, 80)) + greco_int_rif * exp(min(mr2_lx1 + mr2_lx2 - mr2_ab * mr2_lu, 80)) - 1
      if (mr2_fv > 0) { mr2_lo <- mr2_lu } else { mr2_hi <- mr2_lu }
      mr2_lu <- 0.5 * (mr2_lo + mr2_hi)
      mr2_fv <- exp(min(mr2_lx1 - mr2_a * mr2_lu, 80)) + exp(min(mr2_lx2 - mr2_b * mr2_lu, 80)) + greco_int_rif * exp(min(mr2_lx1 + mr2_lx2 - mr2_ab * mr2_lu, 80)) - 1
      if (mr2_fv > 0) { mr2_lo <- mr2_lu } else { mr2_hi <- mr2_lu }
      mr2_lu <- 0.5 * (mr2_lo + mr2_hi)
      mr2_fv <- exp(min(mr2_lx1 - mr2_a * mr2_lu, 80)) + exp(min(mr2_lx2 - mr2_b * mr2_lu, 80)) + greco_int_rif * exp(min(mr2_lx1 + mr2_lx2 - mr2_ab * mr2_lu, 80)) - 1
      if (mr2_fv > 0) { mr2_lo <- mr2_lu } else { mr2_hi <- mr2_lu }
      mr2_lu <- 0.5 * (mr2_lo + mr2_hi)
      mr2_fv <- exp(min(mr2_lx1 - mr2_a * mr2_lu, 80)) + exp(min(mr2_lx2 - mr2_b * mr2_lu, 80)) + greco_int_rif * exp(min(mr2_lx1 + mr2_lx2 - mr2_ab * mr2_lu, 80)) - 1
      if (mr2_fv > 0) { mr2_lo <- mr2_lu } else { mr2_hi <- mr2_lu }
      mr2_lu <- 0.5 * (mr2_lo + mr2_hi)
      mr2_fv <- exp(min(mr2_lx1 - mr2_a * mr2_lu, 80)) + exp(min(mr2_lx2 - mr2_b * mr2_lu, 80)) + greco_int_rif * exp(min(mr2_lx1 + mr2_lx2 - mr2_ab * mr2_lu, 80)) - 1
      if (mr2_fv > 0) { mr2_lo <- mr2_lu } else { mr2_hi <- mr2_lu }
      mr2_lu <- 0.5 * (mr2_lo + mr2_hi)
      mr2_fv <- exp(min(mr2_lx1 - mr2_a * mr2_lu, 80)) + exp(min(mr2_lx2 - mr2_b * mr2_lu, 80)) + greco_int_rif * exp(min(mr2_lx1 + mr2_lx2 - mr2_ab * mr2_lu, 80)) - 1
      if (mr2_fv > 0) { mr2_lo <- mr2_lu } else { mr2_hi <- mr2_lu }
      mr2_lu <- 0.5 * (mr2_lo + mr2_hi)
      mr2_fv <- exp(min(mr2_lx1 - mr2_a * mr2_lu, 80)) + exp(min(mr2_lx2 - mr2_b * mr2_lu, 80)) + greco_int_rif * exp(min(mr2_lx1 + mr2_lx2 - mr2_ab * mr2_lu, 80)) - 1
      if (mr2_fv > 0) { mr2_lo <- mr2_lu } else { mr2_hi <- mr2_lu }
      mr2_lu <- 0.5 * (mr2_lo + mr2_hi)
      mr2_fv <- exp(min(mr2_lx1 - mr2_a * mr2_lu, 80)) + exp(min(mr2_lx2 - mr2_b * mr2_lu, 80)) + greco_int_rif * exp(min(mr2_lx1 + mr2_lx2 - mr2_ab * mr2_lu, 80)) - 1
      if (mr2_fv > 0) { mr2_lo <- mr2_lu } else { mr2_hi <- mr2_lu }
      mr2_lu <- 0.5 * (mr2_lo + mr2_hi)
      mr2_fv <- exp(min(mr2_lx1 - mr2_a * mr2_lu, 80)) + exp(min(mr2_lx2 - mr2_b * mr2_lu, 80)) + greco_int_rif * exp(min(mr2_lx1 + mr2_lx2 - mr2_ab * mr2_lu, 80)) - 1
      if (mr2_fv > 0) { mr2_lo <- mr2_lu } else { mr2_hi <- mr2_lu }
      mr2_lu <- 0.5 * (mr2_lo + mr2_hi)
      mr2_fv <- exp(min(mr2_lx1 - mr2_a * mr2_lu, 80)) + exp(min(mr2_lx2 - mr2_b * mr2_lu, 80)) + greco_int_rif * exp(min(mr2_lx1 + mr2_lx2 - mr2_ab * mr2_lu, 80)) - 1
      if (mr2_fv > 0) { mr2_lo <- mr2_lu } else { mr2_hi <- mr2_lu }
      mr2_lu <- 0.5 * (mr2_lo + mr2_hi)
      mr2_fv <- exp(min(mr2_lx1 - mr2_a * mr2_lu, 80)) + exp(min(mr2_lx2 - mr2_b * mr2_lu, 80)) + greco_int_rif * exp(min(mr2_lx1 + mr2_lx2 - mr2_ab * mr2_lu, 80)) - 1
      if (mr2_fv > 0) { mr2_lo <- mr2_lu } else { mr2_hi <- mr2_lu }
      mr2_lu <- 0.5 * (mr2_lo + mr2_hi)
      mr2_fv <- exp(min(mr2_lx1 - mr2_a * mr2_lu, 80)) + exp(min(mr2_lx2 - mr2_b * mr2_lu, 80)) + greco_int_rif * exp(min(mr2_lx1 + mr2_lx2 - mr2_ab * mr2_lu, 80)) - 1
      if (mr2_fv > 0) { mr2_lo <- mr2_lu } else { mr2_hi <- mr2_lu }
      mr2_lu <- 0.5 * (mr2_lo + mr2_hi)
      mr2_fv <- exp(min(mr2_lx1 - mr2_a * mr2_lu, 80)) + exp(min(mr2_lx2 - mr2_b * mr2_lu, 80)) + greco_int_rif * exp(min(mr2_lx1 + mr2_lx2 - mr2_ab * mr2_lu, 80)) - 1
      if (mr2_fv > 0) { mr2_lo <- mr2_lu } else { mr2_hi <- mr2_lu }
      mr2_lu <- 0.5 * (mr2_lo + mr2_hi)
      mr2_fv <- exp(min(mr2_lx1 - mr2_a * mr2_lu, 80)) + exp(min(mr2_lx2 - mr2_b * mr2_lu, 80)) + greco_int_rif * exp(min(mr2_lx1 + mr2_lx2 - mr2_ab * mr2_lu, 80)) - 1
      if (mr2_fv > 0) { mr2_lo <- mr2_lu } else { mr2_hi <- mr2_lu }
      # 4 safeguarded Newton-Raphson polishing steps
      mr2_lu <- 0.5 * (mr2_lo + mr2_hi)
      mr2_t1 <- exp(min(mr2_lx1 - mr2_a * mr2_lu, 80))
      mr2_t2 <- exp(min(mr2_lx2 - mr2_b * mr2_lu, 80))
      mr2_t3 <- greco_int_rif * exp(min(mr2_lx1 + mr2_lx2 - mr2_ab * mr2_lu, 80))
      mr2_fv <- mr2_t1 + mr2_t2 + mr2_t3 - 1
      if (mr2_fv > 0) { mr2_lo <- mr2_lu } else { mr2_hi <- mr2_lu }
      mr2_df <- -mr2_a * mr2_t1 - mr2_b * mr2_t2 - mr2_ab * mr2_t3
      if (abs(mr2_df) > 1e-12) { mr2_cand <- mr2_lu - mr2_fv / mr2_df } else { mr2_cand <- 0.5 * (mr2_lo + mr2_hi) }
      if (mr2_cand > mr2_lo && mr2_cand < mr2_hi) { mr2_lu <- mr2_cand } else { mr2_lu <- 0.5 * (mr2_lo + mr2_hi) }
      mr2_t1 <- exp(min(mr2_lx1 - mr2_a * mr2_lu, 80))
      mr2_t2 <- exp(min(mr2_lx2 - mr2_b * mr2_lu, 80))
      mr2_t3 <- greco_int_rif * exp(min(mr2_lx1 + mr2_lx2 - mr2_ab * mr2_lu, 80))
      mr2_fv <- mr2_t1 + mr2_t2 + mr2_t3 - 1
      if (mr2_fv > 0) { mr2_lo <- mr2_lu } else { mr2_hi <- mr2_lu }
      mr2_df <- -mr2_a * mr2_t1 - mr2_b * mr2_t2 - mr2_ab * mr2_t3
      if (abs(mr2_df) > 1e-12) { mr2_cand <- mr2_lu - mr2_fv / mr2_df } else { mr2_cand <- 0.5 * (mr2_lo + mr2_hi) }
      if (mr2_cand > mr2_lo && mr2_cand < mr2_hi) { mr2_lu <- mr2_cand } else { mr2_lu <- 0.5 * (mr2_lo + mr2_hi) }
      mr2_t1 <- exp(min(mr2_lx1 - mr2_a * mr2_lu, 80))
      mr2_t2 <- exp(min(mr2_lx2 - mr2_b * mr2_lu, 80))
      mr2_t3 <- greco_int_rif * exp(min(mr2_lx1 + mr2_lx2 - mr2_ab * mr2_lu, 80))
      mr2_fv <- mr2_t1 + mr2_t2 + mr2_t3 - 1
      if (mr2_fv > 0) { mr2_lo <- mr2_lu } else { mr2_hi <- mr2_lu }
      mr2_df <- -mr2_a * mr2_t1 - mr2_b * mr2_t2 - mr2_ab * mr2_t3
      if (abs(mr2_df) > 1e-12) { mr2_cand <- mr2_lu - mr2_fv / mr2_df } else { mr2_cand <- 0.5 * (mr2_lo + mr2_hi) }
      if (mr2_cand > mr2_lo && mr2_cand < mr2_hi) { mr2_lu <- mr2_cand } else { mr2_lu <- 0.5 * (mr2_lo + mr2_hi) }
      mr2_t1 <- exp(min(mr2_lx1 - mr2_a * mr2_lu, 80))
      mr2_t2 <- exp(min(mr2_lx2 - mr2_b * mr2_lu, 80))
      mr2_t3 <- greco_int_rif * exp(min(mr2_lx1 + mr2_lx2 - mr2_ab * mr2_lu, 80))
      mr2_fv <- mr2_t1 + mr2_t2 + mr2_t3 - 1
      if (mr2_fv > 0) { mr2_lo <- mr2_lu } else { mr2_hi <- mr2_lu }
      mr2_df <- -mr2_a * mr2_t1 - mr2_b * mr2_t2 - mr2_ab * mr2_t3
      if (abs(mr2_df) > 1e-12) { mr2_cand <- mr2_lu - mr2_fv / mr2_df } else { mr2_cand <- 0.5 * (mr2_lo + mr2_hi) }
      if (mr2_cand > mr2_lo && mr2_cand < mr2_hi) { mr2_lu <- mr2_cand } else { mr2_lu <- 0.5 * (mr2_lo + mr2_hi) }
      mr2_m <- expit(mr2_lu)
    }

    # 4. Bacterial subpopulation ODEs (Equations 3-5) and logistic capacity G
    s_pos <- max(S, 0)
    rlzd_pos <- max(R_lzd, 0)
    rrif_pos <- max(R_rif, 0)
    cfu_total <- s_pos + rlzd_pos + rrif_pos
    g_cap <- 1 - cfu_total / bmax

    S(0) <- exp(linoculum_susceptible)
    R_lzd(0) <- exp(linoculum_linezolid_resistant)
    R_rif(0) <- exp(linoculum_rifampicin_resistant)

    d/dt(S) <- kgrow * s_pos * g_cap - emax * ms_m * s_pos
    d/dt(R_lzd) <- kgrow_lzd * rlzd_pos * g_cap - emax_lzd * mr1_m * rlzd_pos
    d/dt(R_rif) <- kgrow_rif * rrif_pos * g_cap - emax_rif * mr2_m * rrif_pos

    # 5. System outputs (Outputs 1-5)
    # Outputs 1 & 2: Cc_lzd and Cc_rif (mg/L)
    # Outputs 3-5: log10 bacterial counts (CFU/mL) with 1e-10 floor against log10(0)
    log_cfu <- log10(cfu_total + 1e-10)
    log_cfu_lzd <- log10(rlzd_pos + 1e-10)
    log_cfu_rif <- log10(rrif_pos + 1e-10)

    Cc_lzd ~ add(addSd_lzd)
    Cc_rif ~ add(addSd_rif)
    log_cfu ~ add(addSd_log_cfu)
    log_cfu_lzd ~ add(addSd_log_cfu_lzd)
    log_cfu_rif ~ add(addSd_log_cfu_rif)
  })
}
