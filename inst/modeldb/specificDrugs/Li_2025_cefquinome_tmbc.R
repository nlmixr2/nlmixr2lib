Li_2025_cefquinome_tmbc <- function() {
  description <- "In vitro (peristaltic-pump one-compartment open dynamic PK/PD apparatus; Streptococcus uberis S0). Sigmoid Emax PK/PD-index model for the antibacterial effect of cefquinome against S. uberis, driven by %T > MBC (the percentage of the 0-72 h observation period during which the medium concentration exceeds the MBC of 0.125 ug/mL), fitted to the dynamic time-kill data of Li 2025 across the eight dose regimens. E is the maximum reduction of the S. uberis count from the starting inoculum in log10 CFU/mL (negative = reduction; the nadir of each dynamic time-kill curve in Figure 4, read before regrowth). Li 2025 Section 2.10 prints the equation E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N), but with the Table 4 values that equation does not reproduce the paper's own Figure 6, and for the sibling AUC0-72h/MBC fit it predicts LESS killing at higher exposure. The additive form E = E0 + Emax * Ce^N / (EC50^N + Ce^N), with Table 4's E0 as the zero-index effect and Table 4's Emax as the additional maximal increment, reproduces the fitted curve of Figure 6A (-3.96 at 0-40 %, -5.24 at 80 %, -6.60 at 100 %), so the printed equation is treated as a misprint and the additive form is packaged with the Table 4 values unchanged. Parameters from Li 2025 Table 4, T > MBC row: e0 = -3.96 log10 CFU/mL, emax = -3.44 log10 CFU/mL, EC50 = 85.62 %, Hill N = 7.73 (R^2 = 0.99); this is the paper's best-fitting index, from which it concludes that cefquinome is time-dependent against S. uberis. The index is supplied as the covariate FTMBC_CEFQ on the percent scale (0-100), one value per regimen. The observation log_cfu is the log10 count at the nadir, log10_cfu0 + E, constant in time; values at or below 0 mean eradication (below 1 CFU/mL). No variability or residual error magnitude was reported, so no eta parameters are present and addSd is FIXED at 0. Sibling models from the same paper: Li_2025_cefquinome_invitro_pk, Li_2025_cefquinome_killrate and Li_2025_cefquinome_aucmbc."
  reference <- paste(
    "Li C, Wang J, Guo F, Zhang F, Chen B, Wang Z, Cao D, Yu Z. (2025).",
    "Pharmacokinetic and pharmacodynamic integration and resistance analysis",
    "of cefquinome against Streptococcus uberis in vitro dynamic model.",
    "Frontiers in Microbiology 16:1533892. doi:10.3389/fmicb.2025.1533892.",
    "PMCID: PMC12325258.",
    "Model equation: Materials and methods, 'Pharmacokinetic-pharmacodynamic",
    "integration' (printed form misprinted; see description). Parameter",
    "estimates: Table 4, T > MBC row. Fitted curve: Figure 6A. Dynamic",
    "time-kill data: Figure 4.",
    sep = " "
  )
  vignette <- "Li_2025_cefquinome"
  units <- list(
    time = "h",
    dosing = "none (exposure enters as the FTMBC_CEFQ covariate, in percent)",
    concentration = "log10 CFU/mL (observation: count at the nadir of the dynamic time-kill curve)"
  )

  depends <- c("FTMBC_CEFQ")

  covariateData <- list(
    FTMBC_CEFQ = list(
      description = "Percentage of the 0-72 h observation period during which the cefquinome concentration in the central-chamber medium of the in vitro dynamic model exceeds the MBC against S. uberis S0 (%T > MBC)",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      notes = "One value per regimen, on the 0-100 percent scale (EC50 = 85.62 is on the same scale). MBC = 0.125 ug/mL (Li 2025 Results, 'MIC, MBC, and MPC'). Li 2025 computed the index from the measured HPLC concentration curves of Figure 5; the 0-72 h window is inferred from the paired AUC0-72h/MBC index and from Figure 6A, where the 1, 1.13 and 1.5 mg/L arms (above the MBC through 72 h in Figure 5) sit at about 100 %. Set to 0 for regimens that never exceed the MBC.",
      source_name = "%T > MBC (Li 2025 Table 4 'T > MBC (%)' and Figure 6A)"
    )
  )

  population <- list(
    species = "in vitro (dynamic PK/PD apparatus; Streptococcus uberis S0 culture)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Streptococcus uberis S0, isolated from the milk of a dairy cow with clinical mastitis; cefquinome MIC 0.0156 ug/mL, MBC 0.125 ug/mL, MPC 0.02 ug/mL",
    system = "In vitro dynamic model (central chamber of 800 mL medium holding a 20 mL semipermeable cellulose-membrane internal compartment, peristaltic pump at 0.7 mL/min) simulating mono-exponential cefquinome decline; see Li_2025_cefquinome_invitro_pk",
    starting_inoculum = "15 mL of 10^6-10^7 CFU/mL S. uberis in the internal compartment at time 0 (about 6.3-7.0 log10 CFU/mL at time 0 in Figure 4)",
    dose_range = "Drug-free control, five single doses (0.28, 0.5, 1, 1.13 and 1.5 mg/L) and three multiple-dose regimens at 24 h intervals (0.09 mg/L x 3, 0.5 mg/L x 2, 0.25 mg/L x 4)",
    sampling = "100 uL from the internal compartment at 0, 2, 4, 6, 8, 10, 12, 24, 36, 48, 72, 96, 120 and 144 h; triplicate experiments",
    disease_state = "not applicable (in vitro)",
    regions = "China (Nanjing Agricultural University)",
    notes = "Figure 6A shows eight points (one per treated regimen): three near 0-40 % at about -4, two near 80 % at about -5.4 and three near 100 % at about -6.6. The 1, 1.13 and 1.5 mg/L single doses eradicated the bacteria by 36 h without regrowth; all other regimens regrew to about 9 log10 CFU/mL by 96-144 h, which this index model does not describe."
  )

  ini({
    # Li 2025 Table 4, T > MBC row, in the additive form
    #   E = E0 + Emax * Ce^N / (EC50^N + Ce^N)
    # that reproduces Figure 6A. The printed Section 2.10 equation
    # E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N) does not (see the
    # description and the vignette). Both e0 and emax are negative
    # log10 changes, so they stay on the natural scale.
    e0 <- -3.96
    label("Maximum reduction of the S. uberis count at zero %T > MBC (log10 CFU/mL)") # Li 2025 Table 4, T > MBC row, E0 = -3.96
    emax <- -3.44
    label("Additional maximal reduction at saturating %T > MBC; negative = more killing (log10 CFU/mL)") # Li 2025 Table 4, T > MBC row, Emax = -3.44
    lec50 <- log(85.62)
    label("Log %T > MBC producing half the additional maximal effect EC50 (%)") # Li 2025 Table 4, T > MBC row, EC50 = 85.62
    lhill <- log(7.73)
    label("Log Hill coefficient N of the index-effect curve (unitless)") # Li 2025 Table 4, T > MBC row, Hill's slope = 7.73

    # Experimental design input, not an estimated parameter.
    log10_cfu0 <- fixed(6.7)
    label("log10 starting S. uberis density in the internal compartment (log10 CFU/mL)") # Read from Li 2025 Figure 4 by the maintainers: treated arms start at about 6.3-7.0 log10 CFU/mL, centre 6.7 (Methods: 10^6-10^7 CFU/mL)

    # Li 2025 Table 4 reports R^2 only, no residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported in Li 2025 (log10 CFU/mL)") # Li 2025 Table 4 reports R^2 only
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    ce <- FTMBC_CEFQ

    # Maximum change in log10 CFU/mL from the starting inoculum.
    eff_log10 <- e0 + emax * ce^hill / (ce^hill + ec50^hill)

    # log10 count at the nadir of the dynamic time-kill curve.
    log_cfu <- log10_cfu0 + eff_log10
    log_cfu ~ add(addSd)
  })
}
