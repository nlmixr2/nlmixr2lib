Li_2025_cefquinome_aucmbc <- function() {
  description <- "In vitro (peristaltic-pump one-compartment open dynamic PK/PD apparatus; Streptococcus uberis S0). Sigmoid Emax PK/PD-index model for the antibacterial effect of cefquinome against S. uberis, driven by AUC0-72h/MBC (the 0-72 h area under the medium concentration curve divided by the MBC of 0.125 ug/mL, in h), fitted to the dynamic time-kill data of Li 2025 across seven dose regimens. E is the maximum reduction of the S. uberis count from the starting inoculum in log10 CFU/mL (negative = reduction; the nadir of each dynamic time-kill curve in Figure 4, read before regrowth). Li 2025 Section 2.10 prints the equation E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N); with the Table 4 values for this index that equation gives -5.72 at zero exposure rising to -3.63 at an index of 300 h, i.e. LESS killing at higher exposure, contradicting Figure 6B. The additive form E = E0 + Emax * Ce^N / (EC50^N + Ce^N), with Table 4's E0 as the zero-index effect and Table 4's Emax as the additional maximal increment, follows the observed points of Figure 6B and is the form that reproduces the sibling %T > MBC curve of Figure 6A exactly, so the printed equation is treated as a misprint and the additive form is packaged with the Table 4 values unchanged. The black curve drawn in Figure 6B is somewhat flatter than the Table 4 values (about -3.3 at 0 h and -7.25 at 500 h, against -2.78 and -7.50 from Table 4); the table is followed. Parameters from Li 2025 Table 4, AUC0-72h/MBC row: e0 = -2.78 log10 CFU/mL, emax = -5.72 log10 CFU/mL, EC50 = 147.08 h, Hill N = 1.26 (R^2 = 0.90); the paper ranks this index below %T > MBC (R^2 0.99). The index is supplied as the covariate AUCMBC_CEFQ, one value per regimen. The observation log_cfu is the log10 count at the nadir, log10_cfu0 + E, constant in time; values at or below 0 mean eradication (below 1 CFU/mL). No variability or residual error magnitude was reported, so no eta parameters are present and addSd is FIXED at 0. Sibling models from the same paper: Li_2025_cefquinome_invitro_pk, Li_2025_cefquinome_killrate and Li_2025_cefquinome_tmbc."
  reference <- paste(
    "Li C, Wang J, Guo F, Zhang F, Chen B, Wang Z, Cao D, Yu Z. (2025).",
    "Pharmacokinetic and pharmacodynamic integration and resistance analysis",
    "of cefquinome against Streptococcus uberis in vitro dynamic model.",
    "Frontiers in Microbiology 16:1533892. doi:10.3389/fmicb.2025.1533892.",
    "PMCID: PMC12325258.",
    "Model equation: Materials and methods, 'Pharmacokinetic-pharmacodynamic",
    "integration' (printed form misprinted; see description). Parameter",
    "estimates: Table 4, AUC0-72h/MBC row. Fitted curve: Figure 6B. Dynamic",
    "time-kill data: Figure 4.",
    sep = " "
  )
  vignette <- "Li_2025_cefquinome"
  units <- list(
    time = "h",
    dosing = "none (exposure enters as the AUCMBC_CEFQ covariate, in h)",
    concentration = "log10 CFU/mL (observation: count at the nadir of the dynamic time-kill curve)"
  )

  depends <- c("AUCMBC_CEFQ")

  covariateData <- list(
    AUCMBC_CEFQ = list(
      description = "Area under the cefquinome concentration-time curve in the central-chamber medium of the in vitro dynamic model over 0-72 h, divided by the MBC against S. uberis S0 (AUC0-72h/MBC)",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = "One value per regimen. MBC = 0.125 ug/mL (Li 2025 Results, 'MIC, MBC, and MPC'). Li 2025 computed the index from the measured HPLC concentration curves of Figure 5 and prints only the ratio (Figure 6B, about 42-292 h across the seven regimens with a PK curve), never the raw AUC0-72h, so it is carried as an already-formed ratio. Set to 0 for drug-free records.",
      source_name = "AUC0-72h/MBC (Li 2025 Table 4 'AUC0-72h/MBC (h)' and Figure 6B)"
    )
  )

  population <- list(
    species = "in vitro (dynamic PK/PD apparatus; Streptococcus uberis S0 culture)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Streptococcus uberis S0, isolated from the milk of a dairy cow with clinical mastitis; cefquinome MIC 0.0156 ug/mL, MBC 0.125 ug/mL, MPC 0.02 ug/mL",
    system = "In vitro dynamic model (central chamber of 800 mL medium holding a 20 mL semipermeable cellulose-membrane internal compartment, peristaltic pump at 0.7 mL/min) simulating mono-exponential cefquinome decline; see Li_2025_cefquinome_invitro_pk",
    starting_inoculum = "15 mL of 10^6-10^7 CFU/mL S. uberis in the internal compartment at time 0 (about 6.3-7.0 log10 CFU/mL at time 0 in Figure 4)",
    dose_range = "Five single doses (0.28, 0.5, 1, 1.13 and 1.5 mg/L) and two multiple-dose regimens at 24 h intervals (0.5 mg/L x 2, 0.25 mg/L x 4); the 0.09 mg/L x 3 regimen was below the HPLC limit of quantification and has no AUC",
    sampling = "100 uL from the internal compartment at 0, 2, 4, 6, 8, 10, 12, 24, 36, 48, 72, 96, 120 and 144 h; triplicate experiments",
    disease_state = "not applicable (in vitro)",
    regions = "China (Nanjing Agricultural University)",
    notes = "Figure 6B shows seven points (one per regimen with a PK curve), from about (42 h, -3.8) to (292 h, -6.8). The 1, 1.13 and 1.5 mg/L single doses eradicated the bacteria by 36 h without regrowth; all other regimens regrew to about 9 log10 CFU/mL by 96-144 h, which this index model does not describe."
  )

  ini({
    # Li 2025 Table 4, AUC0-72h/MBC row, in the additive form
    #   E = E0 + Emax * Ce^N / (EC50^N + Ce^N)
    # (see the description for why the printed Section 2.10 equation is
    # treated as a misprint). Both e0 and emax are negative log10
    # changes, so they stay on the natural scale.
    e0 <- -2.78
    label("Maximum reduction of the S. uberis count at zero AUC0-72h/MBC (log10 CFU/mL)") # Li 2025 Table 4, AUC0-72h/MBC row, E0 = -2.78
    emax <- -5.72
    label("Additional maximal reduction at saturating AUC0-72h/MBC; negative = more killing (log10 CFU/mL)") # Li 2025 Table 4, AUC0-72h/MBC row, Emax = -5.72
    lec50 <- log(147.08)
    label("Log AUC0-72h/MBC producing half the additional maximal effect EC50 (h)") # Li 2025 Table 4, AUC0-72h/MBC row, EC50 = 147.08
    lhill <- log(1.26)
    label("Log Hill coefficient N of the index-effect curve (unitless)") # Li 2025 Table 4, AUC0-72h/MBC row, Hill's slope = 1.26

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

    ce <- AUCMBC_CEFQ

    # Maximum change in log10 CFU/mL from the starting inoculum.
    eff_log10 <- e0 + emax * ce^hill / (ce^hill + ec50^hill)

    # log10 count at the nadir of the dynamic time-kill curve.
    log_cfu <- log10_cfu0 + eff_log10
    log_cfu ~ add(addSd)
  })
}
