Sun_2020_ceftiofur_pkpd <- function() {
  description <- paste0(
    "Veterinary (pig). Ex vivo inhibitory sigmoid Emax PK/PD-integration model for the ",
    "antibacterial effect of ceftiofur (measured as its active metabolite desfuroylceftiofur, DFC) ",
    "against Actinobacillus pleuropneumoniae serotype 1 strain BW39 incubated for 24 h in pig ",
    "serum containing concentrations matched to plasma sampled from healthy piglets after a ",
    "single 5 mg/kg intramuscular dose of 5% ceftiofur hydrochloride (Sun 2020, Table 3 and ",
    "Methods Equation 1). Sun 2020 parameterises the signed 24 h change in log10 CFU/mL as ",
    "E = Emax - (Emax - E0) * C^N / (C^N + EC50^N), where C is the PK/PD index AUC24h/MIC (h), ",
    "the paper's 'Emax' (+3.68 log10 CFU/mL) is the drug-free control growth over 24 h, and its ",
    "'E0' (-6.88 log10 CFU/mL) is the maximal drug-saturated kill (Emax - E0 = 10.56 log10 CFU/mL; ",
    "EC50 = 21.97 h; Hill coefficient N = 1.78). This file uses canonical parameter roles: ",
    "e0 = +3.68 (zero-exposure control growth) and emax = -6.88 (maximal drug effect), giving the ",
    "exact same curve E = e0 - (e0 - emax) * C^hill / (C^hill + ec50^hill). The index C is formed ",
    "inside model() as AUC_CEFTIOFUR / mic using the strain BW39 ex vivo serum MIC of 1 ug/mL ",
    "(in vitro broth MIC 0.5 ug/mL; ex vivo MIC 1 ug/mL reproduces the paper's Cmax/MIC = 22.33, ",
    "AUC24h/MIC = 358.84 h, and the Figure 3/Figure 4 ex vivo concentration-effect relationship). ",
    "The bacterial density bact (CFU/mL, starting at 10^6 CFU/mL) is integrated as ",
    "d/dt(bact) = ln(10) * (effect / 24) * bact so log10(bact) changes by exactly effect over ",
    "each 24 h incubation window. Exposure enters via the covariate AUC_CEFTIOFUR (which can be ",
    "generated from the companion two-compartment PK model Sun_2020_ceftiofur_pk). Neither ",
    "between-animal variability nor a residual-error SD was reported (Discussion gives r^2 = 0.9967 ",
    "only), so there are no eta parameters and addSd is held at 0 for typical-value simulation."
  )
  reference <- paste(
    "Sun D, Mi K, Hao H, Xie S, Chen D, Huang L. (2020).",
    "Optimal regimens based on PK/PD cutoff evaluation of ceftiofur against",
    "Actinobacillus pleuropneumoniae in swine.",
    "BMC Veterinary Research 16:366.",
    "doi:10.1186/s12917-020-02589-9. PMID: 32993661. PMCID: PMC7526406.",
    "Inhibitory sigmoid Emax equation from Methods; parameter estimates from Table 3;",
    "ex vivo MIC from Results; ex vivo time-killing curves from Figure 3.",
    sep = " "
  )
  vignette <- "Sun_2020_ceftiofur"
  units <- list(
    time = "h",
    dosing = "h*ug/mL (ceftiofur AUC over a 24 h window, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("AUC_CEFTIOFUR")
  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    bact = list(
      analyte = "Actinobacillus pleuropneumoniae strain BW39",
      units = "CFU/mL",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    AUC_CEFTIOFUR = list(
      description = "Ceftiofur (as desfuroylceftiofur) area under the concentration-time curve over the 24 h exposure window (AUC24h); in the ex vivo assay this equals the static sample concentration times 24 h",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Numerator of the PK/PD index C = AUC24h/MIC (h) in Sun 2020 Methods Equation 1 and ",
        "Table 3. In the ex vivo time-kill experiment, each serum sample holds a static ceftiofur ",
        "concentration C_sample matching plasma collected at 0-96 h after a 5 mg/kg IM dose ",
        "(Figure 4), so AUC24h = 24 * C_sample (h*ug/mL). Set to 0 for drug-free control serum ",
        "so the sigmoid term vanishes and the predicted 24 h change equals e0 (+3.68 log10 CFU/mL). ",
        "Can also be supplied from a 24 h integration of Sun_2020_ceftiofur_pk."
      ),
      source_name = "AUC24h (numerator of AUC24h/MIC in Sun 2020 Methods Equation 1 and Table 3)"
    )
  )

  population <- list(
    species = "pig (crossbred piglet, Duroc x Landrace x Yorkshire; ex vivo serum)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "6 weeks old at purchase, acclimatised for 1 week before experiment",
    weight_range = "15 +/- 2 kg (mean +/- SD)",
    sex_female_pct = 0,
    disease_state = "Healthy piglets (plasma/serum profile donors); ex vivo serum challenge with Actinobacillus pleuropneumoniae",
    dose_range = "Single 5 mg/kg body weight intramuscular neck injection of 5% ceftiofur hydrochloride (Pfizer Animal Health, Canada)",
    organism = paste0(
      "Actinobacillus pleuropneumoniae serotype 1 strain BW39, selected from 135 Chinese swine ",
      "isolates (MIC range 0.0075-4 ug/mL, MIC50 0.015 ug/mL, MIC90 0.5 ug/mL, ECOFF 0.125 ug/mL) ",
      "because its in vitro broth MIC (0.5 ug/mL) matched the MIC90; ex vivo serum MIC 1 ug/mL, ",
      "MBC 1 ug/mL (Abstract) / 2 ug/mL (Results), MPC 1.6 ug/mL, MSW 1-1.6 ug/mL"
    ),
    system = paste0(
      "Ex vivo time-killing assay: 5 mL mid-log-phase A. pleuropneumoniae BW39 (starting inoculum ",
      "10^6 CFU/mL) co-incubated with 5 mL sterilised blank pig serum spiked to the plasma ceftiofur ",
      "concentrations measured at 0, 0.33, 0.66, 1, 1.5, 2, 3, 5, 8, 12, 24, 36, 48, 72 and 96 h ",
      "after 5 mg/kg IM dosing (37 C, 5% CO2, triplicate); viable counts on TSA + 5% newborn calf ",
      "serum + 1% NAD at 0, 2, 4, 6, 8, 12 and 24 h (LOD 10 CFU/mL)"
    ),
    regions = "China (Huazhong Agricultural University, Wuhan, Hubei)",
    notes = paste0(
      "IACUC approval HZAUSW-2016-007. Sigmoid Emax fit had r^2 = 0.9967 (Discussion). Table 3 ",
      "additionally lists target AUC24h/MIC values of 45.73, 63.83 and 69.04 h for bacteriostatic ",
      "(E = 0), bactericidal (E = -3) and elimination (E = -4) endpoints; note that inverting Eq 1 ",
      "directly with the printed Table 3 parameters (e0 = 3.68, emax = -6.88, EC50 = 21.97 h, ",
      "N = 1.78) yields 15.46, 29.81 and 38.12 h (see vignette Assumptions and deviations). The ",
      "companion two-compartment PK model is packaged separately as Sun_2020_ceftiofur_pk."
    )
  )

  ini({
    # =================================================================
    # Sun 2020 Table 3 -- inhibitory sigmoid Emax PK/PD-integration model
    # =================================================================
    # Sun 2020 Methods Equation 1:
    #   E = Emax - (Emax - E0) * C^N / (C^N + EC50^N)
    # where E is the signed 24 h change in log10 CFU/mL, C is AUC24h/MIC
    # (h), the paper's 'Emax' (+3.68) is the zero-exposure control growth,
    # and its 'E0' (-6.88) is the maximal drug-saturated kill. Canonical
    # roles are used here (e0 = zero-exposure growth, emax = maximal kill);
    # both stay on the natural scale because E is signed.
    e0 <- 3.68
    label("Change in A. pleuropneumoniae count over 24 h in drug-free serum (log10 CFU/mL)") # Sun 2020 Table 3, 'Emax' = 3.68 Log10 CFU/ml (Eq 1 zero-exposure asymptote)

    emax <- -6.88
    label("Maximal change in A. pleuropneumoniae count over 24 h; negative = kill (log10 CFU/mL)") # Sun 2020 Table 3, 'E0' = -6.88 Log10 CFU/ml (Eq 1 saturating-exposure asymptote)

    lec50 <- log(21.97)
    label("Ex vivo AUC24h/MIC producing half the maximal effect EC50 (h)") # Sun 2020 Table 3, EC50 = 21.97 h

    hill <- 1.78
    label("Hill coefficient N defining steepness of the AUC24h/MIC effect curve (unitless)") # Sun 2020 Table 3, N = 1.78 (natural-scale WinNonlin estimate)

    # =================================================================
    # Minimum inhibitory concentration (measured strain property)
    # =================================================================
    mic <- fixed(1)
    label("Ceftiofur ex vivo MIC against A. pleuropneumoniae BW39 in pig serum (ug/mL)") # Sun 2020 Results 'MICs, MBCs, MPC and PAE': ex vivo MIC = 1 ug/mL (in vitro broth MIC = 0.5 ug/mL)

    # =================================================================
    # Starting bacterial density (experimental design input)
    # =================================================================
    log10_cfu0 <- fixed(6)
    label("Starting A. pleuropneumoniae density in ex vivo serum incubation (log10 CFU/mL)") # Sun 2020 Methods 'Bacterial growth and time-killing curve': starting inoculum of 10^6 CFU/mL

    # =================================================================
    # Residual error -- not reported
    # =================================================================
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported in Sun 2020 (log10 CFU/mL)") # Sun 2020 Discussion reports r^2 = 0.9967 only, no residual SD
  })

  model({
    ec50 <- exp(lec50)

    # PK/PD index AUC24h/MIC (h)
    aucmic <- max(AUC_CEFTIOFUR, 0) / mic

    # Sun 2020 Methods Equation 1 (inhibitory sigmoid Emax) in canonical roles:
    # signed change in log10 CFU/mL accrued over a 24 h incubation window.
    effect <- e0 - (e0 - emax) * aucmic^hill / (aucmic^hill + ec50^hill)

    # Spread the 24 h change uniformly across the incubation window so
    # log10(bact) moves by exactly `effect` over 24 h:
    #   d(log10 N)/dt = effect / 24  =>  dN/dt = ln(10) * (effect / 24) * N
    d/dt(bact) <- log(10) * (effect / 24) * bact
    bact(0) <- 10^log10_cfu0

    # log10 CFU/mL observation with a 1-CFU/mL floor so log10 remains finite
    # when bacterial density is driven below 1 CFU/mL.
    log_cfu <- log10(bact + 1)
    log_cfu ~ add(addSd)
  })
}
