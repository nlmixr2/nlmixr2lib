Huang_2018_tylosin_pkpd_infected <- function() {
  description <- paste0(
    "Preclinical (pig, Duroc x Large White x Landrace, Streptococcus suis-infected, ex vivo serum). ",
    "Ex vivo inhibitory sigmoid Emax PK/PD-integration model for the antibacterial effect ",
    "of tylosin against Streptococcus suis CVCC606 (serotype 2, serum MIC = 0.25 ug/mL) ",
    "incubated for 24 h in serum sampled from S. suis-infected pigs after a single 10 mg/kg ",
    "intramuscular dose (Huang 2018 Table 5, 'porcine streptococcosis' column). This is the ",
    "fit Huang 2018 used to derive its recommended 5.320-19.507 mg/kg every 24 h IM dosage ",
    "regimen (Table 6). Huang 2018 Methods ('PK and PD integration and modeling') ",
    "parameterises the 24 h log10 CFU/mL change E (positive = net growth, negative = net ",
    "kill) against the ex vivo PK/PD index Ce (AUC24h/MIC, in h). NOTE THE INVERTED TABLE 5 ",
    "LABELS: Table 5 places the drug-free control growth (+3.345 log10 CFU/mL, matching ",
    "Table 4 at time 0) in the 'E max' row and the maximal antibacterial reduction ",
    "(-3.620 log10 CFU/mL, matching Table 4 at 1.5 h) in the 'E0' row, with 'Emax-E0' = ",
    "6.965, EC50 = 12.233 h and Hill coefficient N = 1.849. This file maps those values ",
    "onto canonical roles without changing any number: e0 = +3.345 (effect at zero ",
    "exposure) and emax = -3.620 (maximal saturating effect), with ",
    "E = e0 - (e0 - emax) * Ce^hill / (Ce^hill + EC50^hill). Inverting this curve at ",
    "E = 0 and E = -3 returns 11.721 and 43.032 h against Table 5's independently printed ",
    "bacteriostatic and bactericidal targets of 11.736 and 43.032 h (within 0.13%). ",
    "Exposure enters as the already-formed ratio covariate AUCMIC_TYLO (h) rather than ",
    "absolute AUC divided by mic because Huang 2018 Table 4's ex vivo AUC24h/MIC column ",
    "numerically equals 24 * C(t) (omitting division by the 0.25 ug/mL MIC; see the vignette ",
    "Errata). The bacterial density bact (CFU/mL) is integrated as ",
    "d/dt(bact) = ln(10) * (eff_log10 / 24) * bact so log10(bact) changes by exactly ",
    "eff_log10 over 24 h. No between-animal variability or residual error SD was reported ",
    "for the sigmoid fit, so there are no etas and addSd is held at 0. Sibling models: ",
    "Huang_2018_tylosin_pkpd_healthy, Huang_2018_tylosin_pk_healthy and ",
    "Huang_2018_tylosin_pk_infected."
  )
  reference <- paste(
    "Huang L, Zhang H, Li M, Ahmad I, Wang Y, Yuan Z. (2018).",
    "Pharmacokinetic-pharmacodynamic modeling of tylosin against Streptococcus suis in pigs.",
    "BMC Veterinary Research 14:319.",
    "doi:10.1186/s12917-018-1645-3. PMID: 30355326. PMCID: PMC6201559.",
    "Model equation: Methods 'PK and PD integration and modeling'.",
    "Parameter estimates: Table 5, porcine streptococcosis column. Ex vivo data: Table 4 and Figure 4B.",
    sep = " "
  )
  vignette <- "Huang_2018_tylosin"
  units <- list(
    time = "h",
    dosing = "h (tylosin AUC24h/MIC index, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("AUCMIC_TYLO")
  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    bact = list(
      analyte = "Streptococcus suis CVCC606",
      units = "CFU/mL",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    AUCMIC_TYLO = list(
      description = "Tylosin PK/PD index: serum area under the concentration-time curve over 24 h divided by the MIC of Streptococcus suis CVCC606 (AUC24h/MIC)",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Huang 2018 Methods ('PK and PD integration and modeling') defines the sigmoid Emax ",
        "driver Ce as AUC24h/MIC (h), and Table 5 reports EC50 (12.233 h) and the ",
        "bacteriostatic (11.736 h) and bactericidal (43.032 h) targets in those ratio units. ",
        "The already-formed ratio covariate AUCMIC_TYLO is used rather than an absolute AUC ",
        "divided by a model mic parameter because, although Huang 2018 reports MIC = 0.25 ug/mL ",
        "in both MH broth and serum, the Table 4 ex vivo AUC24h/MIC values (peak 62.532 h at ",
        "1.5 h) numerically equal 24 * C(t) (with C(1.5 h) ~= 2.61 ug/mL in Figure 3) rather ",
        "than 24 * C(t) / 0.25 (~= 250 h). Carrying AUCMIC_TYLO directly reproduces Table 5's ",
        "parameters and target breakpoints without introducing a 4-fold discrepancy. Set to 0 ",
        "for drug-free control serum so the sigmoid term vanishes and the 24 h change equals e0. ",
        "See the vignette Errata section."
      ),
      source_name = "AUC24 h/MIC (Huang 2018 Table 4, Table 5, and Figure 4B)"
    )
  )

  population <- list(
    species = "pig (Duroc x Large White x Landrace, Streptococcus suis-infected; ex vivo serum)",
    n_subjects = 8L,
    n_studies = 1L,
    age_median = "6 weeks (acclimatized 1 week before experiment)",
    weight_range = "16 +/- 2 kg (mean +/- SD across all 16 study pigs)",
    sex = "male and female",
    organism = "Streptococcus suis CVCC606 (pig isolate, serotype 2; Chinese Veterinary Culture Collection); tylosin MIC 0.25 ug/mL, MBC 1 ug/mL in both Mueller-Hinton broth and pig serum, MPC 1 ug/mL",
    system = "Ex vivo time-kill assay in serum harvested from S. suis-infected pigs (n = 8) at 0, 0.17, 0.33, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 10 and 12 h after 10 mg/kg IM tylosin; 5 uL stationary-phase S. suis culture added to 0.5 mL serum (final inoculum 1 x 10^6 CFU/mL), incubated at 37 C with plate counts at 1, 2, 4, 8, 12 and 24 h (LOD 10 CFU/mL)",
    disease_state = "Experimental porcine streptococcosis (Group A): inoculated subcutaneously with 1 mL of 1.2 x 10^9 CFU/mL S. suis CVCC606; ex vivo S. suis CVCC606 challenge",
    dose_range = "10 mg/kg body weight tylosin IM single dose in the serum donors",
    regions = "China (Huazhong Agricultural University, Wuhan, Hubei)",
    notes = paste0(
      "Group-mean ex vivo AUC24h/MIC and 24 h change in log10 CFU/mL are tabulated in ",
      "Table 4 and fitted in WinNonlin 5.2 (Table 5, Figure 4B). Table 5 targets for ",
      "infected-pig serum: bacteriostatic (E = 0) 11.736 h, bactericidal (E = -3) 43.032 h, ",
      "yielding the Table 6 recommended IM doses of 5.320 and 19.507 mg/kg every 24 h. ",
      "The healthy-pig serum fit is packaged separately as Huang_2018_tylosin_pkpd_healthy."
    )
  )

  ini({
    # =================================================================
    # Huang 2018 Table 5 -- inhibitory sigmoid Emax PK/PD integration
    # column: porcine streptococcosis
    # =================================================================
    # Huang 2018 Methods ('PK and PD integration and modeling') prints:
    #   E = E0 - (Emax - E0) * Ce^N / (EC50^N + Ce^N)
    # In Table 5 the plateau labels are inverted relative to the text
    # equation: row 'E max' (+3.345) is the drug-free control 24 h
    # growth (matching Table 4 at time 0, AUC24h/MIC = 0, E = 3.345),
    # row 'E0' (-3.620) is the maximal saturating kill (matching Table 4
    # at 1.5 h, E = -3.620), and row 'Emax-E0' is 3.345 - (-3.620) = 6.965.
    # This file uses canonical roles without altering any numeric value:
    #   e0   <- Table 5 'E max' = +3.345 (effect at zero exposure)
    #   emax <- Table 5 'E0'    = -3.620 (maximal saturating effect)
    # Inverting E = e0 - (e0 - emax) * Ce^hill / (Ce^hill + ec50^hill)
    # at E = 0 and E = -3 returns 11.721 and 43.032 h against Table 5's
    # 11.736 and 43.032 h. e0 and emax are signed log10 changes and stay
    # on the natural scale; hill is kept bare (natural scale) because
    # WinNonlin estimates N directly without a log transform.
    e0 <- 3.345
    label("Change in S. suis count over 24 h in drug-free infected pig serum (log10 CFU/mL)") # Huang 2018 Table 5, porcine streptococcosis, row 'E max' = 3.345 (control growth at Ce = 0 in Table 4)
    emax <- -3.620
    label("Maximal change in S. suis count over 24 h in infected pig serum; negative = kill (log10 CFU/mL)") # Huang 2018 Table 5, porcine streptococcosis, row 'E0' = -3.620 (maximal kill at 1.5 h in Table 4)
    lec50 <- log(12.233)
    label("AUC24h/MIC producing 50% of the maximal antibacterial effect EC50 (h)") # Huang 2018 Table 5, porcine streptococcosis, row 'EC50' = 12.233
    hill <- 1.849
    label("Hill coefficient N describing steepness of the AUC24h/MIC-effect curve (unitless)") # Huang 2018 Table 5, porcine streptococcosis, row 'N' = 1.849; natural-scale WinNonlin estimate

    # =================================================================
    # Starting bacterial density (experimental design input)
    # =================================================================
    log10_cfu0 <- fixed(6)
    label("log10 starting S. suis density in the ex vivo serum incubation (log10 CFU/mL)") # Huang 2018 Methods 'Ex vivo antibacterial activity of tylosin': final inoculum of 1 x 10^6 cfu/mL

    # =================================================================
    # Residual error
    # =================================================================
    # Huang 2018 Table 5 reports no residual SD for the sigmoid fit.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported in Huang 2018 (log10 CFU/mL)") # Huang 2018 Table 5 reports point estimates only, no residual SD
  })

  model({
    ec50 <- exp(lec50)

    ce <- AUCMIC_TYLO

    # Huang 2018 inhibitory sigmoid Emax equation in canonical roles:
    # signed change in log10(CFU/mL) over 24 h (e0 at Ce = 0, emax at saturation).
    eff_log10 <- e0 - (e0 - emax) * ce^hill / (ce^hill + ec50^hill)

    # Spread the 24 h change uniformly across the incubation window so
    # log10(bact) moves by exactly eff_log10 over 24 h:
    #   d(log10 N)/dt = eff_log10 / 24  =>  d(N)/dt = ln(10) * (eff_log10 / 24) * N
    d/dt(bact) <- log(10) * (eff_log10 / 24) * bact
    bact(0) <- 10^log10_cfu0

    # log10 CFU/mL observation with a 1-CFU/mL floor so log10 stays finite
    log_cfu <- log10(bact + 1)
    log_cfu ~ add(addSd)
  })
}
