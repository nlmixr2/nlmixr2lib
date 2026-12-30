McClean_2026_btz043_mbla <- function() {
  description <- "Bilinear (stepwise-linear) mixed-effects model for the decline in sputum Mycobacterium tuberculosis 16S rRNA load measured by the Tuberculosis Molecular Bacterial Load Assay (TB-MBLA, log10 copies per PCR reaction) during 14 days of BTZ-043 monotherapy in adults with drug-susceptible pulmonary tuberculosis. Two phases of linear decline separated by a node fixed at 2 days; between-subject variability on the baseline and on the second-phase slope, additive residual error on the log10 scale. No exposure-response relationship was identified for TB-MBLA (dOFV 0 for BTZ-043total AUC(0-24)), so neither slope depends on drug exposure. This is a $PRED regression on time since the start of treatment with no differential equations and no dosing events."
  reference <- paste(
    "McClean MCW, Koele SE, Dreisbach J, Mirold-Mei S, Njeleka F, Mapamba D,",
    "Mtafya B, Phillips PPJ, De Jager VR, Dawson R, Narunsky K, Diacon AH,",
    "Svensson EM, Heinrich N, Casale FP, Hoelscher M. Modeling Treatment",
    "Response in Tuberculosis Early Bactericidal Activity Trials. CPT",
    "Pharmacometrics Syst Pharmacol. 2026;15(8):e70311.",
    "doi:10.1002/psp4.70311.",
    "Parameter values from Supporting Information Table S4 ('PK-PD model",
    "parameters for TB-MBLA'). The modelling framework is that of Koele 2025",
    "(modellib('Koele_2025_btz043_bacterialload')).",
    sep = " "
  )
  vignette <- "McClean_2026_btz043"
  units <- list(time = "day", dosing = "mg", concentration = "log10 copies/reaction")

  # No d/dt() states: log_mbla is an algebraic prediction. TB-MBLA is a new
  # modelled endpoint in this library, so the output is declared paper-specific
  # rather than registered as a canonical (as Koele 2025 did for log_ttp).
  paper_specific_compartments <- c("log_mbla")
  paper_specific_parameters <- c(
    "lslope1_mbla",
    "lslope2_mbla"
  )

  population <- list(
    species = "human",
    n_subjects = 78L,
    n_studies = 1L,
    disease_state = "Adults with drug-susceptible pulmonary tuberculosis enrolled in the PanACEA BTZ-043-02 Phase 1b/2a early bactericidal activity trial (NCT04044001).",
    dose_range = "Oral BTZ-043 250-1750 mg once daily for 14 days (Phase 1b ascending doses up to 1750 mg; Phase 2a randomised 3:3:3:2 to 250, 500 or 1000 mg BTZ-043 or HRZE standard of care).",
    sampling = "Overnight sputum at screening and Days 0, 2, 3, 4, 6, 8, 11 and 14; frozen RNA-stabilised aliquots assayed with the LifeArc TB-MBLA PCR (lower limit of detection 128 copies/reaction).",
    regions = "South Africa (TASK, Cape Town; University of Cape Town Lung Institute)",
    notes = "McClean 2026 Methods: 24 Phase 1b and 54 Phase 2a participants (78 in total) contributed TB-MBLA data; there was no TB-MBLA contamination and no value below the limit of detection. The exposure-response analysis covers the BTZ-043-treated participants (the HRZE control arm has no BTZ-043 exposure); McClean 2026 does not restate that count, which was 68 in the original analysis (Koele 2025). Age, HIV status and study site were tested in a stepwise covariate search and none was retained. Demographics are reported in the trial publication (Heinrich 2025, Lancet Microbe) and in Koele 2025 Table 1, not in McClean 2026."
  )

  ini({
    # -----------------------------------------------------------------------
    # McClean 2026 Supporting Information Table S4, 'PK-PD model parameters
    # for TB-MBLA'. Both slopes are POSITIVE numbers: TB-MBLA falls by
    # slope * t, as for log10 cfu in Koele 2025.
    # -----------------------------------------------------------------------
    le0_mbla     <- log(7.14)     ; label("Baseline sputum TB-MBLA bacterial load per PCR reaction (log10 copies)")   # Table S4 'Baseline bacterial load [log10 TB-MBLA c/rxn] 7.14 (2%)'
    lslope1_mbla <- log(0.224)    ; label("First-phase (Days 0-2) rate of TB-MBLA decline per PCR reaction (log10 copies/day)") # Table S4 'Slope 1 [log10 TB-MBLA c/rxn * day-1] 0.224 (14%)'
    lslope2_mbla <- log(0.0703)   ; label("Second-phase (after Day 2) rate of TB-MBLA decline per PCR reaction (log10 copies/day)") # Table S4 'Slope 2 [log10 TB-MBLA c/rxn * day-1] 0.0703 (15%)'
    lnode_time   <- fixed(log(2)) ; label("Node: time after the start of treatment at which the slope changes (day)") # Table S4 'Node [days] 2(FIX)'; Results: 'We estimated the node at 2 days'

    # Between-subject variability, log-normal (Methods: 'Interindividual
    # variability (IIV) was assumed to be log-normally distributed for the
    # TB-MBLA data'). Table S4 reports CV%; the variances are
    # omega^2 = log(1 + CV^2), the convention of Koele 2025 and the one the
    # Figure 4 VPC bands support (see the vignette).
    etale0_mbla     ~ 0.011384    # Table S4 'Baseline bacterial load' IIV 10.7 CV% (13% RSE): log(1 + 0.107^2)
    etalslope2_mbla ~ 0.53884     # Table S4 'Slope 2' IIV 84.5 CV% (14% RSE): log(1 + 0.845^2)

    # Residual error, additive on the log10 scale (Methods: 'The residual
    # error model was additive on the log scale'), read as a standard
    # deviation. Table S4 also prints 'Additive error replicates
    # [log10 TB-MBLA c/rxn -1] 0.00664 (42%)', a replicate-level term whose
    # coding is not published; see the vignette Errata.
    addSd_log_mbla <- 0.245 ; label("Additive residual error on TB-MBLA per PCR reaction (log10 copies)") # Table S4 'Additive error [log10 TB-MBLA c/rxn -1] 0.245 (23%)'
  })

  model({
    # 1. Baseline at the start of treatment (log-normal between-subject
    #    variability).
    base_mbla <- exp(le0_mbla + etale0_mbla)

    # 2. Slopes. Neither depends on BTZ-043 exposure: McClean 2026 Results
    #    'We identified no significant exposure response of the BTZ-043total
    #    AUC0-24 on either of the slopes, or over the entire 14-day treatment
    #    duration'. No IIV on the first slope (Table S4).
    slope1_mbla <- exp(lslope1_mbla)
    slope2_mbla <- exp(lslope2_mbla + etalslope2_mbla)

    # 3. Bilinear time split about the node, written branch-free and
    #    continuous at the node. time is days since the start of treatment.
    nodetime <- exp(lnode_time)
    tafter <- (time > nodetime) * (time - nodetime)
    tbefore <- time - tafter

    log_mbla <- base_mbla - slope1_mbla * tbefore - slope2_mbla * tafter
    log_mbla ~ add(addSd_log_mbla)
  })
}
