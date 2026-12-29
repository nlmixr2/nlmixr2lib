Lee_2020_cefquinome_pkpd_index <- function() {
  description <- paste0(
    "Ex vivo (foal serum). Inhibitory sigmoid Emax PK/PD-integration model for the antibacterial ",
    "effect of cefquinome against Streptococcus equi subsp. equi (ATCC 39506) in serum drawn ",
    "from Thoroughbred foals after a single 1 mg/kg intramuscular dose (Lee 2020). Lee 2020 ",
    "fitted the 24 h signed change in log10(CFU/mL) against the ex vivo PK/PD index ",
    "Ce = AUC24h/MIC (h) in Phoenix WinNonlin 8.1 using the Aliabadi and Lees inhibitory ",
    "sigmoid Emax form. NOTE THE INVERTED NAMING AND EQUATION TYPO: Lee 2020 text defines its ",
    "'Emax' as the 24 h bacterial growth in DRUG-FREE serum (+4.39 log10 CFU/mL) and its 'E0' ",
    "as the 24 h reduction at the detection limit (-6.3 log10 CFU/mL), explicitly tabulating ",
    "'Emax - E0 = 10.69 log10 CFU/mL' in Table 6, while printing Eq. 2 with 'E0 - Emax*...' ",
    "instead of 'Emax - (Emax - E0)*...'. This file maps Lee 2020's drug-free growth (+4.39) ",
    "onto canonical `e0` (effect at zero exposure) and its maximal kill (-6.3) onto canonical ",
    "`emax` (maximal drug effect), and implements E = e0 - (e0 - emax) * Ce^N / (EC50^N + Ce^N), ",
    "preserving every Table 6 value unaltered: e0 = 4.39, emax = -6.3 log10 CFU/mL, ",
    "EC50 = 119.31 h (Table 6 misprints the unit as log cfu/mL), and Hill slope N = 5.02. ",
    "Back-solving E = 0, -3 and -4 returns AUC24h/MIC = 111.03, 140.10 and 154.40 h against ",
    "Table 6's printed 113.11, 143.14 and 159.16 h (within 1.8-3.0%). Exposure enters as the ",
    "per-24-h serum AUC covariate AUC_CEFQ (h*ug/mL) divided by the fixed isolate broth MIC of ",
    "0.016 ug/mL (unlike Gao 2025, Lee 2020 does NOT divide AUC24h/MIC by 24 h). Bacterial ",
    "density `bacteria` (CFU/mL, starting at 2 x 10^6 CFU/mL, log10_cfu0 = 6.30103) is ",
    "integrated as d/dt(bacteria) = ln(10) * (E / 24) * bacteria so log10(bacteria) changes ",
    "by exactly E across each 24 h incubation window. Companion PK models: ",
    "modellib('Lee_2020_cefquinome_foal_iv') and modellib('Lee_2020_cefquinome_foal_im'). ",
    "No between-subject variability or residual error magnitude was reported, so there are no ",
    "eta parameters and addSd is held at 0 for typical-value simulation."
  )
  reference <- paste(
    "Lee DH, Birhanu BT, Lee EB, Lee SJ, Boby N, Park YS, Park SC. (2020).",
    "Pharmacokinetic and pharmacodynamic integration for optimal dosage of cefquinome",
    "against Streptococcus equi subsp. equi in foals.",
    "Veterinary Research 51:131.",
    "doi:10.1186/s13567-020-00853-2.",
    sep = " "
  )
  vignette <- "Lee_2020_cefquinome"
  units <- list(
    time = "h",
    dosing = "h*ug/mL (cefquinome serum AUC24h per 24 h interval, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("AUC_CEFQ")

  compartmentData <- list(
    bacteria = list(
      analyte = "Streptococcus equi subsp. equi ATCC 39506",
      units = "CFU/mL",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    AUC_CEFQ = list(
      description = "Cefquinome area under the serum concentration-time curve over the 24 h interval (AUC24h)",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Numerator of the PK/PD index Ce = AUC24h/MIC (h) that drives the inhibitory sigmoid ",
        "Emax model (Lee 2020 Methods 'PD analysis and PK/PD integration', Tables 5-6). For an ",
        "ex vivo serum sample collected at time t after IM dosing and incubated at constant ",
        "concentration C(t) for 24 h, AUC_CEFQ = C(t) * 24 h (e.g., at 12 h C ~= 0.118 ug/mL ",
        "gives AUC_CEFQ = 2.84 h*ug/mL and Ce = 2.84 / 0.016 = 177.5 h, matching Table 5). ",
        "Unlike Gao 2025 (which divides AUC24h/MIC by 24 h to make a dimensionless index), Lee ",
        "2020 keeps AUC24h/MIC in hours, so model() forms ce <- AUC_CEFQ / mic without dividing ",
        "by 24. Set AUC_CEFQ = 0 for drug-free control incubations so the sigmoid term vanishes ",
        "and the 24 h change equals e0. The companion model Lee_2020_cefquinome_foal_im can ",
        "generate C(t) * 24 or in vivo AUC0-24h for any IM dosing regimen."
      ),
      source_name = "AUC24h (numerator of ex vivo AUC24h/MIC in Lee 2020 Tables 5-6 and Methods)"
    )
  )

  population <- list(
    species = "ex vivo (serum from horse, Thoroughbred foal) challenged with Streptococcus equi subsp. equi",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "6 months to 1 year (serum donors)",
    weight_range = "186 +/- 23.5 kg (serum donors, mean +/- SD)",
    organism = "Streptococcus equi subsp. equi ATCC 39506 (KCCM); CLSI broth microdilution cefquinome MIC = 0.016 ug/mL (E. coli ATCC 25922 quality-control MIC = 0.032 ug/mL)",
    system = "Ex vivo time-kill. Serum drawn prior to (0 h) and at 0.5, 1, 2, 4, 8, 12 and 24 h after a single 1 mg/kg IM cefquinome dose in six Thoroughbred foals; 1 mL serum inoculated with 10 uL stationary-phase S. equi culture to ~2 x 10^6 CFU/mL and incubated at 37 C; 50 uL aliquots sampled at 1, 2, 4, 8, 12 and 24 h for tenfold serial dilution on tryptic soy blood agar (detection limit 20 CFU/mL)",
    disease_state = "Not applicable (ex vivo challenge of serum from healthy foals); starting inoculum ~2 x 10^6 CFU/mL",
    dose_range = "Single 1 mg/kg IM dose of cefquinome sulphate (Cefa4 inj) in the serum donors",
    protein_binding = "3.91 +/- 0.95% in horse serum across 0.15625-20 ug/mL (Additional file 1)",
    regions = "Republic of Korea (Kyungpook National University, Daegu; Korea National College of Agriculture and Fisheries, Jeonju)",
    notes = "Ethics approval Gyeongbuk IACUC-81. Lee 2020 Table 6 reports inhibitory sigmoid Emax estimates from Phoenix WinNonlin 8.1: Emax (drug-free 24 h change) = 4.39 log10 CFU/mL, E0 (maximal kill) = -6.3 log10 CFU/mL, Emax - E0 = 10.69 log10 CFU/mL, EC50 = 119.31 h (misprinted with unit log cfu/mL in Table 6), Hill slope N = 5.02; published AUC24h/MIC targets are 113.11 h (bacteriostatic, E = 0), 143.14 h (bactericidal, E = -3) and 159.16 h (bacterial elimination, E = -4)."
  )

  ini({
    # =================================================================
    # Inhibitory sigmoid Emax PK/PD integration -- Lee 2020 Table 6
    # =================================================================
    # Lee 2020 cites the Aliabadi and Lees inhibitory sigmoid Emax form:
    #   E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N)
    # where Lee 2020 defines 'Emax' as the 24 h log10 CFU/mL change in
    # drug-free serum (+4.39) and 'E0' as the 24 h change at maximal
    # kill (-6.3), with Table 6 explicitly tabulating Emax - E0 = 10.69.
    # (Printed Eq. 2 writes 'E0 - Emax*...' by typographical omission.)
    #
    # Mapped to canonical parameter roles without altering any value:
    #   e0   <- Lee 2020 'Emax' = +4.39  (effect at zero exposure)
    #   emax <- Lee 2020 'E0'   = -6.3   (maximal drug effect)
    # Both are signed log10 changes and stay on the natural scale.
    # Hill coefficient N is kept on the natural scale per library
    # convention when log-estimation is not stated.
    e0 <- 4.39
    label("Change in S. equi count over 24 h in drug-free serum (log10 CFU/mL)")  # Lee 2020 Table 6, 'Emax' = 4.39 log cfu/mL (Methods defines it as drug-free 24 h change)
    emax <- -6.3
    label("Maximal change in S. equi count over 24 h; negative = reduction (log10 CFU/mL)")  # Lee 2020 Table 6, 'E0' = -6.3 log cfu/mL (Methods defines it as maximal kill at 20 cfu/mL LOD)
    lec50 <- log(119.31)
    label("AUC24h/MIC producing 50% of the maximal antibacterial effect EC50 (h)")  # Lee 2020 Table 6, EC50 = 119.31 (Table 6 misprints unit as log cfu/mL; Ce is AUC24h/MIC in h)
    hill <- 5.02
    label("Hill coefficient N defining the steepness of the fitted curve (unitless)")  # Lee 2020 Table 6, 'Slope (N)' = 5.02

    # =================================================================
    # Minimum inhibitory concentration of the challenge strain
    # =================================================================
    # Measured property of S. equi ATCC 39506 (CLSI broth microdilution),
    # not an estimated model parameter. Change to evaluate another isolate.
    mic <- fixed(0.016)
    label("Cefquinome MIC against S. equi ATCC 39506 in broth (ug/mL)")  # Lee 2020 Results 'Pharmacodynamics': MIC = 0.016 ug/mL for S. equi ATCC 39506

    # =================================================================
    # Starting bacterial density in the ex vivo incubation
    # =================================================================
    # Experimental design input: ~2 x 10^6 CFU/mL (log10(2e6) = 6.30103),
    # consistent with Figure 3 (y = 6.3 at t = 0 h) and Table 5/6 (E0 = -6.3).
    log10_cfu0 <- fixed(6.30103)
    label("Starting S. equi density in the ex vivo serum incubation, log10(2e6) (log10 CFU/mL)")  # Lee 2020 Methods 'Ex vivo bacterial killing curves': approximately 2 x 10^6 cfu/mL; Figure 3 starts at 6.3 log cfu/mL

    # =================================================================
    # Residual error
    # =================================================================
    # Lee 2020 reports only Table 6 point estimates and no residual SD;
    # held at zero for deterministic typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported in Lee 2020 (log10 CFU/mL)")  # Lee 2020 Table 6 reports no residual error SD
  })

  model({
    ec50 <- exp(lec50)

    # PK/PD index: serum AUC over the 24 h window divided by MIC (h).
    # Floor at zero so the non-integer Hill power cannot produce NaN.
    ce <- max(AUC_CEFQ, 0) / mic

    # Inhibitory sigmoid Emax equation (Aliabadi and Lees form, Lee 2020
    # Table 6). eff_log10 is the signed change in log10(CFU/mL) over a
    # 24 h incubation window: e0 at Ce = 0, approaching emax at high Ce.
    eff_log10 <- e0 - (e0 - emax) * ce^hill / (ec50^hill + ce^hill)

    # Spread the 24 h change uniformly across the 24 h window so
    # log10(bacteria) changes by exactly eff_log10 at t = 24 h:
    #   d(log10 N)/dt = eff_log10 / 24
    #   => d(N)/dt    = ln(10) * (eff_log10 / 24) * N
    d/dt(bacteria) <- log(10) * (eff_log10 / 24) * bacteria
    bacteria(0) <- 10^log10_cfu0

    # log10 CFU/mL observation with a 1-CFU/mL floor so log10 remains
    # finite if bacteria is driven below 1 CFU/mL.
    log_cfu <- log10(bacteria + 1)
    log_cfu ~ add(addSd)
  })
}
