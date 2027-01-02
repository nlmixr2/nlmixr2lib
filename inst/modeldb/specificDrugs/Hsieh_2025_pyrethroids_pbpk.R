Hsieh_2025_pyrethroids_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, multi-route, life-stage, 7-isomer pyrethroid mixture plus",
    "5 shared urinary metabolites; recoded from GNU MCSim gPYR_pbk.model). Refined",
    "human generic physiologically based kinetic (PBK) model of Hsieh and Kwok (2025)",
    "combining the life-stage structure of Mallick et al. (2020) with the multi-route",
    "and urinary-metabolite extensions of Quindroit et al. (2019) and Beaudouin et al.",
    "(2010). Simultaneously tracks seven parent pyrethroid stereoisomers (deltamethrin,",
    "cis- and trans-cyfluthrin, cis- and trans-cypermethrin, cis- and trans-permethrin)",
    "across four exposure routes (oral bolus into gut lumen with lymphatic bypass and",
    "faecal loss, IV bolus into plasma, dermal contact via stratum corneum and viable",
    "epidermis, and inhalation/exhalation via alveolar ventilation) and feeds hepatic",
    "and GI metabolism into five shared urinary biomarker pools (3PBA, FPBA, DBCA,",
    "cis-DCCA, trans-DCCA). Fat, brain and slowly-perfused tissues are diffusion-limited",
    "(vascular plasma plus tissue sub-compartments scaled to tissue volume^0.75); GI,",
    "liver, rapidly-perfused tissue and viable epidermis are flow-limited. Default",
    "physiology is a 70 kg adult; 1-year-old (10.14 kg) and 6-year-old (21.6 kg)",
    "pediatric life stages used in the paper's MOIE risk assessment are simulated by",
    "overriding WT and age-specific volume/flow/respiratory fractions. Deterministic",
    "typical-value model (no IIV, no residual error); Table A4 truncated-normal",
    "parameter uncertainty for Monte Carlo risk assessment is applied externally.",
    "Parent plasma and brain concentrations are in mg/L (= ug/mL); urinary metabolite",
    "concentrations are in ug/L (= ng/mL) and urinary excretion rates in ug/h.",
    sep = " "
  )
  reference <- paste(
    "Hsieh N-H, Kwok ESC. (2025). Biomonitoring-Based Risk Assessment of Pyrethroid",
    "Exposure in the U.S. Population: Application of High-Throughput and Physiologically",
    "Based Kinetic Models. Toxics 13(3):216. doi:10.3390/toxics13030216.",
    "PMID 40137543. PMCID PMC11945574.",
    "Model code: author GitHub repository https://github.com/nanhung/toxics-3511523",
    "(commit 321012e, MCSim/gPYR_pbk.model; the published Data Availability Statement",
    "prints toxics-13-00216 due to MDPI typesetting). Parameterised from Quindroit et al.",
    "(2019) Toxicol Lett 312:125-138 and Mallick et al. (2020) Toxicol Sci 173:86-99;",
    "see modellib('Mallick_2020_pyrethroids_pbpk').",
    sep = " "
  )
  vignette <- "Hsieh_2025_pyrethroids"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L",
    amount = "mg",
    weight = "kg"
  )
  dosing <- c(
    "a_lumen_dlm",
    "a_lumen_ccyf",
    "a_lumen_tcyf",
    "a_lumen_ccpm",
    "a_lumen_tcpm",
    "a_lumen_cprm",
    "a_lumen_tprm",
    "a_plasma_dlm",
    "a_plasma_ccyf",
    "a_plasma_tcyf",
    "a_plasma_ccpm",
    "a_plasma_tcpm",
    "a_plasma_cprm",
    "a_plasma_tprm"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Scales all tissue volumes linearly (fv_* * WT), cardiac output allometrically",
        "(qc_per_kg * WT^0.75), hepatic and GI clearances linearly (cl_* * WT), and",
        "urinary flow rate linearly (vol_urine_per_kg * WT). Reference adult is 70 kg",
        "(gPYR_pbk.model default). To simulate pediatric life stages (1-year-old 10.14 kg",
        "or 6-year-old 21.6 kg from the author's .mtc.in files), override WT together with",
        "hct, tidal_vol, dead_space, breath_freq, fv_* and fq_*.",
        sep = " "
      ),
      source_name = "BW"
    )
  )

  # All 122 ODE states (16 per parent isomer x 7 isomers + 10 metabolite states)
  # are paper-mechanistic multi-isomer PBPK compartments outside the single-drug
  # canonical register, declared via paper_specific_compartment_pattern.
  paper_specific_compartment_pattern <- paste0(
    "^a_(lumen|feces|sc|ve|brain|brain_plasma|fat|fat_plasma|slow|slow_plasma|",
    "rapid|gut|liver|plasma|metabolized|exhaled)_(dlm|ccyf|tcyf|ccpm|tcpm|cprm|tprm)$|",
    "^a_(urine_)?(3pba|fpba|dbca|dccac|dccat)$"
  )

  paper_specific_parameters <- c(
    "breath_freq",
    "conc_air_cpm",
    "conc_air_cyf",
    "conc_air_dlm",
    "conc_air_prm",
    "dead_space",
    "dermal_dur",
    "dose_dermal_cpm",
    "dose_dermal_cyf",
    "dose_dermal_dlm",
    "dose_dermal_prm",
    "f_vascular_tissue",
    "fmet_ccpm_3pba",
    "fmet_ccpm_dcca",
    "fmet_ccyf_dcca",
    "fmet_ccyf_fpba",
    "fmet_cprm_3pba",
    "fmet_cprm_dcca",
    "fmet_dlm_3pba",
    "fmet_dlm_dbca",
    "fmet_tcpm_3pba",
    "fmet_tcpm_dcca",
    "fmet_tcyf_dcca",
    "fmet_tcyf_fpba",
    "fmet_tprm_dcca",
    "inhale_dur",
    "k_skin_surface_stratum_corneum",
    "k_stratum_corneum_viable_epidermis",
    "kuri_3pba",
    "kuri_dbca",
    "kuri_dccac",
    "kuri_dccat",
    "kuri_fpba",
    "pa_brain_ccpm",
    "pa_brain_ccyf",
    "pa_brain_cprm",
    "pa_brain_dlm",
    "pa_brain_tcpm",
    "pa_brain_tcyf",
    "pa_brain_tprm",
    "pa_fat_ccpm",
    "pa_fat_ccyf",
    "pa_fat_cprm",
    "pa_fat_dlm",
    "pa_fat_tcpm",
    "pa_fat_tcyf",
    "pa_fat_tprm",
    "pa_slow_ccpm",
    "pa_slow_ccyf",
    "pa_slow_cprm",
    "pa_slow_dlm",
    "pa_slow_tcpm",
    "pa_slow_tcyf",
    "pa_slow_tprm",
    "ratio_cis_cpm",
    "ratio_cis_cyf",
    "ratio_cis_prm",
    "tidal_vol",
    "vol_urine_per_kg"
  )

  compartmentData <- list(
    a_lumen_dlm = list(analyte = "Deltamethrin", units = "mg", specimen = "administration site", verified = TRUE),
    a_feces_dlm = list(analyte = "Deltamethrin", units = "mg", specimen = "faeces", verified = TRUE),
    a_sc_dlm = list(analyte = "Deltamethrin", units = "mg", specimen = "administration site", verified = TRUE),
    a_ve_dlm = list(analyte = "Deltamethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_brain_plasma_dlm = list(analyte = "Deltamethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_brain_dlm = list(analyte = "Deltamethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_fat_plasma_dlm = list(analyte = "Deltamethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_fat_dlm = list(analyte = "Deltamethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_slow_plasma_dlm = list(analyte = "Deltamethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_slow_dlm = list(analyte = "Deltamethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_rapid_dlm = list(analyte = "Deltamethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_metabolized_dlm = list(analyte = "Deltamethrin", units = "mg", specimen = "not applicable", verified = TRUE),
    a_exhaled_dlm = list(analyte = "Deltamethrin", units = "mg", specimen = "not applicable", verified = TRUE),
    a_plasma_dlm = list(analyte = "Deltamethrin", units = "mg", specimen = "plasma", verified = TRUE),
    a_liver_dlm = list(analyte = "Deltamethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_gut_dlm = list(analyte = "Deltamethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_lumen_ccyf = list(analyte = "cis-Cyfluthrin", units = "mg", specimen = "administration site", verified = TRUE),
    a_feces_ccyf = list(analyte = "cis-Cyfluthrin", units = "mg", specimen = "faeces", verified = TRUE),
    a_sc_ccyf = list(analyte = "cis-Cyfluthrin", units = "mg", specimen = "administration site", verified = TRUE),
    a_ve_ccyf = list(analyte = "cis-Cyfluthrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_brain_plasma_ccyf = list(analyte = "cis-Cyfluthrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_brain_ccyf = list(analyte = "cis-Cyfluthrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_fat_plasma_ccyf = list(analyte = "cis-Cyfluthrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_fat_ccyf = list(analyte = "cis-Cyfluthrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_slow_plasma_ccyf = list(analyte = "cis-Cyfluthrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_slow_ccyf = list(analyte = "cis-Cyfluthrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_rapid_ccyf = list(analyte = "cis-Cyfluthrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_metabolized_ccyf = list(analyte = "cis-Cyfluthrin", units = "mg", specimen = "not applicable", verified = TRUE),
    a_exhaled_ccyf = list(analyte = "cis-Cyfluthrin", units = "mg", specimen = "not applicable", verified = TRUE),
    a_plasma_ccyf = list(analyte = "cis-Cyfluthrin", units = "mg", specimen = "plasma", verified = TRUE),
    a_liver_ccyf = list(analyte = "cis-Cyfluthrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_gut_ccyf = list(analyte = "cis-Cyfluthrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_lumen_tcyf = list(analyte = "trans-Cyfluthrin", units = "mg", specimen = "administration site", verified = TRUE),
    a_feces_tcyf = list(analyte = "trans-Cyfluthrin", units = "mg", specimen = "faeces", verified = TRUE),
    a_sc_tcyf = list(analyte = "trans-Cyfluthrin", units = "mg", specimen = "administration site", verified = TRUE),
    a_ve_tcyf = list(analyte = "trans-Cyfluthrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_brain_plasma_tcyf = list(analyte = "trans-Cyfluthrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_brain_tcyf = list(analyte = "trans-Cyfluthrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_fat_plasma_tcyf = list(analyte = "trans-Cyfluthrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_fat_tcyf = list(analyte = "trans-Cyfluthrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_slow_plasma_tcyf = list(analyte = "trans-Cyfluthrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_slow_tcyf = list(analyte = "trans-Cyfluthrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_rapid_tcyf = list(analyte = "trans-Cyfluthrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_metabolized_tcyf = list(analyte = "trans-Cyfluthrin", units = "mg", specimen = "not applicable", verified = TRUE),
    a_exhaled_tcyf = list(analyte = "trans-Cyfluthrin", units = "mg", specimen = "not applicable", verified = TRUE),
    a_plasma_tcyf = list(analyte = "trans-Cyfluthrin", units = "mg", specimen = "plasma", verified = TRUE),
    a_liver_tcyf = list(analyte = "trans-Cyfluthrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_gut_tcyf = list(analyte = "trans-Cyfluthrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_lumen_ccpm = list(analyte = "cis-Cypermethrin", units = "mg", specimen = "administration site", verified = TRUE),
    a_feces_ccpm = list(analyte = "cis-Cypermethrin", units = "mg", specimen = "faeces", verified = TRUE),
    a_sc_ccpm = list(analyte = "cis-Cypermethrin", units = "mg", specimen = "administration site", verified = TRUE),
    a_ve_ccpm = list(analyte = "cis-Cypermethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_brain_plasma_ccpm = list(analyte = "cis-Cypermethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_brain_ccpm = list(analyte = "cis-Cypermethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_fat_plasma_ccpm = list(analyte = "cis-Cypermethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_fat_ccpm = list(analyte = "cis-Cypermethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_slow_plasma_ccpm = list(analyte = "cis-Cypermethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_slow_ccpm = list(analyte = "cis-Cypermethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_rapid_ccpm = list(analyte = "cis-Cypermethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_metabolized_ccpm = list(analyte = "cis-Cypermethrin", units = "mg", specimen = "not applicable", verified = TRUE),
    a_exhaled_ccpm = list(analyte = "cis-Cypermethrin", units = "mg", specimen = "not applicable", verified = TRUE),
    a_plasma_ccpm = list(analyte = "cis-Cypermethrin", units = "mg", specimen = "plasma", verified = TRUE),
    a_liver_ccpm = list(analyte = "cis-Cypermethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_gut_ccpm = list(analyte = "cis-Cypermethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_lumen_tcpm = list(
      analyte = "trans-Cypermethrin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    a_feces_tcpm = list(analyte = "trans-Cypermethrin", units = "mg", specimen = "faeces", verified = TRUE),
    a_sc_tcpm = list(analyte = "trans-Cypermethrin", units = "mg", specimen = "administration site", verified = TRUE),
    a_ve_tcpm = list(analyte = "trans-Cypermethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_brain_plasma_tcpm = list(analyte = "trans-Cypermethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_brain_tcpm = list(analyte = "trans-Cypermethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_fat_plasma_tcpm = list(analyte = "trans-Cypermethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_fat_tcpm = list(analyte = "trans-Cypermethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_slow_plasma_tcpm = list(analyte = "trans-Cypermethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_slow_tcpm = list(analyte = "trans-Cypermethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_rapid_tcpm = list(analyte = "trans-Cypermethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_metabolized_tcpm = list(
      analyte = "trans-Cypermethrin",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_exhaled_tcpm = list(analyte = "trans-Cypermethrin", units = "mg", specimen = "not applicable", verified = TRUE),
    a_plasma_tcpm = list(analyte = "trans-Cypermethrin", units = "mg", specimen = "plasma", verified = TRUE),
    a_liver_tcpm = list(analyte = "trans-Cypermethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_gut_tcpm = list(analyte = "trans-Cypermethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_lumen_cprm = list(analyte = "cis-Permethrin", units = "mg", specimen = "administration site", verified = TRUE),
    a_feces_cprm = list(analyte = "cis-Permethrin", units = "mg", specimen = "faeces", verified = TRUE),
    a_sc_cprm = list(analyte = "cis-Permethrin", units = "mg", specimen = "administration site", verified = TRUE),
    a_ve_cprm = list(analyte = "cis-Permethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_brain_plasma_cprm = list(analyte = "cis-Permethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_brain_cprm = list(analyte = "cis-Permethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_fat_plasma_cprm = list(analyte = "cis-Permethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_fat_cprm = list(analyte = "cis-Permethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_slow_plasma_cprm = list(analyte = "cis-Permethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_slow_cprm = list(analyte = "cis-Permethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_rapid_cprm = list(analyte = "cis-Permethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_metabolized_cprm = list(analyte = "cis-Permethrin", units = "mg", specimen = "not applicable", verified = TRUE),
    a_exhaled_cprm = list(analyte = "cis-Permethrin", units = "mg", specimen = "not applicable", verified = TRUE),
    a_plasma_cprm = list(analyte = "cis-Permethrin", units = "mg", specimen = "plasma", verified = TRUE),
    a_liver_cprm = list(analyte = "cis-Permethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_gut_cprm = list(analyte = "cis-Permethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_lumen_tprm = list(analyte = "trans-Permethrin", units = "mg", specimen = "administration site", verified = TRUE),
    a_feces_tprm = list(analyte = "trans-Permethrin", units = "mg", specimen = "faeces", verified = TRUE),
    a_sc_tprm = list(analyte = "trans-Permethrin", units = "mg", specimen = "administration site", verified = TRUE),
    a_ve_tprm = list(analyte = "trans-Permethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_brain_plasma_tprm = list(analyte = "trans-Permethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_brain_tprm = list(analyte = "trans-Permethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_fat_plasma_tprm = list(analyte = "trans-Permethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_fat_tprm = list(analyte = "trans-Permethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_slow_plasma_tprm = list(analyte = "trans-Permethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_slow_tprm = list(analyte = "trans-Permethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_rapid_tprm = list(analyte = "trans-Permethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_metabolized_tprm = list(analyte = "trans-Permethrin", units = "mg", specimen = "not applicable", verified = TRUE),
    a_exhaled_tprm = list(analyte = "trans-Permethrin", units = "mg", specimen = "not applicable", verified = TRUE),
    a_plasma_tprm = list(analyte = "trans-Permethrin", units = "mg", specimen = "plasma", verified = TRUE),
    a_liver_tprm = list(analyte = "trans-Permethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_gut_tprm = list(analyte = "trans-Permethrin", units = "mg", specimen = "tissue", verified = TRUE),
    a_dbca = list(
      analyte = "DBCA (3-(2,2-dibromovinyl)-2,2-dimethylcyclopropane carboxylic acid)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_fpba = list(
      analyte = "FPBA (4-fluoro-3-phenoxybenzoic acid)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_3pba = list(analyte = "3PBA (3-phenoxybenzoic acid)", units = "mg", specimen = "not applicable", verified = TRUE),
    a_dccac = list(
      analyte = "cis-DCCA (cis-3-(2,2-dichlorovinyl)-2,2-dimethylcyclopropane-1-carboxylic acid)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_dccat = list(
      analyte = "trans-DCCA (trans-3-(2,2-dichlorovinyl)-2,2-dimethylcyclopropane-1-carboxylic acid)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_urine_3pba = list(analyte = "3PBA (3-phenoxybenzoic acid)", units = "mg", specimen = "urine", verified = TRUE),
    a_urine_fpba = list(
      analyte = "FPBA (4-fluoro-3-phenoxybenzoic acid)",
      units = "mg",
      specimen = "urine",
      verified = TRUE
    ),
    a_urine_dbca = list(
      analyte = "DBCA (3-(2,2-dibromovinyl)-2,2-dimethylcyclopropane carboxylic acid)",
      units = "mg",
      specimen = "urine",
      verified = TRUE
    ),
    a_urine_dccac = list(
      analyte = "cis-DCCA (cis-3-(2,2-dichlorovinyl)-2,2-dimethylcyclopropane-1-carboxylic acid)",
      units = "mg",
      specimen = "urine",
      verified = TRUE
    ),
    a_urine_dccat = list(
      analyte = "trans-DCCA (trans-3-(2,2-dichlorovinyl)-2,2-dimethylcyclopropane-1-carboxylic acid)",
      units = "mg",
      specimen = "urine",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 0L,
    n_studies = 0L,
    age_range = "1 year to adult (70 kg adult reference; 1-year-old and 6-year-old pediatric sets for MOIE)",
    weight_range = "10.14 kg (1-year-old) to 70 kg (adult reference)",
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "healthy general U.S. population (biomonitoring risk assessment)",
    dose_range = paste(
      "Human TK verification (Figure A2): single oral doses of 0.01 mg/kg DLM, 0.1 mg/kg PRM,",
      "0.1 mg/kg CPM, 0.03 mg/kg CYF; 0.5-h inhalation of 0.00016 mg/L CYF; 8-h dermal contact",
      "of 31 mg CPM. Pediatric MOIE simulations (Figure 8): 1-year-old (PRM 2.25e-3, CPM 2.25e-4,",
      "CYF 6.79e-5 mg/kg/day) and 6-year-old (DLM 3.83e-5 mg/kg/day) single oral doses.",
      sep = " "
    ),
    regions = "United States (NHANES 1999-2016; 18,665 individuals across 7 biennial cycles)",
    notes = paste(
      "Deterministic forward PBK model parameterised from Quindroit et al. (2019), Mallick et al.",
      "(2020) and Tornero-Velez et al. (2012), not fitted to individual-level data (n_subjects = 0).",
      "Verified against 14 published human urinary-metabolite TK profiles (136 observations across",
      "Sam et al. 2012, Ratelle et al. 2015, Leng et al. 1997, Woollen et al. 1992). Reverse",
      "dosimetry on 18,665 NHANES 1999-2016 participants used a steady-state algebraic reduction",
      "(gPYR_analytic_ss.model). Table A4 parameter uncertainty (15 truncated-normal log-scale",
      "multipliers, SD 0.1-0.4) is applied in Monte Carlo risk simulations externally rather than",
      "encoded as popPK IIV. The paper also invokes the upstream Song et al. (2019) rat PBK model",
      "verbatim to convert acute oral BMDLs into rat internal PODs; only the refined human PBK",
      "model developed in this paper is packaged here.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Every value is a fixed literature/physiological constant from the
    # author's GNU MCSim model (MCSim/gPYR_pbk.model, commit 321012e) and
    # Table A3 of Hsieh and Kwok (2025). Default physiology is a 70 kg adult.
    # =====================================================================

    # --- Physiological parameters (adult 70 kg default) ------------------
    qc_per_kg <- fixed(14.1) ; label("Cardiac output / total plasma flow coefficient (L/h/kg^0.75)") # gPYR_pbk.model QC = 14.1
    hct <- fixed(0.4) ; label("Hematocrit (fraction)") # gPYR_pbk.model HCT = 0.4
    tidal_vol <- fixed(1.16) ; label("Respiratory tidal volume (L)") # gPYR_pbk.model TV = 1.16
    dead_space <- fixed(0.14) ; label("Respiratory dead space volume (L)") # gPYR_pbk.model DS = 0.14
    breath_freq <- fixed(900) ; label("Breathing frequency (1/h)") # gPYR_pbk.model BF = 900

    # Tissue volume fractions of body weight (Tornero-Velez et al. 2012).
    # Slowly-perfused fraction is derived as 0.85 minus the sum of these seven.
    fvol_blood <- fixed(0.079) ; label("Blood volume, fraction of body weight (fraction)") # gPYR_pbk.model VOLBLDC = 0.079
    fvol_brain <- fixed(0.020) ; label("Brain volume, fraction of body weight (fraction)") # gPYR_pbk.model VOLBRNC = 0.020
    fvol_fat <- fixed(0.214) ; label("Fat volume, fraction of body weight (fraction)") # gPYR_pbk.model VOLFATC = 0.214
    fvol_gut <- fixed(0.017) ; label("GI-tract volume, fraction of body weight (fraction)") # gPYR_pbk.model VOLGIC = 0.017
    fvol_liver <- fixed(0.026) ; label("Liver volume, fraction of body weight (fraction)") # gPYR_pbk.model VOLLIVC = 0.026
    fvol_viable_epidermis <- fixed(0.037) ; label("Viable epidermis volume, fraction of body weight (fraction)") # gPYR_pbk.model VOLVEC = 0.037
    fvol_rapidly_perfused <- fixed(0.017) ; label("Rapidly-perfused tissue volume, fraction of body weight (fraction)") # gPYR_pbk.model VOLRPC = 0.017
    f_vascular_tissue <- fixed(0.05) ; label("Vascular plasma fraction of diffusion-limited tissues (fraction)") # gPYR_pbk.model VTBC = 0.05

    # Plasma flow fractions of cardiac output (Tornero-Velez et al. 2012).
    # Rapidly-perfused flow fraction is derived as 1 minus the sum of these five.
    fq_brain <- fixed(0.12) ; label("Brain plasma flow, fraction of cardiac output (fraction)") # gPYR_pbk.model FRBRNC = 0.12
    fq_fat <- fixed(0.05) ; label("Fat plasma flow, fraction of cardiac output (fraction)") # gPYR_pbk.model FRFATC = 0.05
    fq_slowly_perfused <- fixed(0.325) ; label("Slowly-perfused plasma flow, fraction of cardiac output (fraction)") # gPYR_pbk.model FRSPC = 0.325
    fq_liver <- fixed(0.227) ; label("Total liver plasma flow, fraction of cardiac output (fraction)") # gPYR_pbk.model FRLIVC = 0.227
    fq_skin <- fixed(0.05) ; label("Skin (viable epidermis) plasma flow, fraction of cardiac output (fraction)") # gPYR_pbk.model FRSKC = 0.05
    fq_liver_art <- fixed(0.05) ; label("Hepatic arterial share of total liver plasma flow (fraction)") # gPYR_pbk.model FRLIVHC = 0.05
    vol_urine_per_kg <- fixed(0.0006) ; label("Hourly urine volume per kg body weight (L/h/kg)") # gPYR_pbk.model VOLURIC = 0.0006

    # --- Molecular weights (g/mol) ---------------------------------------
    mw_dlm <- fixed(505.2) ; label("Molecular weight of deltamethrin (g/mol)") # gPYR_pbk.model MWDLM = 505.2
    mw_prm <- fixed(391.3) ; label("Molecular weight of permethrin (g/mol)") # gPYR_pbk.model MWPRM = 391.3
    mw_cpm <- fixed(416.3) ; label("Molecular weight of cypermethrin (g/mol)") # gPYR_pbk.model MWCPM = 416.3
    mw_cyf <- fixed(434.3) ; label("Molecular weight of cyfluthrin (g/mol)") # gPYR_pbk.model MWCYF = 434.3
    mw_3pba <- fixed(214.22) ; label("Molecular weight of 3PBA (g/mol)") # gPYR_pbk.model MW3PBA = 214.22
    mw_fpba <- fixed(232.21) ; label("Molecular weight of FPBA (g/mol)") # gPYR_pbk.model MWFPBA = 232.21
    mw_dbca <- fixed(297.97) ; label("Molecular weight of DBCA (g/mol)") # gPYR_pbk.model MWDBCA = 297.97
    mw_dcca <- fixed(209.07) ; label("Molecular weight of cis-/trans-DCCA (g/mol)") # gPYR_pbk.model MWDCCA = 209.07

    # --- Shared chemical-specific parameters -----------------------------
    fu_plasma <- fixed(0.1) ; label("Fraction unbound in plasma (fraction)") # gPYR_pbk.model FuPLSC = 0.1 (Mallick et al. 2020)
    pc_rapidly_perfused <- fixed(1.71) ; label("Rapidly-perfused:plasma partition coefficient (unitless)") # gPYR_pbk.model PRPC[0-6] = 1.71 (Mallick et al. 2020)
    pc_slowly_perfused <- fixed(3.94) ; label("Slowly-perfused:plasma partition coefficient (unitless)") # gPYR_pbk.model PSPC[0-6] = 3.94 (Mallick et al. 2020)
    pc_plasma_air <- fixed(1000) ; label("Plasma:air partition coefficient (unitless)") # gPYR_pbk.model PPA = 1000 (Mallick et al. 2020)
    k_skin_surface_stratum_corneum <- fixed(0.0025) ; label("Dermal surface-to-stratum corneum transfer rate constant (1/h)") # gPYR_pbk.model Kds = 0.0025 (Quindroit et al. 2019)
    k_stratum_corneum_viable_epidermis <- fixed(0.25) ; label("Stratum corneum-to-viable epidermis transfer rate constant (1/h)") # gPYR_pbk.model Kdv = 0.25 (Quindroit et al. 2019)
    flnode <- fixed(0.086) ; label("Fraction of oral uptake entering plasma via lymph (fraction)") # gPYR_pbk.model LYMPHSWTCH = 0.086 (Mallick et al. 2020)

    # --- pc_brain across the 7 stereoisomers ---
    pc_brain_dlm <- fixed(0.14) ; label("Brain:plasma partition coefficient for Deltamethrin (unitless)") # gPYR_pbk.model PBRNC[0] = 0.14 (Quindroit et al. 2019)
    pc_brain_ccyf <- fixed(8.94) ; label("Brain:plasma partition coefficient for cis-Cyfluthrin (unitless)") # gPYR_pbk.model PBRNC[1] = 8.94 (Quindroit et al. 2019)
    pc_brain_tcyf <- fixed(8.94) ; label("Brain:plasma partition coefficient for trans-Cyfluthrin (unitless)") # gPYR_pbk.model PBRNC[2] = 8.94 (Quindroit et al. 2019)
    pc_brain_ccpm <- fixed(7.94) ; label("Brain:plasma partition coefficient for cis-Cypermethrin (unitless)") # gPYR_pbk.model PBRNC[3] = 7.94 (Quindroit et al. 2019)
    pc_brain_tcpm <- fixed(7.94) ; label("Brain:plasma partition coefficient for trans-Cypermethrin (unitless)") # gPYR_pbk.model PBRNC[4] = 7.94 (Quindroit et al. 2019)
    pc_brain_cprm <- fixed(1.6) ; label("Brain:plasma partition coefficient for cis-Permethrin (unitless)") # gPYR_pbk.model PBRNC[5] = 1.6 (Quindroit et al. 2019)
    pc_brain_tprm <- fixed(1.6) ; label("Brain:plasma partition coefficient for trans-Permethrin (unitless)") # gPYR_pbk.model PBRNC[6] = 1.6 (Quindroit et al. 2019)
    # --- pc_fat across the 7 stereoisomers ---
    pc_fat_dlm <- fixed(75.0) ; label("Fat:plasma partition coefficient for Deltamethrin (unitless)") # gPYR_pbk.model PFATC[0] = 75.0 (Quindroit et al. 2019)
    pc_fat_ccyf <- fixed(31.31) ; label("Fat:plasma partition coefficient for cis-Cyfluthrin (unitless)") # gPYR_pbk.model PFATC[1] = 31.31 (Quindroit et al. 2019)
    pc_fat_tcyf <- fixed(31.31) ; label("Fat:plasma partition coefficient for trans-Cyfluthrin (unitless)") # gPYR_pbk.model PFATC[2] = 31.31 (Quindroit et al. 2019)
    pc_fat_ccpm <- fixed(31.31) ; label("Fat:plasma partition coefficient for cis-Cypermethrin (unitless)") # gPYR_pbk.model PFATC[3] = 31.31 (Quindroit et al. 2019)
    pc_fat_tcpm <- fixed(31.31) ; label("Fat:plasma partition coefficient for trans-Cypermethrin (unitless)") # gPYR_pbk.model PFATC[4] = 31.31 (Quindroit et al. 2019)
    pc_fat_cprm <- fixed(225.0) ; label("Fat:plasma partition coefficient for cis-Permethrin (unitless)") # gPYR_pbk.model PFATC[5] = 225.0 (Quindroit et al. 2019)
    pc_fat_tprm <- fixed(76.0) ; label("Fat:plasma partition coefficient for trans-Permethrin (unitless)") # gPYR_pbk.model PFATC[6] = 76.0 (Quindroit et al. 2019)
    # --- pc_liver across the 7 stereoisomers ---
    pc_liver_dlm <- fixed(19.0) ; label("Liver:plasma partition coefficient for Deltamethrin (unitless)") # gPYR_pbk.model PLIVC[0] = 19.0 (Quindroit et al. 2019)
    pc_liver_ccyf <- fixed(5.57) ; label("Liver:plasma partition coefficient for cis-Cyfluthrin (unitless)") # gPYR_pbk.model PLIVC[1] = 5.57 (Quindroit et al. 2019)
    pc_liver_tcyf <- fixed(5.57) ; label("Liver:plasma partition coefficient for trans-Cyfluthrin (unitless)") # gPYR_pbk.model PLIVC[2] = 5.57 (Quindroit et al. 2019)
    pc_liver_ccpm <- fixed(4.95) ; label("Liver:plasma partition coefficient for cis-Cypermethrin (unitless)") # gPYR_pbk.model PLIVC[3] = 4.95 (Quindroit et al. 2019)
    pc_liver_tcpm <- fixed(4.95) ; label("Liver:plasma partition coefficient for trans-Cypermethrin (unitless)") # gPYR_pbk.model PLIVC[4] = 4.95 (Quindroit et al. 2019)
    pc_liver_cprm <- fixed(0.89) ; label("Liver:plasma partition coefficient for cis-Permethrin (unitless)") # gPYR_pbk.model PLIVC[5] = 0.89 (Quindroit et al. 2019)
    pc_liver_tprm <- fixed(0.89) ; label("Liver:plasma partition coefficient for trans-Permethrin (unitless)") # gPYR_pbk.model PLIVC[6] = 0.89 (Quindroit et al. 2019)
    # --- pc_gut across the 7 stereoisomers ---
    pc_gut_dlm <- fixed(8.1) ; label("GI:plasma partition coefficient for Deltamethrin (unitless)") # gPYR_pbk.model PGIC[0] = 8.1 (Quindroit et al. 2019)
    pc_gut_ccyf <- fixed(2.17) ; label("GI:plasma partition coefficient for cis-Cyfluthrin (unitless)") # gPYR_pbk.model PGIC[1] = 2.17 (Quindroit et al. 2019)
    pc_gut_tcyf <- fixed(2.17) ; label("GI:plasma partition coefficient for trans-Cyfluthrin (unitless)") # gPYR_pbk.model PGIC[2] = 2.17 (Quindroit et al. 2019)
    pc_gut_ccpm <- fixed(6.26) ; label("GI:plasma partition coefficient for cis-Cypermethrin (unitless)") # gPYR_pbk.model PGIC[3] = 6.26 (Quindroit et al. 2019)
    pc_gut_tcpm <- fixed(6.26) ; label("GI:plasma partition coefficient for trans-Cypermethrin (unitless)") # gPYR_pbk.model PGIC[4] = 6.26 (Quindroit et al. 2019)
    pc_gut_cprm <- fixed(1.1) ; label("GI:plasma partition coefficient for cis-Permethrin (unitless)") # gPYR_pbk.model PGIC[5] = 1.1 (Quindroit et al. 2019)
    pc_gut_tprm <- fixed(0.21) ; label("GI:plasma partition coefficient for trans-Permethrin (unitless)") # gPYR_pbk.model PGIC[6] = 0.21 (Quindroit et al. 2019)
    # --- pc_ve across the 7 stereoisomers ---
    kp_viable_epidermis_dlm <- fixed(8.1) ; label("Viable epidermis:plasma partition coefficient for Deltamethrin (unitless)") # gPYR_pbk.model PVEC[0] = 8.1 (Quindroit et al. 2019)
    kp_viable_epidermis_ccyf <- fixed(4.18) ; label("Viable epidermis:plasma partition coefficient for cis-Cyfluthrin (unitless)") # gPYR_pbk.model PVEC[1] = 4.18 (Quindroit et al. 2019)
    kp_viable_epidermis_tcyf <- fixed(4.18) ; label("Viable epidermis:plasma partition coefficient for trans-Cyfluthrin (unitless)") # gPYR_pbk.model PVEC[2] = 4.18 (Quindroit et al. 2019)
    kp_viable_epidermis_ccpm <- fixed(3.71) ; label("Viable epidermis:plasma partition coefficient for cis-Cypermethrin (unitless)") # gPYR_pbk.model PVEC[3] = 3.71 (Quindroit et al. 2019)
    kp_viable_epidermis_tcpm <- fixed(3.71) ; label("Viable epidermis:plasma partition coefficient for trans-Cypermethrin (unitless)") # gPYR_pbk.model PVEC[4] = 3.71 (Quindroit et al. 2019)
    kp_viable_epidermis_cprm <- fixed(19.0) ; label("Viable epidermis:plasma partition coefficient for cis-Permethrin (unitless)") # gPYR_pbk.model PVEC[5] = 19.0 (Quindroit et al. 2019)
    kp_viable_epidermis_tprm <- fixed(8.1) ; label("Viable epidermis:plasma partition coefficient for trans-Permethrin (unitless)") # gPYR_pbk.model PVEC[6] = 8.1 (Quindroit et al. 2019)
    # --- pa_brain across the 7 stereoisomers ---
    pa_brain_dlm <- fixed(0.095) ; label("Brain permeability-area coefficient for Deltamethrin (L/h/kg^0.75)") # gPYR_pbk.model PABC[0] = 0.095 (Quindroit et al. 2019)
    pa_brain_ccyf <- fixed(0.048) ; label("Brain permeability-area coefficient for cis-Cyfluthrin (L/h/kg^0.75)") # gPYR_pbk.model PABC[1] = 0.048 (Quindroit et al. 2019)
    pa_brain_tcyf <- fixed(0.0576) ; label("Brain permeability-area coefficient for trans-Cyfluthrin (L/h/kg^0.75)") # gPYR_pbk.model PABC[2] = 0.0576 (Quindroit et al. 2019)
    pa_brain_ccpm <- fixed(0.048) ; label("Brain permeability-area coefficient for cis-Cypermethrin (L/h/kg^0.75)") # gPYR_pbk.model PABC[3] = 0.048 (Quindroit et al. 2019)
    pa_brain_tcpm <- fixed(0.0476) ; label("Brain permeability-area coefficient for trans-Cypermethrin (L/h/kg^0.75)") # gPYR_pbk.model PABC[4] = 0.0476 (Quindroit et al. 2019)
    pa_brain_cprm <- fixed(0.048) ; label("Brain permeability-area coefficient for cis-Permethrin (L/h/kg^0.75)") # gPYR_pbk.model PABC[5] = 0.048 (Quindroit et al. 2019)
    pa_brain_tprm <- fixed(0.0576) ; label("Brain permeability-area coefficient for trans-Permethrin (L/h/kg^0.75)") # gPYR_pbk.model PABC[6] = 0.0576 (Quindroit et al. 2019)
    # --- pa_fat across the 7 stereoisomers ---
    pa_fat_dlm <- fixed(1.2) ; label("Fat permeability-area coefficient for Deltamethrin (L/h/kg^0.75)") # gPYR_pbk.model PAFC[0] = 1.2 (Quindroit et al. 2019)
    pa_fat_ccyf <- fixed(2.304) ; label("Fat permeability-area coefficient for cis-Cyfluthrin (L/h/kg^0.75)") # gPYR_pbk.model PAFC[1] = 2.304 (Quindroit et al. 2019)
    pa_fat_tcyf <- fixed(0.528) ; label("Fat permeability-area coefficient for trans-Cyfluthrin (L/h/kg^0.75)") # gPYR_pbk.model PAFC[2] = 0.528 (Quindroit et al. 2019)
    pa_fat_ccpm <- fixed(2.304) ; label("Fat permeability-area coefficient for cis-Cypermethrin (L/h/kg^0.75)") # gPYR_pbk.model PAFC[3] = 2.304 (Quindroit et al. 2019)
    pa_fat_tcpm <- fixed(0.528) ; label("Fat permeability-area coefficient for trans-Cypermethrin (L/h/kg^0.75)") # gPYR_pbk.model PAFC[4] = 0.528 (Quindroit et al. 2019)
    pa_fat_cprm <- fixed(2.034) ; label("Fat permeability-area coefficient for cis-Permethrin (L/h/kg^0.75)") # gPYR_pbk.model PAFC[5] = 2.034 (Quindroit et al. 2019)
    pa_fat_tprm <- fixed(0.528) ; label("Fat permeability-area coefficient for trans-Permethrin (L/h/kg^0.75)") # gPYR_pbk.model PAFC[6] = 0.528 (Quindroit et al. 2019)
    # --- pa_slow across the 7 stereoisomers ---
    pa_slow_dlm <- fixed(2.064) ; label("Slowly-perfused permeability-area coefficient for Deltamethrin (L/h/kg^0.75)") # gPYR_pbk.model PASPC[0] = 2.064 (Quindroit et al. 2019)
    pa_slow_ccyf <- fixed(1.536) ; label("Slowly-perfused permeability-area coefficient for cis-Cyfluthrin (L/h/kg^0.75)") # gPYR_pbk.model PASPC[1] = 1.536 (Quindroit et al. 2019)
    pa_slow_tcyf <- fixed(2.304) ; label("Slowly-perfused permeability-area coefficient for trans-Cyfluthrin (L/h/kg^0.75)") # gPYR_pbk.model PASPC[2] = 2.304 (Quindroit et al. 2019)
    pa_slow_ccpm <- fixed(1.536) ; label("Slowly-perfused permeability-area coefficient for cis-Cypermethrin (L/h/kg^0.75)") # gPYR_pbk.model PASPC[3] = 1.536 (Quindroit et al. 2019)
    pa_slow_tcpm <- fixed(2.304) ; label("Slowly-perfused permeability-area coefficient for trans-Cypermethrin (L/h/kg^0.75)") # gPYR_pbk.model PASPC[4] = 2.304 (Quindroit et al. 2019)
    pa_slow_cprm <- fixed(1.536) ; label("Slowly-perfused permeability-area coefficient for cis-Permethrin (L/h/kg^0.75)") # gPYR_pbk.model PASPC[5] = 1.536 (Quindroit et al. 2019)
    pa_slow_tprm <- fixed(2.304) ; label("Slowly-perfused permeability-area coefficient for trans-Permethrin (L/h/kg^0.75)") # gPYR_pbk.model PASPC[6] = 2.304 (Quindroit et al. 2019)
    # --- ka across the 7 stereoisomers ---
    ka_dlm <- fixed(1.51) ; label("Oral gut-lumen uptake rate constant for Deltamethrin (1/h)") # gPYR_pbk.model KAC[0] = 1.51 (Table A3 and gPYR_pbk.model)
    ka_ccyf <- fixed(0.52) ; label("Oral gut-lumen uptake rate constant for cis-Cyfluthrin (1/h)") # gPYR_pbk.model KAC[1] = 0.52 (Table A3 and gPYR_pbk.model)
    ka_tcyf <- fixed(1.3) ; label("Oral gut-lumen uptake rate constant for trans-Cyfluthrin (1/h)") # gPYR_pbk.model KAC[2] = 1.3 (Table A3 and gPYR_pbk.model)
    ka_ccpm <- fixed(0.52) ; label("Oral gut-lumen uptake rate constant for cis-Cypermethrin (1/h)") # gPYR_pbk.model KAC[3] = 0.52 (Table A3 and gPYR_pbk.model)
    ka_tcpm <- fixed(1.3) ; label("Oral gut-lumen uptake rate constant for trans-Cypermethrin (1/h)") # gPYR_pbk.model KAC[4] = 1.3 (Table A3 and gPYR_pbk.model)
    ka_cprm <- fixed(0.52) ; label("Oral gut-lumen uptake rate constant for cis-Permethrin (1/h)") # gPYR_pbk.model KAC[5] = 0.52 (Table A3 and gPYR_pbk.model)
    ka_tprm <- fixed(1.3) ; label("Oral gut-lumen uptake rate constant for trans-Permethrin (1/h)") # gPYR_pbk.model KAC[6] = 1.3 (Table A3 and gPYR_pbk.model)
    # --- kfec across the 7 stereoisomers ---
    kfeces_dlm <- fixed(0.59) ; label("Faecal excretion rate constant for Deltamethrin (1/h)") # gPYR_pbk.model KFecC[0] = 0.59 (Table A3 and gPYR_pbk.model)
    kfeces_ccyf <- fixed(0.39) ; label("Faecal excretion rate constant for cis-Cyfluthrin (1/h)") # gPYR_pbk.model KFecC[1] = 0.39 (Table A3 and gPYR_pbk.model)
    kfeces_tcyf <- fixed(0.85) ; label("Faecal excretion rate constant for trans-Cyfluthrin (1/h)") # gPYR_pbk.model KFecC[2] = 0.85 (Table A3 and gPYR_pbk.model)
    kfeces_ccpm <- fixed(0.39) ; label("Faecal excretion rate constant for cis-Cypermethrin (1/h)") # gPYR_pbk.model KFecC[3] = 0.39 (Table A3 and gPYR_pbk.model)
    kfeces_tcpm <- fixed(0.85) ; label("Faecal excretion rate constant for trans-Cypermethrin (1/h)") # gPYR_pbk.model KFecC[4] = 0.85 (Table A3 and gPYR_pbk.model)
    kfeces_cprm <- fixed(0.39) ; label("Faecal excretion rate constant for cis-Permethrin (1/h)") # gPYR_pbk.model KFecC[5] = 0.39 (Table A3 and gPYR_pbk.model)
    kfeces_tprm <- fixed(0.85) ; label("Faecal excretion rate constant for trans-Permethrin (1/h)") # gPYR_pbk.model KFecC[6] = 0.85 (Table A3 and gPYR_pbk.model)
    # --- cl_liv across the 7 stereoisomers ---
    clint_hepatic_dlm <- fixed(9.72) ; label("Hepatic intrinsic clearance per kg body weight for Deltamethrin (L/h/kg)") # gPYR_pbk.model CLLivC[0] = 9.72 (Quindroit et al. 2019)
    clint_hepatic_ccyf <- fixed(5.34) ; label("Hepatic intrinsic clearance per kg body weight for cis-Cyfluthrin (L/h/kg)") # gPYR_pbk.model CLLivC[1] = 5.34 (Quindroit et al. 2019)
    clint_hepatic_tcyf <- fixed(5.34) ; label("Hepatic intrinsic clearance per kg body weight for trans-Cyfluthrin (L/h/kg)") # gPYR_pbk.model CLLivC[2] = 5.34 (Quindroit et al. 2019)
    clint_hepatic_ccpm <- fixed(6.24) ; label("Hepatic intrinsic clearance per kg body weight for cis-Cypermethrin (L/h/kg)") # gPYR_pbk.model CLLivC[3] = 6.24 (Quindroit et al. 2019)
    clint_hepatic_tcpm <- fixed(6.24) ; label("Hepatic intrinsic clearance per kg body weight for trans-Cypermethrin (L/h/kg)") # gPYR_pbk.model CLLivC[4] = 6.24 (Quindroit et al. 2019)
    clint_hepatic_cprm <- fixed(1.56) ; label("Hepatic intrinsic clearance per kg body weight for cis-Permethrin (L/h/kg)") # gPYR_pbk.model CLLivC[5] = 1.56 (Quindroit et al. 2019)
    clint_hepatic_tprm <- fixed(3.97) ; label("Hepatic intrinsic clearance per kg body weight for trans-Permethrin (L/h/kg)") # gPYR_pbk.model CLLivC[6] = 3.97 (Quindroit et al. 2019)
    # GI metabolic clearance is 0 for isomers 0-5 and nonzero only for trans-permethrin.
    cl_gut_tprm <- fixed(0.78) ; label("GI metabolic clearance per kg body weight for trans-Permethrin (L/h/kg)") # gPYR_pbk.model CLGIC[6] = 0.78 (Quindroit et al. 2019)

    # --- Urinary metabolite excretion rate constants (Quindroit et al. 2019) ---
    kuri_3pba <- fixed(0.094) ; label("Urinary excretion rate constant for 3PBA (1/h)") # gPYR_pbk.model KUri3PBA = 0.094
    kuri_fpba <- fixed(0.167) ; label("Urinary excretion rate constant for FPBA (1/h)") # gPYR_pbk.model KUriFPBA = 0.167
    kuri_dbca <- fixed(0.193) ; label("Urinary excretion rate constant for DBCA (1/h)") # gPYR_pbk.model KUriDBCA = 0.193
    kuri_dccac <- fixed(0.108) ; label("Urinary excretion rate constant for cis-DCCA (1/h)") # gPYR_pbk.model KUriDCCAc = 0.108
    kuri_dccat <- fixed(0.107) ; label("Urinary excretion rate constant for trans-DCCA (1/h)") # gPYR_pbk.model KUriDCCAt = 0.107

    # --- Metabolic formation fractions (Table A3 and gPYR_pbk.model) -----
    # Note: gPYR_pbk.model declares tPM_3PBA = 0.85 (matching Table A3) but line 958
    # uses cPM_3PBA (0.37) on AMET[6] (trans-permethrin) as well as AMET[5]; we follow
    # the published executable code verbatim and document the discrepancy in Errata.
    fmet_dlm_dbca <- fixed(0.73) ; label("Metabolic fraction of deltamethrin to DBCA (fraction)") # Table A3 and gPYR_pbk.model DLM_DBCA = 0.73
    fmet_ccyf_fpba <- fixed(0.10) ; label("Metabolic fraction of cis-cyfluthrin to FPBA (fraction)") # Table A3 and gPYR_pbk.model cCF_FPBA = 0.10
    fmet_tcyf_fpba <- fixed(0.23) ; label("Metabolic fraction of trans-cyfluthrin to FPBA (fraction)") # Table A3 and gPYR_pbk.model tCF_FPBA = 0.23
    fmet_dlm_3pba <- fixed(0.15) ; label("Metabolic fraction of deltamethrin to 3PBA (fraction)") # Table A3 and gPYR_pbk.model DLM_3PBA = 0.15
    fmet_ccpm_3pba <- fixed(0.16) ; label("Metabolic fraction of cis-cypermethrin to 3PBA (fraction)") # Table A3 and gPYR_pbk.model cCM_3PBA = 0.16
    fmet_tcpm_3pba <- fixed(0.39) ; label("Metabolic fraction of trans-cypermethrin to 3PBA (fraction)") # Table A3 and gPYR_pbk.model tCM_3PBA = 0.39
    fmet_cprm_3pba <- fixed(0.37) ; label("Metabolic fraction of cis-permethrin (and trans-permethrin per code) to 3PBA (fraction)") # Table A3 and gPYR_pbk.model cPM_3PBA = 0.37
    fmet_ccyf_dcca <- fixed(0.27) ; label("Metabolic fraction of cis-cyfluthrin to cis-DCCA (fraction)") # Table A3 and gPYR_pbk.model cCF_DCCA = 0.27
    fmet_ccpm_dcca <- fixed(0.32) ; label("Metabolic fraction of cis-cypermethrin to cis-DCCA (fraction)") # Table A3 and gPYR_pbk.model cCM_DCCA = 0.32
    fmet_cprm_dcca <- fixed(0.37) ; label("Metabolic fraction of cis-permethrin to cis-DCCA (fraction)") # Table A3 and gPYR_pbk.model cPM_DCCA = 0.37
    fmet_tcyf_dcca <- fixed(0.35) ; label("Metabolic fraction of trans-cyfluthrin to trans-DCCA (fraction)") # Table A3 and gPYR_pbk.model tCF_DCCA = 0.35
    fmet_tcpm_dcca <- fixed(0.57) ; label("Metabolic fraction of trans-cypermethrin to trans-DCCA (fraction)") # Table A3 and gPYR_pbk.model tCM_DCCA = 0.57
    fmet_tprm_dcca <- fixed(0.61) ; label("Metabolic fraction of trans-permethrin to trans-DCCA (fraction)") # Table A3 and gPYR_pbk.model tPM_DCCA = 0.61

    # --- Cis/trans isomer composition ratios (gPYR_pbk.model) ------------
    ratio_cis_prm <- fixed(0.40) ; label("Cis-isomer fraction of commercial permethrin (fraction)") # gPYR_pbk.model ratio_cisPRM = 0.40
    ratio_cis_cpm <- fixed(0.42) ; label("Cis-isomer fraction of commercial cypermethrin (fraction)") # gPYR_pbk.model ratio_cisCPM = 0.42
    ratio_cis_cyf <- fixed(0.40) ; label("Cis-isomer fraction of commercial cyfluthrin (fraction)") # gPYR_pbk.model ratio_cisCYF = 0.40

    # --- Non-bolus exposure parameters (inhalation and dermal; default 0) -
    # Oral and IV bolus doses enter via rxode2 event records into a_lumen_* or
    # a_plasma_* (in mg). Continuous inhalation and exponential dermal contact
    # follow gPYR_pbk.model and are defaulted to zero; override via rxSolve(params = ...).
    conc_air_dlm <- fixed(0) ; label("Inhaled air concentration of deltamethrin (mg/L)") # gPYR_pbk.model InhMag_DLM = 0.0
    conc_air_cyf <- fixed(0) ; label("Inhaled air concentration of cyfluthrin (mg/L)") # gPYR_pbk.model InhMag_CYF = 0.0
    conc_air_cpm <- fixed(0) ; label("Inhaled air concentration of cypermethrin (mg/L)") # gPYR_pbk.model InhMag_CPM = 0.0
    conc_air_prm <- fixed(0) ; label("Inhaled air concentration of permethrin (mg/L)") # gPYR_pbk.model InhMag_PRM = 0.0
    inhale_dur <- fixed(1) ; label("Duration of each inhalation exposure window (h)") # gPYR_pbk.model Exposure = 1.0
    inhale_interval <- fixed(1e10) ; label("Period between repeated inhalation exposures (h)") # gPYR_pbk_iCYF160.in InhPer = 1e10 (single exposure)
    dose_dermal_dlm <- fixed(0) ; label("Dermal contact dose of deltamethrin (mg)") # gPYR_pbk.model ConDose_DLM = 0.0
    dose_dermal_cyf <- fixed(0) ; label("Dermal contact dose of cyfluthrin (mg)") # gPYR_pbk.model ConDose_CYF = 0.0
    dose_dermal_cpm <- fixed(0) ; label("Dermal contact dose of cypermethrin (mg)") # gPYR_pbk.model ConDose_CPM = 0.0
    dose_dermal_prm <- fixed(0) ; label("Dermal contact dose of permethrin (mg)") # gPYR_pbk.model ConDose_PRM = 0.0
    dermal_dur <- fixed(0) ; label("Duration of dermal contact before wash-off (h)") # gPYR_pbk.model ConPer = 0.0
  })

  model({
    # -------------------------------------------------------------------
    # 1. Shared physiological volumes (L) and plasma flows (L/h).
    #    Matches Initialize {} block of MCSim/gPYR_pbk.model.
    # -------------------------------------------------------------------
    qc75 <- qc_per_kg * WT^0.75
    qalv <- (tidal_vol - dead_space) * breath_freq

    # Slowly-perfused volume is the balance of the 85% perfused body mass.
    fv_slow <- 0.85 - (fvol_blood + fvol_viable_epidermis + fvol_brain + fvol_fat + fvol_rapidly_perfused + fvol_liver + fvol_gut)
    v_slow <- fv_slow * WT
    v_blood <- fvol_blood * WT
    v_pls <- v_blood * (1 - hct)
    v_ve <- fvol_viable_epidermis * WT
    v_brain <- fvol_brain * WT
    v_fat <- fvol_fat * WT
    v_gut <- fvol_gut * WT
    v_liver <- fvol_liver * WT
    v_rapid <- fvol_rapidly_perfused * WT

    # Rapidly-perfused flow is the balance of total plasma cardiac output.
    fq_rapid <- 1 - (fq_fat + fq_skin + fq_brain + fq_liver + fq_slowly_perfused)
    q_rapid <- fq_rapid * qc75
    q_skin <- fq_skin * qc75
    q_brain <- fq_brain * qc75
    q_fat <- fq_fat * qc75
    q_liver <- fq_liver * qc75
    q_liver_art <- q_liver * fq_liver_art
    q_liver_gi <- q_liver * (1 - fq_liver_art)
    q_slow <- fq_slowly_perfused * qc75
    v_urine <- vol_urine_per_kg * WT

    # -------------------------------------------------------------------
    # 2. Inhalation square-wave and dermal contact decay windows.
    #    In MCSim: PerDose(InhMag, InhPer, 0, Exposure) and
    #    PerExp(ConDose, ConPer, 0, Kds) active while time <= ConPer.
    # -------------------------------------------------------------------
    time_mod_inh <- time - inhale_interval * floor(time / inhale_interval)
    inh_on <- 1 - (time_mod_inh >= inhale_dur)
    derm_on <- 1 - (time > dermal_dur)
    derm_decay <- exp(-k_skin_surface_stratum_corneum * time) * derm_on

    # -------------------------------------------------------------------
    # 3. Seven parent stereoisomer PBPK sub-systems (mg, mg/L, mg/h).
    #    Index mapping from gPYR_pbk.model:
    #      0 = dlm  (deltamethrin)
    #      1 = ccyf (cis-cyfluthrin),   2 = tcyf (trans-cyfluthrin)
    #      3 = ccpm (cis-cypermethrin), 4 = tcpm (trans-cypermethrin)
    #      5 = cprm (cis-permethrin),   6 = tprm (trans-permethrin)
    # -------------------------------------------------------------------

    # --- Isomer 0: Deltamethrin (dlm) ---
    cpls_dlm <- a_plasma_dlm / v_pls
    cplsf_dlm <- cpls_dlm * fu_plasma
    cplsb_dlm <- cpls_dlm * (1 - fu_plasma)
    cgif_dlm <- (a_gut_dlm / v_gut) * fu_plasma / pc_gut_dlm
    clf_dlm <- (a_liver_dlm / v_liver) * fu_plasma / pc_liver_dlm
    cvl_dlm <- clf_dlm + cplsb_dlm
    crpf_dlm <- (a_rapid_dlm / v_rapid) * fu_plasma / pc_rapidly_perfused
    cvrp_dlm <- crpf_dlm + cplsb_dlm
    cvspf_dlm <- a_slow_plasma_dlm / (f_vascular_tissue * v_slow)
    cspf_dlm <- (a_slow_dlm / ((1 - f_vascular_tissue) * v_slow)) * fu_plasma / pc_slowly_perfused
    cvsp_dlm <- cvspf_dlm + cplsb_dlm
    cvef_dlm <- (a_ve_dlm / v_ve) * fu_plasma / kp_viable_epidermis_dlm
    cvve_dlm <- cvef_dlm + cplsb_dlm
    cvbf_dlm <- a_brain_plasma_dlm / (f_vascular_tissue * v_brain)
    cbf_dlm <- (a_brain_dlm / ((1 - f_vascular_tissue) * v_brain)) * fu_plasma / pc_brain_dlm
    cvb_dlm <- cvbf_dlm + cplsb_dlm
    cvff_dlm <- a_fat_plasma_dlm / (f_vascular_tissue * v_fat)
    cff_dlm <- (a_fat_dlm / ((1 - f_vascular_tissue) * v_fat)) * fu_plasma / pc_fat_dlm
    cvf_dlm <- cvff_dlm + cplsb_dlm
    cv_dlm <- (q_skin * cvve_dlm + q_brain * cvb_dlm + q_fat * cvf_dlm +
      q_slow * cvsp_dlm + q_rapid * cvrp_dlm + q_liver * cvl_dlm) / qc75

    pab_dlm <- pa_brain_dlm * v_brain^0.75
    paf_dlm <- pa_fat_dlm * v_fat^0.75
    pasp_dlm <- pa_slow_dlm * v_slow^0.75
    rmet_liv_dlm <- clint_hepatic_dlm * WT * clf_dlm
    rmet_gi_dlm <- 0
    rmet_dlm <- rmet_liv_dlm + rmet_gi_dlm
    rinh_dlm <- qalv * conc_air_dlm * inh_on
    rexh_dlm <- qalv * cpls_dlm / pc_plasma_air

    d/dt(a_lumen_dlm) <- -ka_dlm * a_lumen_dlm - kfeces_dlm * a_lumen_dlm
    d/dt(a_feces_dlm) <- kfeces_dlm * a_lumen_dlm
    d/dt(a_sc_dlm) <- k_skin_surface_stratum_corneum * dose_dermal_dlm * derm_decay - k_stratum_corneum_viable_epidermis * a_sc_dlm
    d/dt(a_ve_dlm) <- k_stratum_corneum_viable_epidermis * a_sc_dlm + q_skin * (cplsf_dlm - cvef_dlm)
    d/dt(a_brain_plasma_dlm) <- q_brain * (cplsf_dlm - cvbf_dlm) + pab_dlm * (cbf_dlm - cvbf_dlm)
    d/dt(a_brain_dlm) <- pab_dlm * (cvbf_dlm - cbf_dlm)
    d/dt(a_fat_plasma_dlm) <- q_fat * (cplsf_dlm - cvff_dlm) + paf_dlm * (cff_dlm - cvff_dlm)
    d/dt(a_fat_dlm) <- paf_dlm * (cvff_dlm - cff_dlm)
    d/dt(a_slow_plasma_dlm) <- q_slow * (cplsf_dlm - cvspf_dlm) + pasp_dlm * (cspf_dlm - cvspf_dlm)
    d/dt(a_slow_dlm) <- pasp_dlm * (cvspf_dlm - cspf_dlm)
    d/dt(a_rapid_dlm) <- q_rapid * (cplsf_dlm - crpf_dlm)
    d/dt(a_metabolized_dlm) <- rmet_dlm
    d/dt(a_exhaled_dlm) <- rexh_dlm
    d/dt(a_plasma_dlm) <- rinh_dlm - rexh_dlm + qc75 * (cv_dlm - cpls_dlm) + flnode * ka_dlm * a_lumen_dlm
    d/dt(a_liver_dlm) <- q_liver_art * cplsf_dlm + q_liver_gi * cgif_dlm - q_liver * clf_dlm - rmet_liv_dlm
    d/dt(a_gut_dlm) <- q_liver_gi * (cplsf_dlm - cgif_dlm) + (1 - flnode) * ka_dlm * a_lumen_dlm - rmet_gi_dlm

    # --- Isomer 1: cis-Cyfluthrin (ccyf) ---
    cpls_ccyf <- a_plasma_ccyf / v_pls
    cplsf_ccyf <- cpls_ccyf * fu_plasma
    cplsb_ccyf <- cpls_ccyf * (1 - fu_plasma)
    cgif_ccyf <- (a_gut_ccyf / v_gut) * fu_plasma / pc_gut_ccyf
    clf_ccyf <- (a_liver_ccyf / v_liver) * fu_plasma / pc_liver_ccyf
    cvl_ccyf <- clf_ccyf + cplsb_ccyf
    crpf_ccyf <- (a_rapid_ccyf / v_rapid) * fu_plasma / pc_rapidly_perfused
    cvrp_ccyf <- crpf_ccyf + cplsb_ccyf
    cvspf_ccyf <- a_slow_plasma_ccyf / (f_vascular_tissue * v_slow)
    cspf_ccyf <- (a_slow_ccyf / ((1 - f_vascular_tissue) * v_slow)) * fu_plasma / pc_slowly_perfused
    cvsp_ccyf <- cvspf_ccyf + cplsb_ccyf
    cvef_ccyf <- (a_ve_ccyf / v_ve) * fu_plasma / kp_viable_epidermis_ccyf
    cvve_ccyf <- cvef_ccyf + cplsb_ccyf
    cvbf_ccyf <- a_brain_plasma_ccyf / (f_vascular_tissue * v_brain)
    cbf_ccyf <- (a_brain_ccyf / ((1 - f_vascular_tissue) * v_brain)) * fu_plasma / pc_brain_ccyf
    cvb_ccyf <- cvbf_ccyf + cplsb_ccyf
    cvff_ccyf <- a_fat_plasma_ccyf / (f_vascular_tissue * v_fat)
    cff_ccyf <- (a_fat_ccyf / ((1 - f_vascular_tissue) * v_fat)) * fu_plasma / pc_fat_ccyf
    cvf_ccyf <- cvff_ccyf + cplsb_ccyf
    cv_ccyf <- (q_skin * cvve_ccyf + q_brain * cvb_ccyf + q_fat * cvf_ccyf +
      q_slow * cvsp_ccyf + q_rapid * cvrp_ccyf + q_liver * cvl_ccyf) / qc75

    pab_ccyf <- pa_brain_ccyf * v_brain^0.75
    paf_ccyf <- pa_fat_ccyf * v_fat^0.75
    pasp_ccyf <- pa_slow_ccyf * v_slow^0.75
    rmet_liv_ccyf <- clint_hepatic_ccyf * WT * clf_ccyf
    rmet_gi_ccyf <- 0
    rmet_ccyf <- rmet_liv_ccyf + rmet_gi_ccyf
    rinh_ccyf <- qalv * conc_air_cyf * ratio_cis_cyf * inh_on
    rexh_ccyf <- qalv * cpls_ccyf / pc_plasma_air

    d/dt(a_lumen_ccyf) <- -ka_ccyf * a_lumen_ccyf - kfeces_ccyf * a_lumen_ccyf
    d/dt(a_feces_ccyf) <- kfeces_ccyf * a_lumen_ccyf
    d/dt(a_sc_ccyf) <- k_skin_surface_stratum_corneum * dose_dermal_cyf * ratio_cis_cyf * derm_decay - k_stratum_corneum_viable_epidermis * a_sc_ccyf
    d/dt(a_ve_ccyf) <- k_stratum_corneum_viable_epidermis * a_sc_ccyf + q_skin * (cplsf_ccyf - cvef_ccyf)
    d/dt(a_brain_plasma_ccyf) <- q_brain * (cplsf_ccyf - cvbf_ccyf) + pab_ccyf * (cbf_ccyf - cvbf_ccyf)
    d/dt(a_brain_ccyf) <- pab_ccyf * (cvbf_ccyf - cbf_ccyf)
    d/dt(a_fat_plasma_ccyf) <- q_fat * (cplsf_ccyf - cvff_ccyf) + paf_ccyf * (cff_ccyf - cvff_ccyf)
    d/dt(a_fat_ccyf) <- paf_ccyf * (cvff_ccyf - cff_ccyf)
    d/dt(a_slow_plasma_ccyf) <- q_slow * (cplsf_ccyf - cvspf_ccyf) + pasp_ccyf * (cspf_ccyf - cvspf_ccyf)
    d/dt(a_slow_ccyf) <- pasp_ccyf * (cvspf_ccyf - cspf_ccyf)
    d/dt(a_rapid_ccyf) <- q_rapid * (cplsf_ccyf - crpf_ccyf)
    d/dt(a_metabolized_ccyf) <- rmet_ccyf
    d/dt(a_exhaled_ccyf) <- rexh_ccyf
    d/dt(a_plasma_ccyf) <- rinh_ccyf - rexh_ccyf + qc75 * (cv_ccyf - cpls_ccyf) + flnode * ka_ccyf * a_lumen_ccyf
    d/dt(a_liver_ccyf) <- q_liver_art * cplsf_ccyf + q_liver_gi * cgif_ccyf - q_liver * clf_ccyf - rmet_liv_ccyf
    d/dt(a_gut_ccyf) <- q_liver_gi * (cplsf_ccyf - cgif_ccyf) + (1 - flnode) * ka_ccyf * a_lumen_ccyf - rmet_gi_ccyf

    # --- Isomer 2: trans-Cyfluthrin (tcyf) ---
    cpls_tcyf <- a_plasma_tcyf / v_pls
    cplsf_tcyf <- cpls_tcyf * fu_plasma
    cplsb_tcyf <- cpls_tcyf * (1 - fu_plasma)
    cgif_tcyf <- (a_gut_tcyf / v_gut) * fu_plasma / pc_gut_tcyf
    clf_tcyf <- (a_liver_tcyf / v_liver) * fu_plasma / pc_liver_tcyf
    cvl_tcyf <- clf_tcyf + cplsb_tcyf
    crpf_tcyf <- (a_rapid_tcyf / v_rapid) * fu_plasma / pc_rapidly_perfused
    cvrp_tcyf <- crpf_tcyf + cplsb_tcyf
    cvspf_tcyf <- a_slow_plasma_tcyf / (f_vascular_tissue * v_slow)
    cspf_tcyf <- (a_slow_tcyf / ((1 - f_vascular_tissue) * v_slow)) * fu_plasma / pc_slowly_perfused
    cvsp_tcyf <- cvspf_tcyf + cplsb_tcyf
    cvef_tcyf <- (a_ve_tcyf / v_ve) * fu_plasma / kp_viable_epidermis_tcyf
    cvve_tcyf <- cvef_tcyf + cplsb_tcyf
    cvbf_tcyf <- a_brain_plasma_tcyf / (f_vascular_tissue * v_brain)
    cbf_tcyf <- (a_brain_tcyf / ((1 - f_vascular_tissue) * v_brain)) * fu_plasma / pc_brain_tcyf
    cvb_tcyf <- cvbf_tcyf + cplsb_tcyf
    cvff_tcyf <- a_fat_plasma_tcyf / (f_vascular_tissue * v_fat)
    cff_tcyf <- (a_fat_tcyf / ((1 - f_vascular_tissue) * v_fat)) * fu_plasma / pc_fat_tcyf
    cvf_tcyf <- cvff_tcyf + cplsb_tcyf
    cv_tcyf <- (q_skin * cvve_tcyf + q_brain * cvb_tcyf + q_fat * cvf_tcyf +
      q_slow * cvsp_tcyf + q_rapid * cvrp_tcyf + q_liver * cvl_tcyf) / qc75

    pab_tcyf <- pa_brain_tcyf * v_brain^0.75
    paf_tcyf <- pa_fat_tcyf * v_fat^0.75
    pasp_tcyf <- pa_slow_tcyf * v_slow^0.75
    rmet_liv_tcyf <- clint_hepatic_tcyf * WT * clf_tcyf
    rmet_gi_tcyf <- 0
    rmet_tcyf <- rmet_liv_tcyf + rmet_gi_tcyf
    rinh_tcyf <- qalv * conc_air_cyf * (1 - ratio_cis_cyf) * inh_on
    rexh_tcyf <- qalv * cpls_tcyf / pc_plasma_air

    d/dt(a_lumen_tcyf) <- -ka_tcyf * a_lumen_tcyf - kfeces_tcyf * a_lumen_tcyf
    d/dt(a_feces_tcyf) <- kfeces_tcyf * a_lumen_tcyf
    d/dt(a_sc_tcyf) <- k_skin_surface_stratum_corneum * dose_dermal_cyf * (1 - ratio_cis_cyf) * derm_decay - k_stratum_corneum_viable_epidermis * a_sc_tcyf
    d/dt(a_ve_tcyf) <- k_stratum_corneum_viable_epidermis * a_sc_tcyf + q_skin * (cplsf_tcyf - cvef_tcyf)
    d/dt(a_brain_plasma_tcyf) <- q_brain * (cplsf_tcyf - cvbf_tcyf) + pab_tcyf * (cbf_tcyf - cvbf_tcyf)
    d/dt(a_brain_tcyf) <- pab_tcyf * (cvbf_tcyf - cbf_tcyf)
    d/dt(a_fat_plasma_tcyf) <- q_fat * (cplsf_tcyf - cvff_tcyf) + paf_tcyf * (cff_tcyf - cvff_tcyf)
    d/dt(a_fat_tcyf) <- paf_tcyf * (cvff_tcyf - cff_tcyf)
    d/dt(a_slow_plasma_tcyf) <- q_slow * (cplsf_tcyf - cvspf_tcyf) + pasp_tcyf * (cspf_tcyf - cvspf_tcyf)
    d/dt(a_slow_tcyf) <- pasp_tcyf * (cvspf_tcyf - cspf_tcyf)
    d/dt(a_rapid_tcyf) <- q_rapid * (cplsf_tcyf - crpf_tcyf)
    d/dt(a_metabolized_tcyf) <- rmet_tcyf
    d/dt(a_exhaled_tcyf) <- rexh_tcyf
    d/dt(a_plasma_tcyf) <- rinh_tcyf - rexh_tcyf + qc75 * (cv_tcyf - cpls_tcyf) + flnode * ka_tcyf * a_lumen_tcyf
    d/dt(a_liver_tcyf) <- q_liver_art * cplsf_tcyf + q_liver_gi * cgif_tcyf - q_liver * clf_tcyf - rmet_liv_tcyf
    d/dt(a_gut_tcyf) <- q_liver_gi * (cplsf_tcyf - cgif_tcyf) + (1 - flnode) * ka_tcyf * a_lumen_tcyf - rmet_gi_tcyf

    # --- Isomer 3: cis-Cypermethrin (ccpm) ---
    cpls_ccpm <- a_plasma_ccpm / v_pls
    cplsf_ccpm <- cpls_ccpm * fu_plasma
    cplsb_ccpm <- cpls_ccpm * (1 - fu_plasma)
    cgif_ccpm <- (a_gut_ccpm / v_gut) * fu_plasma / pc_gut_ccpm
    clf_ccpm <- (a_liver_ccpm / v_liver) * fu_plasma / pc_liver_ccpm
    cvl_ccpm <- clf_ccpm + cplsb_ccpm
    crpf_ccpm <- (a_rapid_ccpm / v_rapid) * fu_plasma / pc_rapidly_perfused
    cvrp_ccpm <- crpf_ccpm + cplsb_ccpm
    cvspf_ccpm <- a_slow_plasma_ccpm / (f_vascular_tissue * v_slow)
    cspf_ccpm <- (a_slow_ccpm / ((1 - f_vascular_tissue) * v_slow)) * fu_plasma / pc_slowly_perfused
    cvsp_ccpm <- cvspf_ccpm + cplsb_ccpm
    cvef_ccpm <- (a_ve_ccpm / v_ve) * fu_plasma / kp_viable_epidermis_ccpm
    cvve_ccpm <- cvef_ccpm + cplsb_ccpm
    cvbf_ccpm <- a_brain_plasma_ccpm / (f_vascular_tissue * v_brain)
    cbf_ccpm <- (a_brain_ccpm / ((1 - f_vascular_tissue) * v_brain)) * fu_plasma / pc_brain_ccpm
    cvb_ccpm <- cvbf_ccpm + cplsb_ccpm
    cvff_ccpm <- a_fat_plasma_ccpm / (f_vascular_tissue * v_fat)
    cff_ccpm <- (a_fat_ccpm / ((1 - f_vascular_tissue) * v_fat)) * fu_plasma / pc_fat_ccpm
    cvf_ccpm <- cvff_ccpm + cplsb_ccpm
    cv_ccpm <- (q_skin * cvve_ccpm + q_brain * cvb_ccpm + q_fat * cvf_ccpm +
      q_slow * cvsp_ccpm + q_rapid * cvrp_ccpm + q_liver * cvl_ccpm) / qc75

    pab_ccpm <- pa_brain_ccpm * v_brain^0.75
    paf_ccpm <- pa_fat_ccpm * v_fat^0.75
    pasp_ccpm <- pa_slow_ccpm * v_slow^0.75
    rmet_liv_ccpm <- clint_hepatic_ccpm * WT * clf_ccpm
    rmet_gi_ccpm <- 0
    rmet_ccpm <- rmet_liv_ccpm + rmet_gi_ccpm
    rinh_ccpm <- qalv * conc_air_cpm * ratio_cis_cpm * inh_on
    rexh_ccpm <- qalv * cpls_ccpm / pc_plasma_air

    d/dt(a_lumen_ccpm) <- -ka_ccpm * a_lumen_ccpm - kfeces_ccpm * a_lumen_ccpm
    d/dt(a_feces_ccpm) <- kfeces_ccpm * a_lumen_ccpm
    d/dt(a_sc_ccpm) <- k_skin_surface_stratum_corneum * dose_dermal_cpm * ratio_cis_cpm * derm_decay - k_stratum_corneum_viable_epidermis * a_sc_ccpm
    d/dt(a_ve_ccpm) <- k_stratum_corneum_viable_epidermis * a_sc_ccpm + q_skin * (cplsf_ccpm - cvef_ccpm)
    d/dt(a_brain_plasma_ccpm) <- q_brain * (cplsf_ccpm - cvbf_ccpm) + pab_ccpm * (cbf_ccpm - cvbf_ccpm)
    d/dt(a_brain_ccpm) <- pab_ccpm * (cvbf_ccpm - cbf_ccpm)
    d/dt(a_fat_plasma_ccpm) <- q_fat * (cplsf_ccpm - cvff_ccpm) + paf_ccpm * (cff_ccpm - cvff_ccpm)
    d/dt(a_fat_ccpm) <- paf_ccpm * (cvff_ccpm - cff_ccpm)
    d/dt(a_slow_plasma_ccpm) <- q_slow * (cplsf_ccpm - cvspf_ccpm) + pasp_ccpm * (cspf_ccpm - cvspf_ccpm)
    d/dt(a_slow_ccpm) <- pasp_ccpm * (cvspf_ccpm - cspf_ccpm)
    d/dt(a_rapid_ccpm) <- q_rapid * (cplsf_ccpm - crpf_ccpm)
    d/dt(a_metabolized_ccpm) <- rmet_ccpm
    d/dt(a_exhaled_ccpm) <- rexh_ccpm
    d/dt(a_plasma_ccpm) <- rinh_ccpm - rexh_ccpm + qc75 * (cv_ccpm - cpls_ccpm) + flnode * ka_ccpm * a_lumen_ccpm
    d/dt(a_liver_ccpm) <- q_liver_art * cplsf_ccpm + q_liver_gi * cgif_ccpm - q_liver * clf_ccpm - rmet_liv_ccpm
    d/dt(a_gut_ccpm) <- q_liver_gi * (cplsf_ccpm - cgif_ccpm) + (1 - flnode) * ka_ccpm * a_lumen_ccpm - rmet_gi_ccpm

    # --- Isomer 4: trans-Cypermethrin (tcpm) ---
    cpls_tcpm <- a_plasma_tcpm / v_pls
    cplsf_tcpm <- cpls_tcpm * fu_plasma
    cplsb_tcpm <- cpls_tcpm * (1 - fu_plasma)
    cgif_tcpm <- (a_gut_tcpm / v_gut) * fu_plasma / pc_gut_tcpm
    clf_tcpm <- (a_liver_tcpm / v_liver) * fu_plasma / pc_liver_tcpm
    cvl_tcpm <- clf_tcpm + cplsb_tcpm
    crpf_tcpm <- (a_rapid_tcpm / v_rapid) * fu_plasma / pc_rapidly_perfused
    cvrp_tcpm <- crpf_tcpm + cplsb_tcpm
    cvspf_tcpm <- a_slow_plasma_tcpm / (f_vascular_tissue * v_slow)
    cspf_tcpm <- (a_slow_tcpm / ((1 - f_vascular_tissue) * v_slow)) * fu_plasma / pc_slowly_perfused
    cvsp_tcpm <- cvspf_tcpm + cplsb_tcpm
    cvef_tcpm <- (a_ve_tcpm / v_ve) * fu_plasma / kp_viable_epidermis_tcpm
    cvve_tcpm <- cvef_tcpm + cplsb_tcpm
    cvbf_tcpm <- a_brain_plasma_tcpm / (f_vascular_tissue * v_brain)
    cbf_tcpm <- (a_brain_tcpm / ((1 - f_vascular_tissue) * v_brain)) * fu_plasma / pc_brain_tcpm
    cvb_tcpm <- cvbf_tcpm + cplsb_tcpm
    cvff_tcpm <- a_fat_plasma_tcpm / (f_vascular_tissue * v_fat)
    cff_tcpm <- (a_fat_tcpm / ((1 - f_vascular_tissue) * v_fat)) * fu_plasma / pc_fat_tcpm
    cvf_tcpm <- cvff_tcpm + cplsb_tcpm
    cv_tcpm <- (q_skin * cvve_tcpm + q_brain * cvb_tcpm + q_fat * cvf_tcpm +
      q_slow * cvsp_tcpm + q_rapid * cvrp_tcpm + q_liver * cvl_tcpm) / qc75

    pab_tcpm <- pa_brain_tcpm * v_brain^0.75
    paf_tcpm <- pa_fat_tcpm * v_fat^0.75
    pasp_tcpm <- pa_slow_tcpm * v_slow^0.75
    rmet_liv_tcpm <- clint_hepatic_tcpm * WT * clf_tcpm
    rmet_gi_tcpm <- 0
    rmet_tcpm <- rmet_liv_tcpm + rmet_gi_tcpm
    rinh_tcpm <- qalv * conc_air_cpm * (1 - ratio_cis_cpm) * inh_on
    rexh_tcpm <- qalv * cpls_tcpm / pc_plasma_air

    d/dt(a_lumen_tcpm) <- -ka_tcpm * a_lumen_tcpm - kfeces_tcpm * a_lumen_tcpm
    d/dt(a_feces_tcpm) <- kfeces_tcpm * a_lumen_tcpm
    d/dt(a_sc_tcpm) <- k_skin_surface_stratum_corneum * dose_dermal_cpm * (1 - ratio_cis_cpm) * derm_decay - k_stratum_corneum_viable_epidermis * a_sc_tcpm
    d/dt(a_ve_tcpm) <- k_stratum_corneum_viable_epidermis * a_sc_tcpm + q_skin * (cplsf_tcpm - cvef_tcpm)
    d/dt(a_brain_plasma_tcpm) <- q_brain * (cplsf_tcpm - cvbf_tcpm) + pab_tcpm * (cbf_tcpm - cvbf_tcpm)
    d/dt(a_brain_tcpm) <- pab_tcpm * (cvbf_tcpm - cbf_tcpm)
    d/dt(a_fat_plasma_tcpm) <- q_fat * (cplsf_tcpm - cvff_tcpm) + paf_tcpm * (cff_tcpm - cvff_tcpm)
    d/dt(a_fat_tcpm) <- paf_tcpm * (cvff_tcpm - cff_tcpm)
    d/dt(a_slow_plasma_tcpm) <- q_slow * (cplsf_tcpm - cvspf_tcpm) + pasp_tcpm * (cspf_tcpm - cvspf_tcpm)
    d/dt(a_slow_tcpm) <- pasp_tcpm * (cvspf_tcpm - cspf_tcpm)
    d/dt(a_rapid_tcpm) <- q_rapid * (cplsf_tcpm - crpf_tcpm)
    d/dt(a_metabolized_tcpm) <- rmet_tcpm
    d/dt(a_exhaled_tcpm) <- rexh_tcpm
    d/dt(a_plasma_tcpm) <- rinh_tcpm - rexh_tcpm + qc75 * (cv_tcpm - cpls_tcpm) + flnode * ka_tcpm * a_lumen_tcpm
    d/dt(a_liver_tcpm) <- q_liver_art * cplsf_tcpm + q_liver_gi * cgif_tcpm - q_liver * clf_tcpm - rmet_liv_tcpm
    d/dt(a_gut_tcpm) <- q_liver_gi * (cplsf_tcpm - cgif_tcpm) + (1 - flnode) * ka_tcpm * a_lumen_tcpm - rmet_gi_tcpm

    # --- Isomer 5: cis-Permethrin (cprm) ---
    cpls_cprm <- a_plasma_cprm / v_pls
    cplsf_cprm <- cpls_cprm * fu_plasma
    cplsb_cprm <- cpls_cprm * (1 - fu_plasma)
    cgif_cprm <- (a_gut_cprm / v_gut) * fu_plasma / pc_gut_cprm
    clf_cprm <- (a_liver_cprm / v_liver) * fu_plasma / pc_liver_cprm
    cvl_cprm <- clf_cprm + cplsb_cprm
    crpf_cprm <- (a_rapid_cprm / v_rapid) * fu_plasma / pc_rapidly_perfused
    cvrp_cprm <- crpf_cprm + cplsb_cprm
    cvspf_cprm <- a_slow_plasma_cprm / (f_vascular_tissue * v_slow)
    cspf_cprm <- (a_slow_cprm / ((1 - f_vascular_tissue) * v_slow)) * fu_plasma / pc_slowly_perfused
    cvsp_cprm <- cvspf_cprm + cplsb_cprm
    cvef_cprm <- (a_ve_cprm / v_ve) * fu_plasma / kp_viable_epidermis_cprm
    cvve_cprm <- cvef_cprm + cplsb_cprm
    cvbf_cprm <- a_brain_plasma_cprm / (f_vascular_tissue * v_brain)
    cbf_cprm <- (a_brain_cprm / ((1 - f_vascular_tissue) * v_brain)) * fu_plasma / pc_brain_cprm
    cvb_cprm <- cvbf_cprm + cplsb_cprm
    cvff_cprm <- a_fat_plasma_cprm / (f_vascular_tissue * v_fat)
    cff_cprm <- (a_fat_cprm / ((1 - f_vascular_tissue) * v_fat)) * fu_plasma / pc_fat_cprm
    cvf_cprm <- cvff_cprm + cplsb_cprm
    cv_cprm <- (q_skin * cvve_cprm + q_brain * cvb_cprm + q_fat * cvf_cprm +
      q_slow * cvsp_cprm + q_rapid * cvrp_cprm + q_liver * cvl_cprm) / qc75

    pab_cprm <- pa_brain_cprm * v_brain^0.75
    paf_cprm <- pa_fat_cprm * v_fat^0.75
    pasp_cprm <- pa_slow_cprm * v_slow^0.75
    rmet_liv_cprm <- clint_hepatic_cprm * WT * clf_cprm
    rmet_gi_cprm <- 0
    rmet_cprm <- rmet_liv_cprm + rmet_gi_cprm
    rinh_cprm <- qalv * conc_air_prm * ratio_cis_prm * inh_on
    rexh_cprm <- qalv * cpls_cprm / pc_plasma_air

    d/dt(a_lumen_cprm) <- -ka_cprm * a_lumen_cprm - kfeces_cprm * a_lumen_cprm
    d/dt(a_feces_cprm) <- kfeces_cprm * a_lumen_cprm
    d/dt(a_sc_cprm) <- k_skin_surface_stratum_corneum * dose_dermal_prm * ratio_cis_prm * derm_decay - k_stratum_corneum_viable_epidermis * a_sc_cprm
    d/dt(a_ve_cprm) <- k_stratum_corneum_viable_epidermis * a_sc_cprm + q_skin * (cplsf_cprm - cvef_cprm)
    d/dt(a_brain_plasma_cprm) <- q_brain * (cplsf_cprm - cvbf_cprm) + pab_cprm * (cbf_cprm - cvbf_cprm)
    d/dt(a_brain_cprm) <- pab_cprm * (cvbf_cprm - cbf_cprm)
    d/dt(a_fat_plasma_cprm) <- q_fat * (cplsf_cprm - cvff_cprm) + paf_cprm * (cff_cprm - cvff_cprm)
    d/dt(a_fat_cprm) <- paf_cprm * (cvff_cprm - cff_cprm)
    d/dt(a_slow_plasma_cprm) <- q_slow * (cplsf_cprm - cvspf_cprm) + pasp_cprm * (cspf_cprm - cvspf_cprm)
    d/dt(a_slow_cprm) <- pasp_cprm * (cvspf_cprm - cspf_cprm)
    d/dt(a_rapid_cprm) <- q_rapid * (cplsf_cprm - crpf_cprm)
    d/dt(a_metabolized_cprm) <- rmet_cprm
    d/dt(a_exhaled_cprm) <- rexh_cprm
    d/dt(a_plasma_cprm) <- rinh_cprm - rexh_cprm + qc75 * (cv_cprm - cpls_cprm) + flnode * ka_cprm * a_lumen_cprm
    d/dt(a_liver_cprm) <- q_liver_art * cplsf_cprm + q_liver_gi * cgif_cprm - q_liver * clf_cprm - rmet_liv_cprm
    d/dt(a_gut_cprm) <- q_liver_gi * (cplsf_cprm - cgif_cprm) + (1 - flnode) * ka_cprm * a_lumen_cprm - rmet_gi_cprm

    # --- Isomer 6: trans-Permethrin (tprm) ---
    cpls_tprm <- a_plasma_tprm / v_pls
    cplsf_tprm <- cpls_tprm * fu_plasma
    cplsb_tprm <- cpls_tprm * (1 - fu_plasma)
    cgif_tprm <- (a_gut_tprm / v_gut) * fu_plasma / pc_gut_tprm
    clf_tprm <- (a_liver_tprm / v_liver) * fu_plasma / pc_liver_tprm
    cvl_tprm <- clf_tprm + cplsb_tprm
    crpf_tprm <- (a_rapid_tprm / v_rapid) * fu_plasma / pc_rapidly_perfused
    cvrp_tprm <- crpf_tprm + cplsb_tprm
    cvspf_tprm <- a_slow_plasma_tprm / (f_vascular_tissue * v_slow)
    cspf_tprm <- (a_slow_tprm / ((1 - f_vascular_tissue) * v_slow)) * fu_plasma / pc_slowly_perfused
    cvsp_tprm <- cvspf_tprm + cplsb_tprm
    cvef_tprm <- (a_ve_tprm / v_ve) * fu_plasma / kp_viable_epidermis_tprm
    cvve_tprm <- cvef_tprm + cplsb_tprm
    cvbf_tprm <- a_brain_plasma_tprm / (f_vascular_tissue * v_brain)
    cbf_tprm <- (a_brain_tprm / ((1 - f_vascular_tissue) * v_brain)) * fu_plasma / pc_brain_tprm
    cvb_tprm <- cvbf_tprm + cplsb_tprm
    cvff_tprm <- a_fat_plasma_tprm / (f_vascular_tissue * v_fat)
    cff_tprm <- (a_fat_tprm / ((1 - f_vascular_tissue) * v_fat)) * fu_plasma / pc_fat_tprm
    cvf_tprm <- cvff_tprm + cplsb_tprm
    cv_tprm <- (q_skin * cvve_tprm + q_brain * cvb_tprm + q_fat * cvf_tprm +
      q_slow * cvsp_tprm + q_rapid * cvrp_tprm + q_liver * cvl_tprm) / qc75

    pab_tprm <- pa_brain_tprm * v_brain^0.75
    paf_tprm <- pa_fat_tprm * v_fat^0.75
    pasp_tprm <- pa_slow_tprm * v_slow^0.75
    rmet_liv_tprm <- clint_hepatic_tprm * WT * clf_tprm
    rmet_gi_tprm <- cl_gut_tprm * WT * cgif_tprm
    rmet_tprm <- rmet_liv_tprm + rmet_gi_tprm
    rinh_tprm <- qalv * conc_air_prm * (1 - ratio_cis_prm) * inh_on
    rexh_tprm <- qalv * cpls_tprm / pc_plasma_air

    d/dt(a_lumen_tprm) <- -ka_tprm * a_lumen_tprm - kfeces_tprm * a_lumen_tprm
    d/dt(a_feces_tprm) <- kfeces_tprm * a_lumen_tprm
    d/dt(a_sc_tprm) <- k_skin_surface_stratum_corneum * dose_dermal_prm * (1 - ratio_cis_prm) * derm_decay - k_stratum_corneum_viable_epidermis * a_sc_tprm
    d/dt(a_ve_tprm) <- k_stratum_corneum_viable_epidermis * a_sc_tprm + q_skin * (cplsf_tprm - cvef_tprm)
    d/dt(a_brain_plasma_tprm) <- q_brain * (cplsf_tprm - cvbf_tprm) + pab_tprm * (cbf_tprm - cvbf_tprm)
    d/dt(a_brain_tprm) <- pab_tprm * (cvbf_tprm - cbf_tprm)
    d/dt(a_fat_plasma_tprm) <- q_fat * (cplsf_tprm - cvff_tprm) + paf_tprm * (cff_tprm - cvff_tprm)
    d/dt(a_fat_tprm) <- paf_tprm * (cvff_tprm - cff_tprm)
    d/dt(a_slow_plasma_tprm) <- q_slow * (cplsf_tprm - cvspf_tprm) + pasp_tprm * (cspf_tprm - cvspf_tprm)
    d/dt(a_slow_tprm) <- pasp_tprm * (cvspf_tprm - cspf_tprm)
    d/dt(a_rapid_tprm) <- q_rapid * (cplsf_tprm - crpf_tprm)
    d/dt(a_metabolized_tprm) <- rmet_tprm
    d/dt(a_exhaled_tprm) <- rexh_tprm
    d/dt(a_plasma_tprm) <- rinh_tprm - rexh_tprm + qc75 * (cv_tprm - cpls_tprm) + flnode * ka_tprm * a_lumen_tprm
    d/dt(a_liver_tprm) <- q_liver_art * cplsf_tprm + q_liver_gi * cgif_tprm - q_liver * clf_tprm - rmet_liv_tprm
    d/dt(a_gut_tprm) <- q_liver_gi * (cplsf_tprm - cgif_tprm) + (1 - flnode) * ka_tprm * a_lumen_tprm - rmet_gi_tprm

    # -------------------------------------------------------------------
    # 4. Five shared urinary metabolite sub-models (mg, ug/h, ug/L).
    #    Matches Dynamics {} lines 948-971 of MCSim/gPYR_pbk.model.
    #    Note on d/dt(a_3pba): gPYR_pbk.model line 958 uses cPM_3PBA (0.37)
    #    for trans-permethrin (rmet_tprm) rather than tPM_3PBA (0.85, Table A3);
    #    this exact executable equation is preserved here and noted in Errata.
    # -------------------------------------------------------------------
    d/dt(a_dbca) <- fmet_dlm_dbca * rmet_dlm * mw_dbca / mw_dlm - kuri_dbca * a_dbca
    d/dt(a_fpba) <- (fmet_ccyf_fpba * rmet_ccyf * mw_fpba / mw_cyf +
      fmet_tcyf_fpba * rmet_tcyf * mw_fpba / mw_cyf) - kuri_fpba * a_fpba
    d/dt(a_3pba) <- (fmet_dlm_3pba * rmet_dlm * mw_3pba / mw_dlm +
      fmet_ccpm_3pba * rmet_ccpm * mw_3pba / mw_cpm +
      fmet_tcpm_3pba * rmet_tcpm * mw_3pba / mw_cpm +
      fmet_cprm_3pba * rmet_cprm * mw_3pba / mw_prm +
      fmet_cprm_3pba * rmet_tprm * mw_3pba / mw_prm) - kuri_3pba * a_3pba
    d/dt(a_dccac) <- (fmet_ccyf_dcca * rmet_ccyf * mw_dcca / mw_cyf +
      fmet_ccpm_dcca * rmet_ccpm * mw_dcca / mw_cpm +
      fmet_cprm_dcca * rmet_cprm * mw_dcca / mw_prm) - kuri_dccac * a_dccac
    d/dt(a_dccat) <- (fmet_tcyf_dcca * rmet_tcyf * mw_dcca / mw_cyf +
      fmet_tcpm_dcca * rmet_tcpm * mw_dcca / mw_cpm +
      fmet_tprm_dcca * rmet_tprm * mw_dcca / mw_prm) - kuri_dccat * a_dccat

    d/dt(a_urine_3pba) <- kuri_3pba * a_3pba
    d/dt(a_urine_fpba) <- kuri_fpba * a_fpba
    d/dt(a_urine_dbca) <- kuri_dbca * a_dbca
    d/dt(a_urine_dccac) <- kuri_dccac * a_dccac
    d/dt(a_urine_dccat) <- kuri_dccat * a_dccat

    # -------------------------------------------------------------------
    # 5. Outputs.
    #    Parent plasma and brain concentrations: mg/L (= ug/mL = 1000 ng/mL).
    #    Cc is arterial plasma concentration of reference compound deltamethrin.
    #    Urinary excretion rates (Rurine_*): ug/h.
    #    Urinary concentrations (Curine_*): ug/L (= ng/mL).
    # -------------------------------------------------------------------
    Cc <- cpls_dlm
    Cplasma_dlm <- cpls_dlm
    Cplasma_ccyf <- cpls_ccyf
    Cplasma_tcyf <- cpls_tcyf
    Cplasma_ccpm <- cpls_ccpm
    Cplasma_tcpm <- cpls_tcpm
    Cplasma_cprm <- cpls_cprm
    Cplasma_tprm <- cpls_tprm

    Cbrain_dlm <- (a_brain_plasma_dlm + a_brain_dlm) / v_brain
    Cbrain_ccyf <- (a_brain_plasma_ccyf + a_brain_ccyf) / v_brain
    Cbrain_tcyf <- (a_brain_plasma_tcyf + a_brain_tcyf) / v_brain
    Cbrain_ccpm <- (a_brain_plasma_ccpm + a_brain_ccpm) / v_brain
    Cbrain_tcpm <- (a_brain_plasma_tcpm + a_brain_tcpm) / v_brain
    Cbrain_cprm <- (a_brain_plasma_cprm + a_brain_cprm) / v_brain
    Cbrain_tprm <- (a_brain_plasma_tprm + a_brain_tprm) / v_brain

    Rurine_3pba <- kuri_3pba * a_3pba * 1000
    Rurine_fpba <- kuri_fpba * a_fpba * 1000
    Rurine_dbca <- kuri_dbca * a_dbca * 1000
    Rurine_dccac <- kuri_dccac * a_dccac * 1000
    Rurine_dccat <- kuri_dccat * a_dccat * 1000

    Curine_3pba <- Rurine_3pba / v_urine
    Curine_fpba <- Rurine_fpba / v_urine
    Curine_dbca <- Rurine_dbca / v_urine
    Curine_dccac <- Rurine_dccac / v_urine
    Curine_dccat <- Rurine_dccat / v_urine

    # Per-isomer mass balance sums (mg; matches ATOT[0-6] in gPYR_pbk.model).

    Amass_dlm <- a_lumen_dlm + a_gut_dlm + a_brain_plasma_dlm + a_sc_dlm + a_ve_dlm +
      a_brain_dlm + a_fat_plasma_dlm + a_fat_dlm + a_slow_plasma_dlm + a_slow_dlm +
      a_rapid_dlm + a_plasma_dlm + a_liver_dlm + a_feces_dlm + a_exhaled_dlm + a_metabolized_dlm
    Amass_ccyf <- a_lumen_ccyf + a_gut_ccyf + a_brain_plasma_ccyf + a_sc_ccyf + a_ve_ccyf +
      a_brain_ccyf + a_fat_plasma_ccyf + a_fat_ccyf + a_slow_plasma_ccyf + a_slow_ccyf +
      a_rapid_ccyf + a_plasma_ccyf + a_liver_ccyf + a_feces_ccyf + a_exhaled_ccyf + a_metabolized_ccyf
    Amass_tcyf <- a_lumen_tcyf + a_gut_tcyf + a_brain_plasma_tcyf + a_sc_tcyf + a_ve_tcyf +
      a_brain_tcyf + a_fat_plasma_tcyf + a_fat_tcyf + a_slow_plasma_tcyf + a_slow_tcyf +
      a_rapid_tcyf + a_plasma_tcyf + a_liver_tcyf + a_feces_tcyf + a_exhaled_tcyf + a_metabolized_tcyf
    Amass_ccpm <- a_lumen_ccpm + a_gut_ccpm + a_brain_plasma_ccpm + a_sc_ccpm + a_ve_ccpm +
      a_brain_ccpm + a_fat_plasma_ccpm + a_fat_ccpm + a_slow_plasma_ccpm + a_slow_ccpm +
      a_rapid_ccpm + a_plasma_ccpm + a_liver_ccpm + a_feces_ccpm + a_exhaled_ccpm + a_metabolized_ccpm
    Amass_tcpm <- a_lumen_tcpm + a_gut_tcpm + a_brain_plasma_tcpm + a_sc_tcpm + a_ve_tcpm +
      a_brain_tcpm + a_fat_plasma_tcpm + a_fat_tcpm + a_slow_plasma_tcpm + a_slow_tcpm +
      a_rapid_tcpm + a_plasma_tcpm + a_liver_tcpm + a_feces_tcpm + a_exhaled_tcpm + a_metabolized_tcpm
    Amass_cprm <- a_lumen_cprm + a_gut_cprm + a_brain_plasma_cprm + a_sc_cprm + a_ve_cprm +
      a_brain_cprm + a_fat_plasma_cprm + a_fat_cprm + a_slow_plasma_cprm + a_slow_cprm +
      a_rapid_cprm + a_plasma_cprm + a_liver_cprm + a_feces_cprm + a_exhaled_cprm + a_metabolized_cprm
    Amass_tprm <- a_lumen_tprm + a_gut_tprm + a_brain_plasma_tprm + a_sc_tprm + a_ve_tprm +
      a_brain_tprm + a_fat_plasma_tprm + a_fat_tprm + a_slow_plasma_tprm + a_slow_tprm +
      a_rapid_tprm + a_plasma_tprm + a_liver_tprm + a_feces_tprm + a_exhaled_tprm + a_metabolized_tprm
  })
}
