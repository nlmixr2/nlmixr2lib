Raimundez_2020_cetuximab_qsp <- function() {
  description <- paste(
    "QSP. In vitro (MKN1 and Hs746T human gastric cancer cell lines).",
    "Mechanistic mass-action model of EGFR, mutant-MET (MMET), RAS-ERK and",
    "PI3K-AKT signalling under EGF stimulation and cetuximab treatment",
    "(Raimundez 2020, selected model M5 of the combined MKN1 + Hs746T fit).",
    "Twenty-two ODE states carry relative abundances of receptor species",
    "(free, ligand- or cetuximab-bound, dimerised, phosphorylated,",
    "endosomal), MMET homo- and EGFR:MMET heterodimers, MET-inhibitor",
    "complexes, active RAS, pERK, wild-type and mutant pPI3K and pAKT;",
    "RAS, ERK, PI3K and AKT totals are conserved. EGF (ng/mL), cetuximab",
    "(ug/mL) and a MET inhibitor (nM) enter as per-condition covariates.",
    "The cell line (CELLLINE_HS746T) switches on MMET and wild-type PI3K",
    "(MKN1 carries mutant PI3K p.E545K) and applies the cell-line log fold",
    "changes in EGFR synthesis and receptor turnover; the culture medium",
    "(MEDIUM_STARVATION) changes synthesis and total-protein levels. siRNA",
    "knockdown scales EGFR or MMET synthesis. The initial condition is the",
    "unstimulated steady state: simulate a pre-equilibration period with",
    "the stimuli at 0 before switching them on. Deterministic: no IIV; the",
    "western-blot scaling factors and per-blot noise are observation",
    "parameters of the fit and are not part of the model.",
    sep = " "
  )
  reference <- paste(
    "Raimundez E, Keller S, Zwingenberger G, Ebert K, Hug S, Theis FJ,",
    "Maier D, Luber B, Hasenauer J (2020). Model-based analysis of response",
    "and resistance factors of cetuximab treatment in gastric cancer cell",
    "lines. PLoS Comput Biol 16(3):e1007147. doi:10.1371/journal.pcbi.1007147.",
    "PMCID: PMC7067490. Reactions are S1 Text Section 3; parameter classes",
    "and priors are S1 Text Section 5, S1 and S2 Tables. The paper prints no",
    "parameter values; they come from the authors' code deposit (Zenodo,",
    "doi:10.5281/zenodo.2908234, CC-BY 4.0): the d2d model definitions",
    "model_NoCrossTalk_ALL.def / model_NoCrossTalk_METinhib.def and the",
    "best M5 parameter vector (CombinedModel/Results/20180916T022822_...",
    "_NEW_1, loaded by every prediction script of the paper).",
    sep = " "
  )
  vignette <- "Raimundez_2020_cetuximab_qsp"

  units <- list(
    time = "min",
    concentration = "relative abundance (unitless); EGF ng/mL, cetuximab ug/mL and MET inhibitor nM as inputs",
    dosing = "n/a (no dosing events; EGF, cetuximab and the MET inhibitor enter as per-condition concentration covariates)"
  )

  # The reaction constants belong to this paper's own network and to no
  # other model. xi_<rate> is the deposit's multiplier that scales an EGFR
  # rate to its MMET analogue (or wild-type to mutant PI3K); the totals are
  # the conserved pools, fixed to 1 at the reference cell line and medium.
  paper_specific_parameters <- c(
    "kdim_egf_egfr",
    "kphos_egf_egfr",
    "krec_endosome_egf_pegfr",
    "kdim_mmet",
    "xi_kdim_mmet",
    "kphos_mmet",
    "xi_kphos_mmet",
    "xi_kint_pmmet_dimer",
    "xi_krec_endosome_pmmet_dimer",
    "xi_kdeg_endosome_pmmet_dimer",
    "kdim_egfr_mmet",
    "xi_kdim_egfr_mmet",
    "kphos_egfr_mmet",
    "xi_kphos_egfr_mmet",
    "xi_kint_pegfr_pmmet",
    "xi_krec_endosome_pegfr_pmmet",
    "xi_kdeg_endosome_pegfr_pmmet",
    "xi_kact_ras_pegfr_pmmet",
    "xi_kact_ras_pmmet_dimer",
    "xi_kact_pi3k_pegfr_pmmet",
    "xi_kact_pi3k_pmmet_dimer",
    "xi_kinact_mpi3k",
    "ras_total",
    "erk_total",
    "pi3k_total",
    "mpi3k_total",
    "akt_total"
  )

  # Signalling species in relative abundance, not drug amounts, so none map
  # onto a canonical PK compartment role. Names follow the register's order:
  # place before species ("endosome_" for the internalised, endocytic-vesicle
  # forms) and the partners of a complex in alphabetical order. "p" marks the
  # phosphorylated (active) form, "dimer" a homodimer of the complex named.
  paper_specific_compartments <- c(
    "egfr",
    "cet_egfr",
    "egf_egfr",
    "egf_egfr_dimer",
    "egf_pegfr_dimer",
    "endosome_egf_pegfr_dimer",
    "mmet",
    "metinh_mmet",
    "mmet_dimer",
    "pmmet_dimer",
    "endosome_pmmet_dimer",
    "metinh_mmet_mmet",
    "metinh_mmet_dimer",
    "egfr_mmet",
    "pegfr_pmmet",
    "endosome_pegfr_pmmet",
    "egfr_metinh_mmet",
    "ras_gtp",
    "perk",
    "ppi3k",
    "pmpi3k",
    "pakt",
    "egfr_total",
    "pegfr_total",
    "mmet_total",
    "pmmet_total"
  )

  compartmentData <- list(
    egfr = list(analyte = "free membrane EGFR", units = "unitless", specimen = "not applicable", verified = TRUE),
    cet_egfr = list(
      analyte = "cetuximab-bound EGFR (EGFR:CET)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfr = list(
      analyte = "EGF-bound EGFR monomer (EGFR:EGF)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_egfr_dimer = list(
      analyte = "EGF-bound EGFR homodimer ((EGFR:EGF)2)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    egf_pegfr_dimer = list(
      analyte = "phosphorylated EGF-bound EGFR homodimer ((pEGFR:EGF)2)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    endosome_egf_pegfr_dimer = list(
      analyte = "internalised (endocytic-vesicle) (pEGFR:EGF)2",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    mmet = list(
      analyte = "free mutant MET (MMET, p.L982_D1028del)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    metinh_mmet = list(
      analyte = "MET-inhibitor-bound MMET monomer",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    mmet_dimer = list(
      analyte = "MMET homodimer (MMET2)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    pmmet_dimer = list(
      analyte = "phosphorylated MMET homodimer (pMMET2)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    endosome_pmmet_dimer = list(
      analyte = "internalised (endocytic-vesicle) pMMET2",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    metinh_mmet_mmet = list(
      analyte = "MMET homodimer carrying one inhibitor (MMET2:inhibitor)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    metinh_mmet_dimer = list(
      analyte = "homodimer of inhibitor-bound MMET ((MMET:inhibitor)2)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    egfr_mmet = list(
      analyte = "EGFR:MMET heterodimer",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    pegfr_pmmet = list(
      analyte = "phosphorylated EGFR:MMET heterodimer (pMMET:pEGFR)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    endosome_pegfr_pmmet = list(
      analyte = "internalised (endocytic-vesicle) pMMET:pEGFR",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    egfr_metinh_mmet = list(
      analyte = "EGFR:MMET:inhibitor complex",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    ras_gtp = list(analyte = "active GTP-bound RAS", units = "unitless", specimen = "not applicable", verified = TRUE),
    perk = list(
      analyte = "phosphorylated ERK (pMAPK)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    ppi3k = list(
      analyte = "phosphorylated wild-type PI3K",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    pmpi3k = list(
      analyte = "phosphorylated mutant PI3K (p.E545K)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    pakt = list(analyte = "phosphorylated AKT", units = "unitless", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    CONC_EGF_NGML = list(
      description = "Epidermal growth factor (EGF) concentration added to the culture medium",
      units = "ng/mL",
      type = "continuous",
      notes = paste(
        "Per-condition input, 0 during pre-equilibration and constant after",
        "stimulation. Converted to nM inside the model as 0.161 nM per ng/mL",
        "(the d2d input 'EGF = 0.161 * EGF_level'). The experiments used 5,",
        "30 or 100 ng/mL. Reference: 0 (no EGF).",
        sep = " "
      ),
      source_name = "EGF_level"
    ),
    CONC_CETUXIMAB_UGML = list(
      description = "Cetuximab concentration added to the culture medium",
      units = "ug/mL",
      type = "continuous",
      notes = paste(
        "Per-condition input, 0 during pre-equilibration and constant after",
        "treatment starts. Converted to nM inside the model as 6.86 nM per",
        "ug/mL (the d2d input 'CET = 6.86 * CET_level'). The experiments used",
        "0.05, 0.1, 1, 10 or 50 ug/mL. Reference: 0 (no cetuximab).",
        sep = " "
      ),
      source_name = "CET_level"
    ),
    CONC_KRC00715_NM = list(
      description = "MET inhibitor (KRC-00715) concentration added to the culture medium",
      units = "nM",
      type = "continuous",
      notes = paste(
        "Per-condition input of the generic MET-inhibitor species of the",
        "model, used for the KRC-00715 validation of Fig 5C (8, 40, 200 and",
        "1000 nM, from Park 2016). Enters the binding reactions directly,",
        "with kd_metinh_mmet in the same units. No calibration data carried",
        "an inhibitor. Reference: 0 (no inhibitor).",
        sep = " "
      ),
      source_name = "METinh_level"
    ),
    CELLLINE_HS746T = list(
      description = "Cell line indicator: 1 = Hs746T (cetuximab non-responder), 0 = MKN1 (cetuximab responder)",
      units = "(binary)",
      type = "binary",
      reference_category = "MKN1 (0)",
      notes = paste(
        "Hs746T expresses mutant MET (p.L982_D1028del, MMET) and wild-type",
        "PI3K; MKN1 expresses mutant PI3K (p.E545K) and no MMET. The d2d",
        "inputs HS746T and MKN1 are this indicator and its complement. In",
        "model M5 the Hs746T log fold changes act on EGFR synthesis and",
        "receptor turnover (endocytosis, recycling, endosomal and membrane",
        "degradation), plus near-zero effects on the RAS, ERK and AKT totals.",
        sep = " "
      ),
      source_name = "HS746T"
    ),
    MEDIUM_STARVATION = list(
      description = "Culture medium indicator: 1 = starvation medium (HM), 0 = full (rich) medium (FM)",
      units = "(binary)",
      type = "binary",
      reference_category = "full medium (0)",
      notes = paste(
        "The paper's 'starvation culture media (HM)' versus 'rich/full",
        "culture media (FM)'. Only expression levels differ between media",
        "(Methods): EGFR and MMET synthesis and the RAS, ERK, PI3K, mutant",
        "PI3K and AKT totals.",
        sep = " "
      ),
      source_name = "hunger_medium"
    ),
    SYNTH_FRAC_EGFR = list(
      description = "EGFR synthesis relative to control (siRNA knockdown fraction remaining)",
      units = "(fraction)",
      type = "continuous",
      notes = paste(
        "Multiplies the EGFR synthesis rate for the EGFR-silencing",
        "experiments in MKN1 (Fig 6D-E); the paper set it to the measured",
        "EGFR reduction after siRNA in the untreated condition. Applies during",
        "pre-equilibration too. Reference: 1 (no knockdown).",
        sep = " "
      ),
      source_name = "relative_ksyn_EGFR"
    ),
    SYNTH_FRAC_MMET = list(
      description = "Mutant MET synthesis relative to control (siRNA knockdown fraction remaining)",
      units = "(fraction)",
      type = "continuous",
      notes = paste(
        "Multiplies the MMET synthesis rate for the MET-silencing",
        "experiments in Hs746T (Fig 6B-C); the paper set it to the measured",
        "MMET reduction after siRNA in the untreated condition. Applies during",
        "pre-equilibration too. Reference: 1 (no knockdown).",
        sep = " "
      ),
      source_name = "relative_ksyn_MET"
    )
  )

  population <- list(
    species = "in vitro (MKN1 and Hs746T human gastric cancer cell lines)",
    disease_state = "Gastric cancer; MKN1 = cetuximab responder, Hs746T = cetuximab non-responder",
    notes = paste(
      "No organism-level population. Calibrated jointly to 303 (MKN1) and",
      "312 (Hs746T) quantitative immunoblot data points (time and dose",
      "responses of EGFR, pEGFR, pERK and pAKT; MMET in Hs746T) after 0.05",
      "to 50 ug/mL cetuximab and/or 5 to 100 ng/mL EGF in full and starvation",
      "media. Maximum-likelihood fit by multi-start local optimisation in",
      "Data2Dynamics (MATLAB); model M5 (cell-line differences in receptor",
      "turnover only) was selected by AIC among eight candidates.",
      "Deterministic: no between-experiment variability is estimated.",
      sep = " "
    )
  )

  ini({
    # All values are the best M5 fit (Zenodo deposit). The fit worked on
    # log10 parameters; each value is written as 10^(log10 estimate) so the
    # printed digits can be checked against the deposit. The cell-line and
    # medium effects are natural-log fold changes (exp() in the d2d model).
    # All fixed: one published parameter set, used for simulation.
    # EGFR module: synthesis, membrane turnover, ligand and cetuximab binding
    ksyn_egfr <- fixed(1); label("EGFR synthesis rate, MKN1 full medium (scale anchor) (1/min)") # M5 fit ar.p 'ksyn_EGFR__MKN1_fm' = 0 (log10), not estimated
    kdeg_membrane <- fixed(10^(-2.645855523)); label("Basal membrane turnover rate of EGFR, MMET and their complexes, MKN1 (1/min)") # M5 fit ar.p 'kdeg_membran__MKN1' = -2.645855523 (log10)
    kon_cet_egfr <- fixed(10^(-0.2322417951)); label("Cetuximab-EGFR association rate constant (1/(nM*min))") # M5 fit ar.p 'kbin_EGFR_CET' = -0.2322417951 (log10)
    kd_cet_egfr <- fixed(10^(-0.6614442108)); label("Cetuximab-EGFR equilibrium dissociation constant (nM)") # M5 fit ar.p 'KD_EGFR_CET' = -0.6614442108 (log10)
    kon_egf_egfr <- fixed(10^(0.9476969528)); label("EGF-EGFR association rate constant (1/(nM*min))") # M5 fit ar.p 'kbin_EGFR_EGF' = 0.9476969528 (log10)
    kd_egf_egfr <- fixed(10^(-0.4922580119)); label("EGF-EGFR equilibrium dissociation constant (nM)") # M5 fit ar.p 'KD_EGFR_EGF' = -0.4922580119 (log10)
    kdim_egf_egfr <- fixed(10^(-1.484878347)); label("EGFR:EGF homodimerisation rate constant (1/min)") # M5 fit ar.p 'kdim_EGFR_EGF' = -1.484878347 (log10)
    kphos_egf_egfr <- fixed(10^(0.1280922123)); label("(EGFR:EGF)2 auto-phosphorylation rate constant (1/min)") # M5 fit ar.p 'kpho_EGFR_EGF' = 0.1280922123 (log10)
    kint_egf_pegfr <- fixed(10^(-0.1267927775)); label("(pEGFR:EGF)2 endocytosis rate constant, MKN1 (1/min)") # M5 fit ar.p 'kimp_pEGFR_EGF_2__MKN1' = -0.1267927775 (log10)
    krec_endosome_egf_pegfr <- fixed(10^(-0.1239225263)); label("Endosomal (pEGFR:EGF)2 recycling rate constant, MKN1 (1/min)") # M5 fit ar.p 'kexp_pEGFR_EGF_2_i__MKN1' = -0.1239225263 (log10)
    kdeg_endosome_egf_pegfr <- fixed(10^(-1.175159662)); label("Endosomal (pEGFR:EGF)2 lysosomal degradation rate constant, MKN1 (1/min)") # M5 fit ar.p 'kdeg_pEGFR_EGF_2_i__MKN1' = -1.175159662 (log10)
    # MMET module (Hs746T only): synthesis, inhibitor binding, dimerisation
    ksyn_mmet <- fixed(10^(-1.58339411)); label("Mutant MET synthesis rate, Hs746T full medium (1/min)") # M5 fit ar.p 'ksyn_MMET__HS746T_fm' = -1.58339411 (log10)
    kon_metinh_mmet <- fixed(10^(-1.504852566)); label("MET inhibitor-MMET association rate constant (1/(nM*min))") # M5 fit ar.p 'kdim_MMETinh' = -1.504852566 (log10)
    kdim_mmet <- fixed(10^(-4.331595243)); label("MMET homodimerisation base rate constant (1/min)") # M5 fit ar.p 'kdim_MMET' = -4.331595243 (log10)
    xi_kdim_mmet <- fixed(10^(-0.2659827064)); label("Multiplier on the MMET homodimerisation rate (unitless)") # M5 fit ar.p 'xi_kdim_MMET' = -0.2659827064 (log10)
    kphos_mmet <- fixed(10^(1.973113624)); label("MMET2 phosphorylation base rate constant (1/min)") # M5 fit ar.p 'kpho_MMET' = 1.973113624 (log10)
    xi_kphos_mmet <- fixed(10^(-0.5024508544)); label("Multiplier on the MMET2 phosphorylation rate (unitless)") # M5 fit ar.p 'xi_kpho_MMET' = -0.5024508544 (log10)
    xi_kint_pmmet_dimer <- fixed(10^(-1.204882601)); label("pMMET2 endocytosis relative to (pEGFR:EGF)2 (unitless)") # M5 fit ar.p 'xi_kimp_pMMET_2' = -1.204882601 (log10)
    xi_krec_endosome_pmmet_dimer <- fixed(10^(0.1579891192)); label("Endosomal pMMET2 recycling relative to (pEGFR:EGF)2 (unitless)") # M5 fit ar.p 'xi_kexp_pMMET_2_i' = 0.1579891192 (log10)
    xi_kdeg_endosome_pmmet_dimer <- fixed(10^(-0.1653335875)); label("Endosomal pMMET2 degradation relative to (pEGFR:EGF)2 (unitless)") # M5 fit ar.p 'xi_kdeg_pMMET_2_i' = -0.1653335875 (log10)
    # EGFR:MMET heterodimer module (Hs746T only)
    kdim_egfr_mmet <- fixed(10^(-2.73826002)); label("EGFR:MMET heterodimerisation base rate constant (1/min)") # M5 fit ar.p 'kdim_MMET_EGFR' = -2.73826002 (log10)
    xi_kdim_egfr_mmet <- fixed(10^(0.0002613374662)); label("Multiplier on the EGFR:MMET heterodimerisation rate (unitless)") # M5 fit ar.p 'xi_kdim_MMET_EGFR' = 0.0002613374662 (log10)
    kphos_egfr_mmet <- fixed(10^(0.6886956851)); label("MMET:EGFR phosphorylation base rate constant (1/min)") # M5 fit ar.p 'kpho_MMET_EGFR' = 0.6886956851 (log10)
    xi_kphos_egfr_mmet <- fixed(10^(-1.157167665)); label("Multiplier on the MMET:EGFR phosphorylation rate (unitless)") # M5 fit ar.p 'xi_kpho_MMET_EGFR' = -1.157167665 (log10)
    xi_kint_pegfr_pmmet <- fixed(10^(-2.105349476)); label("pMMET:pEGFR endocytosis relative to (pEGFR:EGF)2 (unitless)") # M5 fit ar.p 'xi_kimp_pMMET_pEGFR' = -2.105349476 (log10)
    xi_krec_endosome_pegfr_pmmet <- fixed(10^(-0.5270095886)); label("Endosomal pMMET:pEGFR recycling relative to (pEGFR:EGF)2 (unitless)") # M5 fit ar.p 'xi_kexp_pMMET_pEGFR_i' = -0.5270095886 (log10)
    xi_kdeg_endosome_pegfr_pmmet <- fixed(10^(0.5316998306)); label("Endosomal pMMET:pEGFR degradation relative to (pEGFR:EGF)2 (unitless)") # M5 fit ar.p 'xi_kdeg_pMMET_pEGFR_i' = 0.5316998306 (log10)
    # RAS-MAPK module
    kact_ras_basal <- fixed(10^(-3.668387795)); label("Basal RAS activation rate constant (1/min)") # M5 fit ar.p 'ka_RAS__basal__MKN1' = -3.668387795 (log10)
    kact_ras_pegfr <- fixed(10^(-4.833037821)); label("(pEGFR:EGF)2-induced RAS activation rate constant (1/min)") # M5 fit ar.p 'ka_RAS__pEGFR_EGF_2__MKN1' = -4.833037821 (log10)
    xi_kact_ras_pegfr_pmmet <- fixed(10^(-0.5970386723)); label("pMMET:pEGFR-induced RAS activation relative to (pEGFR:EGF)2 (unitless)") # M5 fit ar.p 'xi_ka_RAS_pMMET_pEGFR' = -0.5970386723 (log10)
    xi_kact_ras_pmmet_dimer <- fixed(10^(-0.39327808)); label("pMMET2-induced RAS activation relative to (pEGFR:EGF)2 (unitless)") # M5 fit ar.p 'xi_ka_RAS_pMMET_2' = -0.39327808 (log10)
    kinact_ras <- fixed(10^(-0.4854808662)); label("RAS-GTP inactivation (GTPase) rate constant (1/min)") # M5 fit ar.p 'ki_RAS__MKN1' = -0.4854808662 (log10)
    kact_erk <- fixed(10^(3)); label("RAS-GTP-dependent ERK phosphorylation rate constant (1/min)") # M5 fit ar.p 'ka_MAPK__MKN1' = 3 (log10)
    kinact_erk <- fixed(10^(0.3377555444)); label("pERK dephosphorylation rate constant (1/min)") # M5 fit ar.p 'ki_MAPK' = 0.3377555444 (log10)
    # PI3K-AKT module
    kact_pi3k_basal <- fixed(10^(-3.394200079)); label("Basal PI3K (and mutant PI3K) activation rate constant (1/min)") # M5 fit ar.p 'ka_PI3K__basal' = -3.394200079 (log10)
    kact_pi3k_pegfr <- fixed(10^(-2.718194391)); label("(pEGFR:EGF)2-induced PI3K activation rate constant (1/min)") # M5 fit ar.p 'ka_PI3K__pEGFR_EGF_2' = -2.718194391 (log10)
    xi_kact_pi3k_pegfr_pmmet <- fixed(10^(-0.1166109636)); label("pMMET:pEGFR-induced PI3K activation relative to (pEGFR:EGF)2 (unitless)") # M5 fit ar.p 'xi_ka_PI3K_pMMET_pEGFR' = -0.1166109636 (log10)
    xi_kact_pi3k_pmmet_dimer <- fixed(10^(2.258236528)); label("pMMET2-induced PI3K activation relative to (pEGFR:EGF)2 (unitless)") # M5 fit ar.p 'xi_ka_PI3K_pMMET_2' = 2.258236528 (log10)
    kinact_pi3k <- fixed(10^(0.1483873442)); label("Wild-type pPI3K inactivation rate constant (1/min)") # M5 fit ar.p 'ki_PI3K__MKN1' = 0.1483873442 (log10)
    xi_kinact_mpi3k <- fixed(10^(-2.575284893)); label("Mutant (p.E545K) pPI3K inactivation relative to wild type (unitless)") # M5 fit ar.p 'xi_ki_MPI3K' = -2.575284893 (log10)
    kact_akt <- fixed(10^(2.234147217)); label("pPI3K-dependent AKT phosphorylation rate constant (1/min)") # M5 fit ar.p 'ka_AKT__MKN1' = 2.234147217 (log10)
    kinact_akt <- fixed(10^(0.9686427896)); label("pAKT dephosphorylation rate constant (1/min)") # M5 fit ar.p 'ki_AKT__MKN1' = 0.9686427896 (log10)
    # Conserved totals (relative abundance; reference MKN1 full medium, PI3K: Hs746T full medium)
    ras_total <- fixed(1); label("Total RAS, MKN1 full medium (reference) (unitless)") # M5 fit ar.p 'RAStotal__MKN1_fm' = 0 (log10), not estimated
    erk_total <- fixed(1); label("Total ERK, MKN1 full medium (reference) (unitless)") # M5 fit ar.p 'MAPKtotal__MKN1_fm' = 0 (log10), not estimated
    pi3k_total <- fixed(1); label("Total wild-type PI3K, Hs746T full medium (reference) (unitless)") # M5 fit ar.p 'PI3Ktotal__HS746T_fm' = 0 (log10), not estimated
    mpi3k_total <- fixed(1); label("Total mutant PI3K, MKN1 full medium (reference) (unitless)") # M5 fit ar.p 'MPI3Ktotal__MKN1_fm' = 0 (log10), not estimated
    akt_total <- fixed(1); label("Total AKT, MKN1 full medium (reference) (unitless)") # M5 fit ar.p 'AKTtotal__MKN1_fm' = 0 (log10), not estimated
    # Cell-line effects: natural-log fold change Hs746T vs MKN1, theta_Hs746T = exp(cov) * theta_MKN1
    cov_hs746t_ksyn_egfr <- fixed(-3); label("Log fold change in EGFR synthesis, Hs746T vs MKN1 (unitless)") # M5 fit ar.p 'd_ksyn_EGFR__MKN1_2_HS746T' = -3 (natural log, exp() in the d2d model)
    cov_hs746t_kdeg_membrane <- fixed(-0.5853211678); label("Log fold change in membrane turnover, Hs746T vs MKN1 (unitless)") # M5 fit ar.p 'd_kdeg_membran__MKN1_2_HS746T' = -0.5853211678 (natural log, exp() in the d2d model)
    cov_hs746t_kint_egf_pegfr <- fixed(-1.743283465); label("Log fold change in receptor endocytosis, Hs746T vs MKN1 (unitless)") # M5 fit ar.p 'd_kimp_pEGFR_EGF_2__MKN1_2_HS746T' = -1.743283465 (natural log, exp() in the d2d model)
    cov_hs746t_krec_endosome_egf_pegfr <- fixed(-0.252094132); label("Log fold change in receptor recycling, Hs746T vs MKN1 (unitless)") # M5 fit ar.p 'd_kexp_pEGFR_EGF_2_i__MKN1_2_HS746T' = -0.252094132 (natural log, exp() in the d2d model)
    cov_hs746t_kdeg_endosome_egf_pegfr <- fixed(2.989536263); label("Log fold change in endosomal degradation, Hs746T vs MKN1 (unitless)") # M5 fit ar.p 'd_kdeg_pEGFR_EGF_2_i__MKN1_2_HS746T' = 2.989536263 (natural log, exp() in the d2d model)
    cov_hs746t_ras_total <- fixed(-1.192827608e-07); label("Log fold change in total RAS, Hs746T vs MKN1 (unitless)") # M5 fit ar.p 'd_RAStotal__MKN1_2_HS746T' = -1.192827608e-07 (natural log, exp() in the d2d model)
    cov_hs746t_erk_total <- fixed(2.028279914e-07); label("Log fold change in total ERK, Hs746T vs MKN1 (unitless)") # M5 fit ar.p 'd_MAPKtotal__MKN1_2_HS746T' = 2.028279914e-07 (natural log, exp() in the d2d model)
    cov_hs746t_akt_total <- fixed(1.509448041e-06); label("Log fold change in total AKT, Hs746T vs MKN1 (unitless)") # M5 fit ar.p 'd_AKTtotal__MKN1_2_HS746T' = 1.509448041e-06 (natural log, exp() in the d2d model)
    # Culture-medium effects: natural-log fold change starvation vs full medium
    cov_medium_starvation_ksyn_egfr <- fixed(-0.08881346715); label("Log fold change in EGFR synthesis, starvation vs full medium (unitless)") # M5 fit ar.p 'd_ksyn_EGFR__fm_2_hm' = -0.08881346715 (natural log, exp() in the d2d model)
    cov_medium_starvation_ksyn_mmet <- fixed(-0.5314101904); label("Log fold change in MMET synthesis, starvation vs full medium (unitless)") # M5 fit ar.p 'd_ksyn_MMET__fm_2_hm' = -0.5314101904 (natural log, exp() in the d2d model)
    cov_medium_starvation_ras_total <- fixed(-0.5390408591); label("Log fold change in total RAS, starvation vs full medium (unitless)") # M5 fit ar.p 'd_RAStotal__fm_2_hm' = -0.5390408591 (natural log, exp() in the d2d model)
    cov_medium_starvation_erk_total <- fixed(0.4282367067); label("Log fold change in total ERK, starvation vs full medium (unitless)") # M5 fit ar.p 'd_MAPKtotal__fm_2_hm' = 0.4282367067 (natural log, exp() in the d2d model)
    cov_medium_starvation_pi3k_total <- fixed(-0.2367161692); label("Log fold change in total wild-type PI3K, starvation vs full medium (unitless)") # M5 fit ar.p 'd_PI3Ktotal__fm_2_hm' = -0.2367161692 (natural log, exp() in the d2d model)
    cov_medium_starvation_mpi3k_total <- fixed(-1.479340605); label("Log fold change in total mutant PI3K, starvation vs full medium (unitless)") # M5 fit ar.p 'd_MPI3Ktotal__fm_2_hm' = -1.479340605 (natural log, exp() in the d2d model)
    cov_medium_starvation_akt_total <- fixed(0.8329157118); label("Log fold change in total AKT, starvation vs full medium (unitless)") # M5 fit ar.p 'd_AKTtotal__fm_2_hm' = 0.8329157118 (natural log, exp() in the d2d model)
    # MET inhibitor (validation only; no calibration data carried an inhibitor)
    kd_metinh_mmet <- fixed(100); label("MET inhibitor-MMET equilibrium dissociation constant (nM)") # plotValidation_MMET_inhibition.m sets ar.p 'KD_METinh' = 2 (log10) before simulating Fig 5C; the M5 vector holds -1.377403664, fitted to no data
  })

  model({
    # ===================================================================
    # Inputs (d2d INPUTS block). Stimuli are step inputs from the time they
    # are applied; unit conversions to nM are the authors' constants.
    # ===================================================================
    egf <- 0.161 * CONC_EGF_NGML
    cet <- 6.86 * CONC_CETUXIMAB_UGML
    metinh <- CONC_KRC00715_NM

    hs746t <- CELLLINE_HS746T
    mkn1 <- 1 - CELLLINE_HS746T
    starvation <- MEDIUM_STARVATION

    # Cell-line and medium specific values: theta * exp(effect * indicator).
    # MMET is synthesised only in Hs746T, wild-type PI3K only in Hs746T and
    # mutant PI3K only in MKN1.
    ksyn_egfr_i <- ksyn_egfr * exp(cov_medium_starvation_ksyn_egfr * starvation + cov_hs746t_ksyn_egfr * hs746t) * SYNTH_FRAC_EGFR
    ksyn_mmet_i <- ksyn_mmet * hs746t * exp(cov_medium_starvation_ksyn_mmet * starvation) * SYNTH_FRAC_MMET
    ras_total_i <- ras_total * exp(cov_medium_starvation_ras_total * starvation + cov_hs746t_ras_total * hs746t)
    erk_total_i <- erk_total * exp(cov_medium_starvation_erk_total * starvation + cov_hs746t_erk_total * hs746t)
    pi3k_total_i <- pi3k_total * hs746t * exp(cov_medium_starvation_pi3k_total * starvation)
    mpi3k_total_i <- mpi3k_total * mkn1 * exp(cov_medium_starvation_mpi3k_total * starvation)
    akt_total_i <- akt_total * exp(cov_medium_starvation_akt_total * starvation + cov_hs746t_akt_total * hs746t)
    kint_egf_pegfr_i <- kint_egf_pegfr * exp(cov_hs746t_kint_egf_pegfr * hs746t)
    kdeg_endosome_egf_pegfr_i <- kdeg_endosome_egf_pegfr * exp(cov_hs746t_kdeg_endosome_egf_pegfr * hs746t)
    kdeg_membrane_i <- kdeg_membrane * exp(cov_hs746t_kdeg_membrane * hs746t)
    krec_endosome_egf_pegfr_i <- krec_endosome_egf_pegfr * exp(cov_hs746t_krec_endosome_egf_pegfr * hs746t)

    # ===================================================================
    # Reaction fluxes, mass action (model_NoCrossTalk_METinhib.def, in its
    # order; S1 Text Section 3 reactions R1-R67). v39 and v40 are the two
    # reactions the MET-inhibitor definition adds; with no inhibitor they
    # are zero and the system is the fitted model_NoCrossTalk_ALL.def.
    # ===================================================================
    v1 <- ksyn_egfr_i
    v2 <- kdeg_membrane_i * egfr
    v3 <- kon_cet_egfr * egfr * cet
    v4 <- kon_cet_egfr * kd_cet_egfr * cet_egfr
    v5 <- kdeg_membrane_i * cet_egfr
    v6 <- kon_egf_egfr * egfr * egf
    v7 <- kon_egf_egfr * kd_egf_egfr * egf_egfr
    v8 <- kdim_egf_egfr * egf_egfr^2
    v9 <- kphos_egf_egfr * egf_egfr_dimer
    v10 <- kint_egf_pegfr_i * egf_pegfr_dimer
    v11 <- krec_endosome_egf_pegfr_i * endosome_egf_pegfr_dimer
    v12 <- kdeg_membrane_i * egf_egfr
    v13 <- kdeg_membrane_i * egf_egfr_dimer
    v14 <- kdeg_endosome_egf_pegfr_i * endosome_egf_pegfr_dimer
    v15 <- ksyn_mmet_i
    v16 <- kdeg_membrane_i * mmet
    v17 <- kon_metinh_mmet * mmet * metinh
    v18 <- kon_metinh_mmet * kd_metinh_mmet * metinh_mmet
    v19 <- kdeg_membrane_i * metinh_mmet
    v20 <- kdim_mmet * xi_kdim_mmet * mmet^2
    v21 <- kphos_mmet * xi_kphos_mmet * mmet_dimer
    v22 <- kint_egf_pegfr_i * xi_kint_pmmet_dimer * pmmet_dimer
    v23 <- krec_endosome_egf_pegfr_i * xi_krec_endosome_pmmet_dimer * endosome_pmmet_dimer
    v24 <- kdeg_membrane_i * mmet_dimer
    v25 <- kdeg_endosome_egf_pegfr_i * xi_kdeg_endosome_pmmet_dimer * endosome_pmmet_dimer
    v26 <- kdim_mmet * xi_kdim_mmet * mmet * metinh_mmet
    v27 <- kdim_mmet * xi_kdim_mmet * metinh_mmet^2
    v28 <- kon_metinh_mmet * mmet_dimer * metinh
    v29 <- kon_metinh_mmet * metinh_mmet_mmet * metinh
    v30 <- kdeg_membrane_i * metinh_mmet_mmet
    v31 <- kdeg_membrane_i * metinh_mmet_dimer
    v32 <- kdim_egfr_mmet * xi_kdim_egfr_mmet * mmet * egfr
    v33 <- kphos_egfr_mmet * xi_kphos_egfr_mmet * egfr_mmet
    v34 <- kint_egf_pegfr_i * xi_kint_pegfr_pmmet * pegfr_pmmet
    v35 <- krec_endosome_egf_pegfr_i * xi_krec_endosome_pegfr_pmmet * endosome_pegfr_pmmet
    v36 <- kdeg_endosome_egf_pegfr_i * xi_kdeg_endosome_pegfr_pmmet * endosome_pegfr_pmmet
    v37 <- kdeg_membrane_i * egfr_mmet
    v38 <- kdim_egfr_mmet * xi_kdim_egfr_mmet * metinh_mmet * egfr
    v39 <- kdim_egfr_mmet * xi_kdim_egfr_mmet * metinh * egfr_mmet
    v40 <- kdeg_membrane_i * egfr_metinh_mmet
    v41 <- kact_ras_basal * (ras_total_i - ras_gtp)
    v42 <- kact_ras_pegfr * egf_pegfr_dimer * (ras_total_i - ras_gtp)
    v43 <- kact_ras_pegfr * endosome_egf_pegfr_dimer * (ras_total_i - ras_gtp)
    v44 <- kact_ras_pegfr * xi_kact_ras_pegfr_pmmet * pegfr_pmmet * (ras_total_i - ras_gtp)
    v45 <- kact_ras_pegfr * xi_kact_ras_pegfr_pmmet * endosome_pegfr_pmmet * (ras_total_i - ras_gtp)
    v46 <- kact_ras_pegfr * xi_kact_ras_pmmet_dimer * pmmet_dimer * (ras_total_i - ras_gtp)
    v47 <- kact_ras_pegfr * xi_kact_ras_pmmet_dimer * endosome_pmmet_dimer * (ras_total_i - ras_gtp)
    v48 <- kinact_ras * ras_gtp
    v49 <- kact_erk * ras_gtp * (erk_total_i - perk)
    v50 <- kinact_erk * perk
    v51 <- kact_pi3k_basal * (pi3k_total_i - ppi3k)
    v52 <- kact_pi3k_pegfr * egf_pegfr_dimer * (pi3k_total_i - ppi3k)
    v53 <- kact_pi3k_pegfr * endosome_egf_pegfr_dimer * (pi3k_total_i - ppi3k)
    v54 <- kact_pi3k_pegfr * xi_kact_pi3k_pegfr_pmmet * pegfr_pmmet * (pi3k_total_i - ppi3k)
    v55 <- kact_pi3k_pegfr * xi_kact_pi3k_pegfr_pmmet * endosome_pegfr_pmmet * (pi3k_total_i - ppi3k)
    v56 <- kact_pi3k_pegfr * xi_kact_pi3k_pmmet_dimer * pmmet_dimer * (pi3k_total_i - ppi3k)
    v57 <- kact_pi3k_pegfr * xi_kact_pi3k_pmmet_dimer * endosome_pmmet_dimer * (pi3k_total_i - ppi3k)
    v58 <- kinact_pi3k * ppi3k
    v59 <- kact_pi3k_basal * (mpi3k_total_i - pmpi3k)
    v60 <- kact_pi3k_pegfr * egf_pegfr_dimer * (mpi3k_total_i - pmpi3k)
    v61 <- kact_pi3k_pegfr * endosome_egf_pegfr_dimer * (mpi3k_total_i - pmpi3k)
    v62 <- kact_pi3k_pegfr * xi_kact_pi3k_pegfr_pmmet * pegfr_pmmet * (mpi3k_total_i - pmpi3k)
    v63 <- kact_pi3k_pegfr * xi_kact_pi3k_pegfr_pmmet * endosome_pegfr_pmmet * (mpi3k_total_i - pmpi3k)
    v64 <- kact_pi3k_pegfr * xi_kact_pi3k_pmmet_dimer * pmmet_dimer * (mpi3k_total_i - pmpi3k)
    v65 <- kact_pi3k_pegfr * xi_kact_pi3k_pmmet_dimer * endosome_pmmet_dimer * (mpi3k_total_i - pmpi3k)
    v66 <- kinact_pi3k * xi_kinact_mpi3k * pmpi3k
    v67 <- kact_akt * ppi3k * (akt_total_i - pakt)
    v68 <- kact_akt * pmpi3k * (akt_total_i - pakt)
    v69 <- kinact_akt * pakt

    # ODEs: net stoichiometry of the fluxes above.
    d/dt(egfr) <- v1 - v2 - v3 + v4 - v6 + v7 + 2 * v11 - v32 + v35 - v38
    d/dt(cet_egfr) <- v3 - v4 - v5
    d/dt(egf_egfr) <- v6 - v7 - 2 * v8 - v12
    d/dt(egf_egfr_dimer) <- v8 - v9 - v13
    d/dt(egf_pegfr_dimer) <- v9 - v10
    d/dt(endosome_egf_pegfr_dimer) <- v10 - v11 - v14
    d/dt(mmet) <- v15 - v16 - v17 + v18 - 2 * v20 + 2 * v23 - v26 - v32 + v35
    d/dt(metinh_mmet) <- v17 - v18 - v19 - v26 - 2 * v27 - v38
    d/dt(mmet_dimer) <- v20 - v21 - v24 - v28
    d/dt(pmmet_dimer) <- v21 - v22
    d/dt(endosome_pmmet_dimer) <- v22 - v23 - v25
    d/dt(metinh_mmet_mmet) <- v26 + v28 - v29 - v30
    d/dt(metinh_mmet_dimer) <- v27 + v29 - v31
    d/dt(egfr_mmet) <- v32 - v33 - v37 - v39
    d/dt(pegfr_pmmet) <- v33 - v34
    d/dt(endosome_pegfr_pmmet) <- v34 - v35 - v36
    d/dt(egfr_metinh_mmet) <- v38 + v39 - v40
    d/dt(ras_gtp) <- v41 + v42 + v43 + v44 + v45 + v46 + v47 - v48
    d/dt(perk) <- v49 - v50
    d/dt(ppi3k) <- v51 + v52 + v53 + v54 + v55 + v56 + v57 - v58
    d/dt(pmpi3k) <- v59 + v60 + v61 + v62 + v63 + v64 + v65 - v66
    d/dt(pakt) <- v67 + v68 - v69

    # The paper's initial condition is the unstimulated steady state of each
    # cell line and medium. Starting receptors at synthesis / membrane
    # turnover shortens the pre-equilibration; the event table must still
    # hold the stimuli at 0 long enough to reach steady state.
    egfr(0) <- ksyn_egfr_i / kdeg_membrane_i
    mmet(0) <- ksyn_mmet_i / kdeg_membrane_i

    # ===================================================================
    # Observables (d2d DERIVED block), in relative abundance. The fit mapped
    # each onto a blot by a per-experiment scaling factor; perk and pakt
    # are the pMAPK_abs and pAKT_abs readouts.
    # ===================================================================
    egfr_total <- egfr + cet_egfr + egf_egfr + 2 * egf_egfr_dimer + 2 * egf_pegfr_dimer + 2 * endosome_egf_pegfr_dimer + egfr_mmet + pegfr_pmmet + endosome_pegfr_pmmet + egfr_metinh_mmet
    pegfr_total <- 2 * egf_pegfr_dimer + 2 * endosome_egf_pegfr_dimer + pegfr_pmmet + endosome_pegfr_pmmet
    mmet_total <- mmet + 2 * mmet_dimer + 2 * pmmet_dimer + 2 * endosome_pmmet_dimer + metinh_mmet + 2 * metinh_mmet_dimer + 2 * metinh_mmet_mmet + egfr_mmet + pegfr_pmmet + endosome_pegfr_pmmet + egfr_metinh_mmet
    pmmet_total <- 2 * pmmet_dimer + 2 * endosome_pmmet_dimer + pegfr_pmmet + endosome_pegfr_pmmet
  })
}
