Pin_2026_mobocertinib_human <- function() {
  description <- paste(
    "QSP. Human small-intestinal epithelium. Pin 2026 translation of the",
    "mobocertinib toxicity quantified in human small-intestinal organoids to",
    "clinical epithelial injury and diarrhea risk. The four-compartment",
    "crypt-villus epithelium of Gall 2023 (stem, proliferative and",
    "non-proliferative crypt cells, villus cells) with villus-to-crypt",
    "feedback and arrested/dead crypt and villus compartments is driven by",
    "the organoid kill function of mobocertinib (third-generation EGFR tyrosine kinase inhibitor),",
    "evaluated at the free drug concentration in the crypt cells, supplied",
    "as the time-varying covariate CEFFECT (uM). The authors used the",
    "Simcyp-predicted free enterocyte concentration (ileum I, M-ADAM) as the",
    "surrogate, with the free plasma concentration as the alternative; the",
    "PBPK layer is not included. Villus injury drives a nonlinear",
    "multinomial-logistic model of the probability of diarrhea of any grade",
    "and of grade 3 or higher. Deterministic typical-value model (no IIV, no",
    "residual error). Time is in hours."
  )
  reference <- paste(
    "Pin C, Maheshvare M D, Gall L, Hall A, Coen M, Bianco A, Liu S,",
    "Pryde K. (2026). Intestinal Organoid-Based Mathematical Modeling",
    "Predicts Clinical Gastrointestinal Toxicity of Oral Oncology Drugs.",
    "CPT Pharmacometrics Syst Pharmacol 15(5):e70256.",
    "doi:10.1002/psp4.70256.",
    "Model code deposited as Supporting Information Data S2 and at BioModels",
    "(MODEL2212120003)."
  )
  vignette <- "Pin_2026_intestinal_organoid_gi_toxicity"

  paper_specific_compartments <- c(
    "stem",
    "prolif",
    "nonprolif",
    "villus",
    "carr",
    "cdead",
    "varr",
    "vdead"
  )
  paper_specific_parameters <- c(
    "c50arrest",
    "c50kill",
    "hillarrest",
    "hillkill",
    "karrest",
    "r_inj",
    "inj50_0",
    "inj50_2",
    "kdetach_dead",
    "pow_crypt_villus_crowding",
    "n_stem_ss",
    "n_proliferative_ss",
    "n_nonproliferative_ss"
  )

  units <- list(
    time = "h",
    dosing = "n/a (the crypt free drug exposure is supplied externally via the time-varying covariate CEFFECT; the model has no dosing compartment)",
    concentration = "uM for CEFFECT; cells (one-dimensional crypt-villus strip) for the epithelial states"
  )

  covariateData <- list(
    CEFFECT = list(
      description = "Time-varying free mobocertinib concentration in the proliferative crypt cells, the site of action of the kill (and arrest) functions.",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Not measurable directly. Pin 2026 bounded it by two surrogates",
        "predicted with Simcyp V24 for the clinical regimen: the free",
        "enterocyte concentration in the ileum I segment (M-ADAM), the",
        "preferred surrogate, and the free plasma concentration. Supply the",
        "profile at each record and interpolate linearly. The paper's",
        "symbol is Drug."
      ),
      source_name = "Drug"
    )
  )

  compartmentData <- list(
    stem = list(analyte = "crypt stem cells", units = "cells", specimen = "tissue", verified = TRUE),
    prolif = list(
      analyte = "proliferative crypt progenitor cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    nonprolif = list(
      analyte = "non-proliferative (differentiated) crypt cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    villus = list(analyte = "healthy villus epithelial cells", units = "cells", specimen = "tissue", verified = TRUE),
    carr = list(analyte = "drug-arrested crypt cells", units = "cells", specimen = "tissue", verified = TRUE),
    cdead = list(analyte = "dead crypt cells", units = "cells", specimen = "tissue", verified = TRUE),
    varr = list(analyte = "drug-arrested villus cells", units = "cells", specimen = "tissue", verified = TRUE),
    vdead = list(analyte = "dead villus cells", units = "cells", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human (small-intestinal epithelium)",
    n_subjects = "Typical-value translational model; not fitted to individual patients. The diarrhea sub-model was fitted to 13 published clinical-study arms of the six drugs (Pin 2026 Table 2).",
    n_studies = 11L,
    disease_state = "Patients with non-small cell lung cancer",
    dose_range = "Simulated clinical regimen: 120 mg and 160 mg orally once daily",
    regions = "Translational (human small-intestine parameters from the literature; clinical diarrhea incidences from published trials)",
    notes = paste(
      "Clinical comparator for mobocertinib: 290 (120 mg) and 179 (160 mg) patients [Table 2, ref 41].",
      "The epithelial cell-dynamics parameters are human small-intestine",
      "literature values shared by all six Pin 2026 human models; the kill",
      "function is the mobocertinib hSIO estimate (Pin_2026_mobocertinib_organoid)",
      "carried over unchanged. The diarrhea sub-model was fitted once (SAS",
      "NLMIXED, binomial) to the diarrhea counts of all 13 arms."
    )
  )

  ini({
    # Human epithelial cell dynamics. Values from the authors' deposited
    # MATLAB code (Data S2, GI_human_Integr_Abema.m), which reproduces the
    # Table 2 villus injury; Table S3 prints a different set (see vignette).
    kgrow_stem <- fixed(log(2) / (21 / 12 * 29.7))
    label("Stem-cell proliferation rate lambda_S (1/h)") # Table S3 and deposited code: ln(2)/(21/12 x 29.7)
    kgrow_proliferative <- fixed(log(2) / 29.7)
    label("Proliferative-cell proliferation rate lambda_P (1/h)") # Table S3 and deposited code: ln(2)/29.7
    kdetach_dead <- fixed(log(2) / 12)
    label("Detachment rate of dead cells tau_Dead (1/h)") # deposited code tau_A = log(2)/12 (Table S3 prints 1/12)
    gain_feedback_villus <- fixed(3.41394)
    label("Villus-to-crypt proliferation feedback strength gamma (unitless)") # deposited code gamma = 3.41394 (Table S3 prints 5.31)
    pow_crypt_villus_crowding <- fixed(1.468566)
    label("Crypt-to-villus transfer shape coefficient m (unitless)") # deposited code m = 1.468566 (Table S3 prints 1.46)
    n_stem_ss <- fixed(2)
    label("Steady-state stem-cell number s_ss (cells)") # deposited code S_ss = 2 (Table S3 prints 4)
    n_proliferative_ss <- fixed(19.446)
    label("Steady-state proliferative-progenitor number p_ss (cells)") # deposited code P_ss = 19.446 (Table S3 prints 17.446)
    n_nonproliferative_ss <- fixed(11.154)
    label("Steady-state non-proliferative crypt-cell number d_ss (cells)") # Table S3 and deposited code: 11.154
    n_villus_ss <- fixed(4 * 32.6)
    label("Steady-state villus-cell number v_ss (cells)") # Table S3 and deposited code: 4 x 32.6

    # Mobocertinib toxicity function -- hSIO estimates (Table 1, Mobocertinib
    # column) carried unchanged into the human model.
    karrest <- fixed(0)
    label("Maximal drug-induced cell-cycle arrest k_arrest (unitless)") # Table 1, Mobocertinib column: 0
    c50arrest <- fixed(1)
    label("Free drug concentration for half-maximal arrest C_50arrest (uM)") # inactive while k_arrest = 0; value 1 is the deposited-code placeholder (GI_human_Integr_Abema.m), not reported in Table 1
    hillarrest <- fixed(1)
    label("Hill coefficient of the arrest function (unitless)") # inactive while k_arrest = 0; deposited-code placeholder 1
    kkill <- fixed(2.05)
    label("Maximal drug-induced killing of proliferative cells k_kill (unitless)") # Table 1, Mobocertinib column: 2.05
    c50kill <- fixed(0.0162)
    label("Free drug concentration for half-maximal killing C_50kill (uM)") # Table 1, Mobocertinib column: 0.0162
    hillkill <- fixed(1)
    label("Hill coefficient of the kill function (unitless)") # Table 1: 1, assumed

    # Probability of diarrhea (Eqs E16-E17). Estimates from the SAS NLMIXED
    # output in the Supporting Information, which match the deposited code
    # and reproduce Table 2; Table S3 prints different values.
    logite0_diarrhea_grade0 <- 1.7535
    label("Logit intercept of grade-0 (no) diarrhea g_0 (unitless)") # Supporting Information SAS 'Parameter Estimates': g0 = 1.7535 (Table S3 prints 2.94)
    logite0_diarrhea_grade2 <- 6.2109
    label("Logit intercept of grade <= 2 diarrhea g_2 (unitless)") # SAS 'Parameter Estimates': g12 = 6.2109 (Table S3 prints 7.047)
    r_inj <- -5.1074
    label("Slope of the diarrhea logits on the injury Hill term r (unitless)") # SAS 'Parameter Estimates': r_inj = -5.1074 (Table S3 prints -5.56)
    inj50_0 <- 0.4818
    label("Villus injury at half-maximal grade-0 Hill term I_0 (fraction)") # SAS 'Parameter Estimates': Dam0_50 = 0.4818 (Table S3 prints 0.2627)
    inj50_2 <- 0.3998
    label("Villus injury at half-maximal grade <= 2 Hill term I_2 (fraction)") # SAS 'Parameter Estimates': Dam12_50 = 0.3998 (Table S3 prints 0.22)
    hill_inj <- fixed(5)
    label("Hill coefficient of the injury terms h (unitless)") # Table S3 and SAS code: hill = 5, fixed
  })
  model({
    # Steady-state-derived transfer and shedding rates (Table S3).
    delta_sp <- kgrow_stem
    delta_pd <- kgrow_proliferative * (1 + gain_feedback_villus / 2) + delta_sp * n_stem_ss / n_proliferative_ss
    delta_dv <- delta_pd * n_proliferative_ss / n_nonproliferative_ss
    tau_v <- delta_dv * n_nonproliferative_ss / n_villus_ss

    # Drug-induced arrest and killing of proliferative cells (Eqs 5-6).
    farrest <- karrest * CEFFECT^hillarrest / (CEFFECT^hillarrest + c50arrest^hillarrest)
    fkill <- kkill * CEFFECT^hillkill / (CEFFECT^hillkill + c50kill^hillkill)

    # Villus-to-crypt feedback and crypt-to-villus crowding. The crowding term
    # follows the deposited code; Eq E15 prints the arrested and dead cells in
    # the numerator instead (see vignette).
    feedback <- gain_feedback_villus * n_villus_ss / (n_villus_ss + villus)
    crowd <- ((stem + prolif + nonprolif) / (n_stem_ss + n_proliferative_ss + n_nonproliferative_ss + carr + cdead))^pow_crypt_villus_crowding

    # Epithelial cell dynamics (Eqs E7-E14).
    d/dt(stem) <- kgrow_stem * stem * (1 - farrest - fkill) - delta_sp * stem * stem / n_stem_ss
    d/dt(prolif) <- delta_sp * stem * stem / n_stem_ss +
      kgrow_proliferative * prolif * (1 + feedback - farrest - fkill) - delta_pd * prolif
    d/dt(nonprolif) <- delta_pd * prolif - delta_dv * nonprolif * crowd
    d/dt(villus) <- delta_dv * nonprolif * crowd - tau_v * villus
    d/dt(carr) <- farrest * (kgrow_stem * stem + kgrow_proliferative * prolif) - delta_dv * carr * crowd
    d/dt(cdead) <- fkill * (kgrow_stem * stem + kgrow_proliferative * prolif) -
      delta_dv * cdead * crowd - kdetach_dead * cdead
    d/dt(varr) <- delta_dv * carr * crowd - tau_v * varr
    d/dt(vdead) <- delta_dv * cdead * crowd - tau_v * vdead - kdetach_dead * vdead

    stem(0) <- n_stem_ss
    prolif(0) <- n_proliferative_ss
    nonprolif(0) <- n_nonproliferative_ss
    villus(0) <- n_villus_ss

    # Villus injury, the fraction of missing villus cells (Eq E16).
    injury <- max(0, min(1, 1 - (villus + varr + vdead) / n_villus_ss))

    # Cumulative-logit diarrhea model (Eq E17): P(grade <= k) for k = 0, 2.
    hill0 <- injury^hill_inj / (injury^hill_inj + inj50_0^hill_inj)
    hill2 <- injury^hill_inj / (injury^hill_inj + inj50_2^hill_inj)
    prob_diarrhea <- 1 - expit(logite0_diarrhea_grade0 + r_inj * hill0)
    prob_diarrhea_grade3 <- 1 - expit(logite0_diarrhea_grade2 + r_inj * hill2)
  })
}
