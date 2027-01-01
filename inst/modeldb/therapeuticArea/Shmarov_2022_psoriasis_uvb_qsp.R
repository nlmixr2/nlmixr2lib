Shmarov_2022_psoriasis_uvb_qsp <- function() {
  description <- paste(
    "QSP. Bistable 10-ODE model of human epidermis and plaque psoriasis",
    "(Shmarov 2022): proliferating keratinocytes (stem and transit-amplifying",
    "cells), differentiating keratinocytes, dendritic cells, T cells, apoptotic",
    "cells, IL-17/22, IL-23, TNF-alpha and keratinocyte growth factors, with a",
    "healthy (non-lesional) and a psoriatic (lesional) stable steady state",
    "separated by an unstable transition state. An exogenous dendritic-cell",
    "activation stimulus (STIM_DC_CELLSDAY) drives psoriasis onset and flares;",
    "narrow-band UVB phototherapy (STIM_UVB_JCM2, J/cm^2 held for 24 h after",
    "each session) adds apoptosis of stem, transit-amplifying, dendritic and T",
    "cells proportional to dose x patient-specific UVB sensitivity (uvbs) x",
    "excess over the healthy density. The PASI output rescales total cell",
    "density, T cells and differentiating cells to [0, 1] between the healthy",
    "and psoriatic states and multiplies by the baseline PASI (PASI_BL).",
    "Deterministic: no IIV or residual error; uvbs is the single per-patient",
    "parameter the authors estimated (median 0.24 across 94 patients).",
    "Initial states are the psoriatic steady state.",
    sep = " "
  )
  reference <- paste(
    "Shmarov F, Smith GR, Weatherhead SC, Reynolds NJ, Zuliani P (2022).",
    "Individualised computational modelling of immune mediated disease onset,",
    "flare and clearance in psoriasis. PLoS Comput Biol 18(9):e1010267.",
    "doi:10.1371/journal.pcbi.1010267. PMID: 36178923. PMCID: PMC9524682.",
    "Model equations (1)-(9), Table 1 (parameters), Table 2 and S1 Text",
    "Section A (steady states); reaction structure checked against the",
    "authors' SBML model psor_v8_4.xml in https://github.com/pzuliani/psoriasis",
    "(commit ec6f706).",
    sep = " "
  )
  vignette <- "Shmarov_2022_psoriasis_uvb_qsp"

  paper_specific_compartments <- c(
    "stem_cells",
    "ta_cells",
    "differentiating_cells",
    "dendritic_cells",
    "il17_22",
    "t_cells",
    "growth_factor",
    "apoptotic_cells",
    "il23"
  )

  paper_specific_parameters <- c(
    "sc2ta",
    "k_density_limit_stem_cells",
    "k_density_limit_ta_cells",
    "k_density_limit_differentiating_cells",
    "ddesq",
    "abase",
    "dcact",
    "il172",
    "il1720",
    "il232",
    "il2320",
    "tnf20",
    "sc2gf",
    "ta2gf",
    "pow_density_limit"
  )

  units <- list(
    time = "day",
    dosing = "none (UVB and the immune stimulus enter as covariate columns)",
    concentration = "cells/mm^2 (cell species); arbitrary units (cytokines, growth factors); PASI score (pasi)"
  )

  covariateData <- list(
    STIM_UVB_JCM2 = list(
      description = paste(
        "Narrow-band UVB phototherapy radiant exposure of the session in",
        "progress (J/cm^2). Carries the session's dose for the 24 h after",
        "each irradiation and 0 at all other times (the authors' SBML",
        "switches uv_dose on at the session time and off 0.99999 day later).",
        sep = " "
      ),
      units = "J/cm^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying; build the event table with a record at each session",
        "time carrying the dose and a record 1 day later carrying 0, and",
        "solve with the default covsInterpolation = 'locf'. Multiplies",
        "uvbs * (X - X_H) in the apoptosis terms of stem, transit-amplifying,",
        "dendritic and T cells (Eq. 3).",
        sep = " "
      ),
      source_name = "uvbdose (paper Eq. 3); uv_dose (SBML)"
    ),
    STIM_DC_CELLSDAY = list(
      description = paste(
        "Exogenous immune stimulus added to the basal dendritic-cell",
        "activation rate dcact (cells/day per mm^2 epidermis). Non-zero",
        "for the duration of the stimulus and 0 otherwise.",
        sep = " "
      ),
      units = "cells/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying. Psoriasis onset (Section 2.1.2, Fig 3): a constant",
        "dcstim for tau_stim days, e.g. 6000 for 7 days (fast onset) or 2000",
        "for 4 days (slow onset). Flares (Section 2.4): a constant dcstim_i",
        "lasting 7 days, fitted in [0, 6000].",
        sep = " "
      ),
      source_name = "dcstim (paper Section 2.1.2); dc_stim (SBML)"
    ),
    PASI_BL = list(
      description = "Baseline (pre-treatment) PASI score of the patient.",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Multiplies the rescaled severity C*[0,1] to give the PASI output",
        "(Eq. 9, Psi* = C*[0,1] * PASI0). Time-fixed.",
        sep = " "
      ),
      source_name = "PASI0 (paper Eq. 9); PASI_PRE_TREATMENT (authors' data)"
    )
  )

  compartmentData <- list(
    stem_cells = list(
      analyte = "epidermal keratinocyte stem cells (SC)",
      units = "cells/mm^2",
      specimen = "tissue",
      verified = TRUE
    ),
    ta_cells = list(
      analyte = "transit-amplifying keratinocytes (TA)",
      units = "cells/mm^2",
      specimen = "tissue",
      verified = TRUE
    ),
    differentiating_cells = list(
      analyte = "differentiating keratinocytes (D)",
      units = "cells/mm^2",
      specimen = "tissue",
      verified = TRUE
    ),
    dendritic_cells = list(
      analyte = "activated dendritic cells (DC)",
      units = "cells/mm^2",
      specimen = "tissue",
      verified = TRUE
    ),
    il17_22 = list(analyte = "interleukin-17/22 (IL17/22)", units = "a.u.", specimen = "tissue", verified = TRUE),
    t_cells = list(analyte = "activated T cells (T)", units = "cells/mm^2", specimen = "tissue", verified = TRUE),
    growth_factor = list(
      analyte = "keratinocyte-derived growth factors (GF)",
      units = "a.u.",
      specimen = "tissue",
      verified = TRUE
    ),
    apoptotic_cells = list(analyte = "apoptotic cells (A)", units = "cells/mm^2", specimen = "tissue", verified = TRUE),
    tnf = list(analyte = "tumour necrosis factor alpha (TNF)", units = "a.u.", specimen = "tissue", verified = TRUE),
    il23 = list(analyte = "interleukin-23 (IL23)", units = "a.u.", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 94L,
    n_studies = 1L,
    disease_state = paste(
      "Mild to moderate plaque psoriasis receiving whole-body narrow-band",
      "UVB phototherapy three times weekly.",
      sep = " "
    ),
    dose_range = paste(
      "Narrow-band UVB sessions 3 times weekly (median 24 doses), graduated",
      "dose increments; the illustrative regime of Fig 2 ramps from 0.7 to",
      "3.427 J/cm^2 over 30 sessions.",
      sep = " "
    ),
    regions = "United Kingdom (Royal Victoria Infirmary, Newcastle upon Tyne)",
    notes = paste(
      "Structural parameters (Table 1) are taken or inferred from the",
      "literature and were not fitted to the cohort. The prospective cohort",
      "of 94 patients (weekly PASI, median 7 readings; UVB doses; relapse",
      "follow-up up to 18 months; dataset described in ref. 43 of the paper)",
      "was used only to estimate each patient's UVB sensitivity uvbs by",
      "exhaustive search over [0, 1] (median 0.24, IQR 0.16-0.34) and, for",
      "flares, weekly 7-day immune stimuli. No demographic table is reported.",
      sep = " "
    )
  )

  ini({
    # All structural values are fixed literature-derived constants (Table 1);
    # none was estimated from the cohort. Units per Table 1.
    kgrow_stem_cells <- fixed(0.0017635); label("SC production rate constant per arbitrary cytokine unit (1/day)") # Table 1 'sc2' = 0.0017635
    sc2ta <- fixed(0.0015415); label("TA production rate constant by SC per arbitrary cytokine unit (1/day)") # Table 1 'sc2ta' = 0.0015415
    k_density_limit_stem_cells <- fixed(1.8135e-05); label("Proliferation-limiting factor for SC, printed as d^-p (mm^2/(cells*day))") # Table 1 'sc20' = 1.8135e-05
    kgrow_ta_cells <- fixed(0.0017562); label("TA production rate constant per arbitrary cytokine unit (1/day)") # Table 1 'ta2' = 0.0017562
    k_density_limit_ta_cells <- fixed(3.7321e-06); label("Proliferation-limiting factor for TA, printed as d^-p (mm^2/(cells*day))") # Table 1 'ta20' = 3.7321e-06
    kprod_differentiating_cells <- fixed(0.0018063); label("Differentiation rate constant per arbitrary cytokine unit (1/day)") # Table 1 'ta2d' = 0.0018063
    k_density_limit_differentiating_cells <- fixed(5.05e-07); label("Differentiation-limiting factor, printed as d^-p (mm^2/(cells*day))") # Table 1 'd20' = 5.05e-07
    ddesq <- fixed(0.0047529); label("Desquamation rate constant (1/day)") # Table 1 'ddesq' = 0.0047529
    abase <- fixed(0.0036); label("Basal apoptosis rate (1/day)") # Table 1 'abase' = 0.0036
    kdeg_apoptotic_cells <- fixed(36); label("Degradation rate of apoptotic cells (1/day)") # Table 1 'a20' = 36
    vmax_dendritic_activation <- fixed(6000); label("Maximum GF-driven activation rate of DC per mm^2 (cells/day)") # Table 1 'dcvm' = 6000
    kd_dendritic_activation <- fixed(3e12); label("Dissociation constant in the Hill term for DC, GF arbitrary units to the power n (unitless)") # Table 1 'dckp' = 3 x 10^12 (SBML t_kp = 3000000000000)
    dcact <- fixed(1880); label("Basal activation rate of DC per mm^2 (cells/day)") # Table 1 'dcact' = 1880
    hill_dc <- fixed(4); label("Hill coefficient for GF-driven DC activation (unitless)") # Table 1 'n' = 4
    kdeath_dendritic_cells <- fixed(1.51); label("Deactivation rate constant of DC (1/day)") # Table 1 'dc20' = 1.51
    kprod_t_cells <- fixed(55); label("T-cell activation rate constant per arbitrary IL-23 unit (cells/day)") # Table 1 't2' = 55
    kdeath_t_cells <- fixed(1.51); label("T-cell deactivation rate constant (1/day)") # Table 1 't20' = 1.51
    il172 <- fixed(0.5); label("IL-17/22 production rate constant by T cells, arbitrary units per cell (1/(cells*day))") # Table 1 'il172' = 0.5
    il1720 <- fixed(36.5); label("IL-17/22 degradation rate constant (1/day)") # Table 1 'il1720' = 36.5
    il232 <- fixed(1); label("IL-23 production rate constant by DC, arbitrary units per cell (1/(cells*day))") # Table 1 'il232' = 1
    il2320 <- fixed(36.5); label("IL-23 degradation rate constant (1/day)") # Table 1 'il2320' = 36.5
    kprod_tnf <- fixed(0.5); label("TNF production rate constant by T cells, arbitrary units per cell (1/(cells*day))") # Table 1 'tnf2' = 0.5
    tnf20 <- fixed(36.5); label("TNF degradation rate constant (1/day)") # Table 1 'tnf20' = 36.5
    sc2gf <- fixed(1); label("GF production rate constant by SC, arbitrary units per cell (1/(cells*day))") # Table 1 'sc2gf' = 1
    ta2gf <- fixed(1); label("GF production rate constant by TA, arbitrary units per cell (1/(cells*day))") # Table 1 'ta2gf' = 1
    kdeg_growth_factor <- fixed(36.5); label("GF degradation rate constant (1/day)") # Table 1 'gf20' = 36.5
    pow_density_limit <- fixed(2); label("Growth-limiting exponent on keratinocyte density (unitless)") # Table 1 'p' = 2; Section 2.1.3
    # Patient-specific UVB sensitivity: estimated per patient by grid search,
    # not as a population parameter. Default is the cohort median.
    slope_apoptosis_uvb <- 0.24; label("UVB sensitivity, printed as J^-1 d^-1 (cm^2/(J*day))") # Section 3.3: 'median 0.24 and IQR range [0.16, 0.34]'
  })
  model({
    # Healthy steady-state densities X_H (cells/mm^2) used in the UVB
    # apoptosis terms; values as run in the authors' SBML (sc_min, ta_min,
    # dc_min, t_min), i.e. Table 2 'Healthy' rounded.
    sc_healthy <- 3947.21
    ta_healthy <- 22224.4
    dc_healthy <- 1563.06
    t_healthy <- 1556.09

    # Cytokine drive of keratinocyte proliferation and differentiation
    cytokine <- il17_22 + tnf

    # UVB-induced apoptosis rate per unit excess density (1/day); the SBML
    # routes these fluxes, like basal apoptosis, into apoptotic_cells.
    uvb_rate <- STIM_UVB_JCM2 * slope_apoptosis_uvb
    apo_sc <- uvb_rate * (stem_cells - sc_healthy) + abase * stem_cells
    apo_ta <- uvb_rate * (ta_cells - ta_healthy) + abase * ta_cells
    apo_dc <- uvb_rate * (dendritic_cells - dc_healthy) + abase * dendritic_cells
    apo_t <- uvb_rate * (t_cells - t_healthy) + abase * t_cells
    apo_d <- abase * differentiating_cells

    # Eq. (1)/(3)
    d/dt(stem_cells) <- kgrow_stem_cells * cytokine * stem_cells - k_density_limit_stem_cells * stem_cells^pow_density_limit - apo_sc
    d/dt(ta_cells) <- cytokine * (sc2ta * stem_cells + kgrow_ta_cells * ta_cells) - k_density_limit_ta_cells * ta_cells^pow_density_limit - apo_ta
    d/dt(differentiating_cells) <- kprod_differentiating_cells * cytokine * ta_cells - k_density_limit_differentiating_cells * differentiating_cells^pow_density_limit -
      apo_d - ddesq * differentiating_cells
    d/dt(dendritic_cells) <- vmax_dendritic_activation * growth_factor^hill_dc / (kd_dendritic_activation + growth_factor^hill_dc) +
      dcact + STIM_DC_CELLSDAY - kdeath_dendritic_cells * dendritic_cells - apo_dc
    d/dt(il17_22) <- il172 * t_cells - il1720 * il17_22
    d/dt(t_cells) <- kprod_t_cells * il23 - kdeath_t_cells * t_cells - apo_t
    d/dt(growth_factor) <- sc2gf * stem_cells + ta2gf * ta_cells - kdeg_growth_factor * growth_factor
    d/dt(apoptotic_cells) <- apo_sc + apo_ta + apo_d + apo_dc + apo_t - kdeg_apoptotic_cells * apoptotic_cells
    d/dt(tnf) <- kprod_tnf * t_cells - tnf20 * tnf
    d/dt(il23) <- il232 * dendritic_cells - il2320 * il23

    # Psoriatic (lesional) steady state, S1 Text Section A, group 3
    stem_cells(0) <- 12544.22751851258
    ta_cells(0) <- 70349.63537915527
    differentiating_cells(0) <- 173504.1395710201
    dendritic_cells(0) <- 4804.398597448669
    il17_22(0) <- 65.52014914891787
    t_cells(0) <- 4782.970887871005
    growth_factor(0) <- 2271.064736922396
    apoptotic_cells(0) <- 26.59853719540063
    tnf(0) <- 65.52014914891788
    il23(0) <- 131.6273588342101

    # Total cell density, Eq. (6) (cells/mm^2)
    cells_total <- stem_cells + ta_cells + differentiating_cells + t_cells + dendritic_cells + apoptotic_cells

    # Rescaling to [0, 1] between the healthy and psoriatic states, Eq. (7)
    # with Sind = Sery = Sdesq = 1; bounds as run in the SBML (totC_min,
    # totC_max, t_min, t_max, d_min, d_max), i.e. Table 2 rounded.
    thickness <- (cells_total - 79828) / (266011.65 - 79828)
    inflammation <- (t_cells - 1556.09) / (4783 - 1556.09)
    desquamation <- (differentiating_cells - 50529.3) / (173504 - 50529.3)
    severity <- (thickness + inflammation + desquamation) / 3

    # Modelled PASI, Eq. (9): Psi* = C*[0,1] * PASI0
    pasi <- severity * PASI_BL

    # Apoptotic cells per 1000 cells (Fig 2d; S1 Text Section F)
    apoptosis_per_1000 <- 1000 * apoptotic_cells / cells_total

    # Epidermal turnover time, Eq. (2) (days)
    turnover_time <- (stem_cells + ta_cells) /
      (cytokine * (kgrow_stem_cells * stem_cells + sc2ta * stem_cells + kgrow_ta_cells * ta_cells)) +
      differentiating_cells / (kprod_differentiating_cells * cytokine * ta_cells)
  })
}
