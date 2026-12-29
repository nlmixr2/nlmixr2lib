Valadez_2026_cefepime <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous cefepime in",
    "critically ill adults with hospital-acquired pneumonia requiring renal",
    "replacement therapy, with an epithelial-lining-fluid (ELF) compartment",
    "and continuous-renal-replacement circuit outputs (Valadez 2026). The",
    "central volume is piecewise by time-varying CRRT state (one value on",
    "circuit, one off circuit). Total clearance is the sum of a residual",
    "native clearance, a literature-fixed intermittent-hemodialysis arm active",
    "only during dialysis sessions, and a CRRT arm linear in the recorded",
    "effluent flow. Post-filter plasma is the pre-filter concentration times",
    "an estimated scalar, and the effluent concentration and cumulative",
    "effluent amount follow from the CRRT clearance. Estimated with the",
    "Pmetrics non-parametric adaptive grid (NPAG): the file carries the",
    "published weighted-median parameter vector and no etas; the 33-point",
    "joint support-point distribution (Table S4) is reproduced in the vignette."
  )
  reference <- paste(
    "Valadez A, Harlan E, Scheetz MH, Neely MN, Donnelly HK, Wunderink RG,",
    "Rhodes NJ. Development and validation of a cefepime population",
    "pharmacokinetic model to guide treatment for patients with",
    "hospital-acquired pneumonia requiring renal replacement. Antimicrob",
    "Agents Chemother. 2026;70(11):e00900-26. doi:10.1128/aac.00900-26.",
    "PMID 42847998; PMC13731174."
  )
  vignette <- "Valadez_2026_cefepime"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  paper_specific_parameters <- c("lratio_postfilter_central")

  compartmentData <- list(
    central = list(analyte = "cefepime", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "cefepime", units = "mg", specimen = "plasma", verified = TRUE),
    elf = list(analyte = "cefepime", units = "mg", specimen = "epithelial lining fluid", verified = TRUE),
    circuit_effluent = list(analyte = "cefepime", units = "mg", specimen = "dialysate", verified = TRUE)
  )

  covariateData <- list(
    RRT_CRRT_ACTIVE = list(
      description = "Continuous renal replacement therapy currently running (1 = on circuit, 0 = off circuit)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (off circuit)",
      notes = paste(
        "Valadez 2026 Eqs. 2, 4 and 7 indicator CRRT, described as 'a",
        "time-varying indicator variable' (Population pharmacokinetic model).",
        "CRRT status was 'treated as interval-based treatment states rather",
        "than conventional covariates', aligned by LOCF and then NOCB to",
        "preserve the recorded treatment-state intervals (Data set",
        "processing), hence the ACTIVE rather than the STATUS canonical.",
        "Selects the central volume (Eq. 2), switches the CRRT clearance arm",
        "on (Eq. 4) and gates the post-filter and effluent outputs (Eq. 7).",
        "40 of 51 patients (78.4%) underwent CRRT at some point; CVVHDF was",
        "the predominant modality (38 patients), with CVVH in 2 and CVVHD in 1",
        "(Table 1)."
      ),
      source_name = "CRRT"
    ),
    RRT_HEMODIAL_ACTIVE = list(
      description = "Intermittent hemodialysis session currently running (1 = intradialytic, 0 = interdialytic or never dialysed)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no hemodialysis session running)",
      notes = paste(
        "Valadez 2026: 'Intermittent HD was coded as active only during",
        "recorded intradialytic periods' (Data set processing), with",
        "intradialytic and interdialytic periods assigned from EHR flowsheet",
        "documentation (Intermittent hemodialysis therapy). Switches the fixed",
        "7.2 L/h hemodialysis clearance on (Eq. 6). 16 of 51 patients (31.4%)",
        "ever underwent intermittent HD (Table 1); 11 were HD-only and 5",
        "received both HD and CRRT (Results)."
      ),
      source_name = "HD"
    ),
    RRT_CRRT_EFFLUENT_FLOW = list(
      description = "Recorded total effluent flow rate of the CRRT circuit",
      units = "mL/h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Valadez 2026 Eq. 4 covariate 'flow', recorded in mL/h and divided by",
        "1,000 inside the model to give L/h ('converted from milliliter per",
        "hour to liter per hour'). Enters the CRRT clearance as a",
        "through-origin linear term, CL_CRRT = (flow / 1000) * Seff * CRRT",
        "(Eqs. 4-5). Median initial effluent flow 2.8 L/h (IQR 2.2-3.4,",
        "Table 1); time-averaged effluent flow in the development cohort 2.6",
        "L/h (IQR 2.2-3.4, range 1.3-6) and intensity 31.2 mL/kg/h (IQR",
        "29.2-35.0) (Table S2). Weight-normalized prescriptions must be",
        "multiplied by body weight before being supplied here: the paper's",
        "simulations held 30 mL/kg/h, i.e. 1800, 2400 and 3600 mL/h at 60, 80",
        "and 120 kg. Meaningful only while RRT_CRRT_ACTIVE = 1; any finite",
        "value may be supplied off circuit because the CRRT gate zeroes the arm."
      ),
      source_name = "flow"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Screened and not retained. Table S3 step 2 (residual CL scaled by",
        "WT/70) raised -2LL from 1,706.804 to 1,710.474 and step 3 (V_off",
        "scaled by WT/70) to 1,712.845, at the same number of parameters.",
        "'Although weight scaling of Vd was not ultimately supported in our",
        "model, this does not imply that weight was biologically unimportant,",
        "since information about weight is carried by the prescribed effluent",
        "rate' (Discussion). Cohort median 80.5 kg (IQR 70.0-97.7, Table 1)."
      )
    ),
    CRCL = list(
      description = "Creatinine clearance",
      units = "mL/min",
      type = "continuous",
      notes = paste(
        "Screened and not retained. Table S3 step 4 (residual CL scaled by",
        "CrCl/120 with a fixed linear term) raised -2LL to 1,734.984 (+28.180).",
        "Cohort median 39.2 mL/min (IQR 27.0-73.0, Table 1)."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 40L,
    n_studies = 2L,
    n_samples = 271L,
    age_median_iqr = "67.0 (55.5-74.5) years overall; 67.0 (55.8-74.2) in the 40-patient development cohort (Table 1)",
    weight_median_iqr = "80.5 (70.0-97.7) kg overall; 81.5 (73.1-97.6) kg in the development cohort (Table 1)",
    height_median_iqr = "167.6 (158.3-177.8) cm overall (Table 1)",
    bsa_median_iqr = "1.9 (1.8-2.1) m^2 overall (Table 1)",
    sex_female_pct = 37.3,
    race_ethnicity = "Not reported (Table 1 tabulates no race or ethnicity).",
    disease_state = paste(
      "Critically ill adult ICU patients with suspected or confirmed",
      "pneumonia treated with cefepime who required renal replacement therapy",
      "during the observed course. Patients who did not require RRT were",
      "excluded; concurrent ECMO was not an exclusion (1 patient, 2.0%)."
    ),
    renal_function = paste(
      "All patients received RRT at some point: 35 CRRT-only, 11 HD-only and",
      "5 both (development 27 / 8 / 5, validation 8 / 3 / 0). Median serum",
      "creatinine 2.2 mg/dL (IQR 1.1-3.0) and CrCl 39.2 mL/min (IQR",
      "27.0-73.0). Median initial CRRT effluent flow 2.8 L/h; time-averaged",
      "CRRT intensity 31.2 mL/kg/h in development (Tables 1 and S2). CRRT on",
      "a Prismaflex platform with an HF1400 polyarylethersulfone hemofilter",
      "(1.4 m^2)."
    ),
    dose_range = paste(
      "Clinical cefepime dosing per the treating team; in the prospective",
      "CRRT substudy doses were infused over 0.5 h. Simulations evaluated 2 g",
      "q12h over 0.5 h, 2 g q12h over 4 h, and 4 g/24 h by continuous",
      "infusion, each after a loading dose infused over 0.5 h."
    ),
    regions = "United States (single academic medical centre, Northwestern Memorial Hospital, Chicago, Illinois)",
    sampling = paste(
      "Prospective CRRT substudy (8 patients): 93 pre-filter, 32 post-filter,",
      "16 effluent-concentration and 16 effluent-amount observations and 1 ELF.",
      "Opportunistic cohort (43 patients): 71 pre-filter plasma and 42",
      "urea-corrected ELF observations from 31 patients (Table S1). ELF",
      "concentration = C_BAL * urea_plasma / urea_BAL (Eq. 1)."
    ),
    protein_binding = paste(
      "Not fitted. Total cefepime is modelled; the PTA simulations applied a",
      "free fraction of 0.8 (20% binding) to both plasma and ELF."
    ),
    notes = paste(
      "Pooled data from SCRIPT and a prospective CRRT substudy of RX-SCRIPT,",
      "51 patients split 80/20 by subject into a 40-patient development cohort",
      "(on which the final model was estimated) and an 11-patient held-out",
      "validation cohort. Pmetrics 3.0.9, NPAG. LC-MS/MS assay linear 1-100",
      "ug/mL (LLOQ 0.5 ug/mL); BAL assay 0.04-10 mg/L. n_samples counts the",
      "observations in Table S1 across both cohorts."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Structural parameters: the 'Median' column of Valadez 2026 Table 2,
    # the probability-weighted marginal medians of the final NPAG
    # support-point distribution. Each median equals the weighted median
    # recomputed from the Table S4 support points. The Table S4 weighted
    # MEANS differ (Von 9.926, Voff 11.967, VELF 34.635, K12 5.399,
    # K21 6.665, K15 4.446, K51 4.658, CL 1.268, Seff 0.812, Spost 0.865);
    # the vignette uses the full support-point table for every population
    # simulation.
    # ------------------------------------------------------------------

    lvc_crrt_on <- log(7.44)
    label("Central volume while on CRRT (L)") # Table 2, Von = 7.44 L (CV 62%)

    lvc_crrt_off <- log(8.69)
    label("Central volume while off CRRT (L)") # Table 2, Voff = 8.69 L (CV 70%)

    lcl <- log(1.38)
    label("Residual systemic clearance not attributed to HD or CRRT (L/h)") # Table 2, CLresid = 1.38 L/h (CV 32%); Eq. 3

    # 'Intradialytic HD clearance CLHD was fixed at 7.2 L/h during HD
    # events as a literature value' (Population pharmacokinetic model;
    # sensitivity analyses at 3.6 and 10.8 L/h did not improve the fit).
    lcl_hemodialysis <- fixed(log(7.2))
    label("Intradialytic hemodialysis clearance (L/h)") # Table 2, CLHD = 7.2 L/h, Fixed

    # Seff, the 'CRRT effluent clearance scalar' of Eq. 5:
    # CL_CRRT = (flow / 1000) * Seff. It is the CRRT clearance per 1 L/h of
    # effluent flow, so it is carried as lcl_crrt at a 1 L/h reference
    # flow. Table 2 footnote b: CL_CRRT = 0.82 * 2.8 L/h = 2.3 L/h at the
    # cohort median initial effluent flow.
    lcl_crrt <- log(0.82)
    label("CRRT clearance per 1 L/h of effluent flow, Seff (L/h)") # Table 2, Seff = 0.82 (CV 17%)

    lk12 <- log(4.75)
    label("Central-to-peripheral rate constant K12 (1/h)") # Table 2, K12 = 4.75 1/h (CV 41%)

    lk21 <- log(7.57)
    label("Peripheral-to-central rate constant K21 (1/h)") # Table 2, K21 = 7.57 1/h (CV 34%)

    lk_central_elf <- log(3.41)
    label("Central-to-ELF rate constant K15 (1/h)") # Table 2, K15 = 3.41 1/h (CV 56%)

    lk_elf_central <- log(5.25)
    label("ELF-to-central rate constant K51 (1/h)") # Table 2, K51 = 5.25 1/h (CV 62%)

    lv_elf <- log(31.46)
    label("ELF scaling volume (L)") # Table 2, VELF = 31.46 L (CV 56%)

    lratio_postfilter_central <- log(0.85)
    label("Post-filter to pre-filter plasma concentration ratio, Spost (unitless)") # Table 2, Spost = 0.85 (CV 21%); Eq. 7

    # ------------------------------------------------------------------
    # No etas: NPAG estimates a discrete joint distribution (33 support
    # points, Table S4), not an omega matrix. The vignette reproduces it.
    #
    # Residual error: 'proportional error polynomials for each output, with
    # final error model weighting estimated using the multiplicative error
    # term (gamma)' (Population pharmacokinetic model). Neither the assay
    # polynomial coefficients nor gamma is printed, so every residual SD is
    # fixed at 0; the paper's own Monte Carlo simulations also carry no
    # residual error.
    # ------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual error, pre-filter plasma; not reported (fraction)")
    propSd_Cpostfilter <- fixed(0)
    label("Proportional residual error, post-filter plasma; not reported (fraction)")
    propSd_Celf <- fixed(0)
    label("Proportional residual error, ELF; not reported (fraction)")
    propSd_Ceffluent <- fixed(0)
    label("Proportional residual error, effluent concentration; not reported (fraction)")
    propSd_Aeffluent <- fixed(0)
    label("Proportional residual error, cumulative effluent amount; not reported (fraction)")
  })

  model({
    # Eq. 2: piecewise central volume, V1 = Voff * (1 - CRRT) + Von * CRRT.
    vc <- exp(lvc_crrt_off) * (1 - RRT_CRRT_ACTIVE) + exp(lvc_crrt_on) * RRT_CRRT_ACTIVE

    # Eqs. 4-5: Qeffluent = (flow / 1000) * CRRT; CL_CRRT = Qeffluent * Seff.
    q_effluent <- (RRT_CRRT_EFFLUENT_FLOW / 1000) * RRT_CRRT_ACTIVE
    cl_crrt <- q_effluent * exp(lcl_crrt)

    # Fixed HD clearance, active only during intradialytic periods.
    cl_hemodialysis <- exp(lcl_hemodialysis) * RRT_HEMODIAL_ACTIVE

    # Eqs. 3 and 6: CL_T = CL_resid + CL_HD + CL_CRRT; Eq. 8: Ke = CL_T / V1.
    cl <- exp(lcl) + cl_hemodialysis + cl_crrt
    kel <- cl / vc

    k12 <- exp(lk12)
    k21 <- exp(lk21)
    k_central_elf <- exp(lk_central_elf)
    k_elf_central <- exp(lk_elf_central)
    v_elf <- exp(lv_elf)
    ratio_postfilter_central <- exp(lratio_postfilter_central)

    d/dt(central) <- -(kel + k12 + k_central_elf) * central + k21 * peripheral1 + k_elf_central * elf
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(elf) <- k_central_elf * central - k_elf_central * elf
    # Cumulative cefepime removed into the effluent: the CRRT arm of the
    # central elimination, cl_crrt * Cc (Fig. S1).
    d/dt(circuit_effluent) <- cl_crrt * central / vc

    # Pre-filter (systemic) plasma.
    Cc <- central / vc
    # Eq. 7: Cpost = Cpre * Spost * CRRT.
    Cpostfilter <- Cc * ratio_postfilter_central * RRT_CRRT_ACTIVE
    # ELF concentration over the ELF scaling volume (Fig. S1 output C_elf).
    Celf <- elf / v_elf
    # Effluent concentration from the effluent mass balance: drug leaves at
    # cl_crrt * Cc and is carried by the effluent flow q_effluent, so
    # Ceff = cl_crrt * Cc / q_effluent = Seff * Cc while on circuit. Written
    # without the division so it is 0, not undefined, off circuit.
    Ceffluent <- exp(lcl_crrt) * Cc * RRT_CRRT_ACTIVE
    # Cumulative amount in effluent (mg) since the start of the record.
    Aeffluent <- circuit_effluent

    Cc ~ prop(propSd)
    Cpostfilter ~ prop(propSd_Cpostfilter)
    Celf ~ prop(propSd_Celf)
    Ceffluent ~ prop(propSd_Ceffluent)
    Aeffluent ~ prop(propSd_Aeffluent)
  })
}
