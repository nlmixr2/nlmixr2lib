Yoneyama_2019_irinotecan_human_qsp <- function() {
  description <- paste(
    "QSP. Human-translated quantitative system toxicology (QST) model of",
    "intravenous irinotecan (CPT-11) and SN-38 pharmacokinetics linked to",
    "intestinal crypt-villus cell dynamics and plasma citrulline turnover",
    "(Yoneyama 2019). Replaces the rat toxicokinetic submodel with the",
    "literature three-compartment irinotecan and two-compartment SN-38 human",
    "PK model (Klein 2002), expands the proliferative progenitor chain from",
    "four to five transit compartments (ppc1-5) with human intestinal cell",
    "dynamics and plasma citrulline turnover constants, removes the rat",
    "tolerance chain, calibrates SN-38 cytotoxicity (kkill) against published",
    "human duodenal villus area loss, and halves the rat stem-cell feedback",
    "exponent. Deterministic typical-value translational model (no IIV and no",
    "residual error). Intravenous doses are entered in umol into central",
    "(90-minute infusion, dur = 1.5/24 day); time is in days and plasma",
    "concentrations of irinotecan, SN-38, and citrulline are in nM."
  )
  reference <- paste(
    "Yoneyama T, Abdul-Hadi K, Brown A, Guan E, Wagoner M, Zhu AZX.",
    "A Citrulline-Based Translational Population System Toxicology Model for",
    "Gastrointestinal-Related Adverse Events Associated With Anticancer",
    "Treatments. CPT Pharmacometrics Syst Pharmacol. 2019;8(12):951-961.",
    "doi:10.1002/psp4.12475. Human PK structure and parameters from Klein CE",
    "et al. Clin Pharmacol Ther. 2002;72(6):638-647 as tabulated in Table 2",
    "and Figure S1(B); intestinal dynamics and citrulline turnover from",
    "Table 2 and Supplement 7."
  )
  vignette <- "Yoneyama_2019_irinotecan"

  paper_specific_parameters <- c("cv_ratio", "lk_ent", "lk_ppc")
  units <- list(
    time = "day",
    dosing = "umol",
    concentration = "nM",
    citrulline = "nM"
  )
  dosing <- c("central")

  # Intestinal crypt-villus cell-dynamics states and plasma citrulline are
  # mechanistic QST states specific to this epithelial turnover network.
  paper_specific_compartments <- c(
    "stem",
    "ppc1",
    "ppc2",
    "ppc3",
    "ppc4",
    "ppc5",
    "ent1",
    "ent2",
    "ent3",
    "ent4",
    "ent5",
    "citrulline"
  )

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "irinotecan",
      units = "umol",
      specimen = "plasma",
      verified = TRUE,
      notes = "Irinotecan central compartment (C1, V1 in Figure S1B); receives intravenous infusion in umol."
    ),
    peripheral1 = list(
      analyte = "irinotecan",
      units = "umol",
      specimen = "tissue",
      verified = TRUE,
      notes = "Irinotecan first peripheral compartment (C2 in Figure S1B)."
    ),
    peripheral2 = list(
      analyte = "irinotecan",
      units = "umol",
      specimen = "tissue",
      verified = TRUE,
      notes = "Irinotecan second peripheral compartment (C3 in Figure S1B)."
    ),
    central_sn38 = list(
      analyte = "SN-38",
      units = "umol",
      specimen = "plasma",
      verified = TRUE,
      notes = "SN-38 central compartment on the apparent Vm/fm scale of Klein 2002 (Cm, Vm in Figure S1B), formed from all irinotecan elimination via ke."
    ),
    peripheral1_sn38 = list(
      analyte = "SN-38",
      units = "umol",
      specimen = "tissue",
      verified = TRUE,
      notes = "SN-38 peripheral compartment (Cm2 in Figure S1B)."
    ),
    stem = list(
      analyte = "intestinal crypt stem cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE,
      notes = "Stem cells per intestinal crypt (SC in Supplement 7 Eq. 8)."
    ),
    ppc1 = list(
      analyte = "intestinal crypt proliferative progenitor cells (division stage 1)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE,
      notes = "First human proliferative progenitor transit compartment (nPPC = 5 in Table 2 and Supplement 7)."
    ),
    ppc2 = list(
      analyte = "intestinal crypt proliferative progenitor cells (division stage 2)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE,
      notes = "Second human proliferative progenitor transit compartment."
    ),
    ppc3 = list(
      analyte = "intestinal crypt proliferative progenitor cells (division stage 3)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE,
      notes = "Third human proliferative progenitor transit compartment."
    ),
    ppc4 = list(
      analyte = "intestinal crypt proliferative progenitor cells (division stage 4)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE,
      notes = "Fourth human proliferative progenitor transit compartment."
    ),
    ppc5 = list(
      analyte = "intestinal crypt proliferative progenitor cells (division stage 5)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE,
      notes = "Fifth human proliferative progenitor transit compartment (added for human nPPC = 5; feeds ent1 via 2 * CV * k2 * ppc5)."
    ),
    ent1 = list(
      analyte = "matured intestinal villus enterocytes (migration stage 1)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE,
      notes = "First enterocyte villus migration compartment (ENT1)."
    ),
    ent2 = list(
      analyte = "matured intestinal villus enterocytes (migration stage 2)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE,
      notes = "Second enterocyte villus migration compartment (ENT2)."
    ),
    ent3 = list(
      analyte = "matured intestinal villus enterocytes (migration stage 3)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE,
      notes = "Third enterocyte villus migration compartment (ENT3)."
    ),
    ent4 = list(
      analyte = "matured intestinal villus enterocytes (migration stage 4)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE,
      notes = "Fourth enterocyte villus migration compartment (ENT4)."
    ),
    ent5 = list(
      analyte = "matured intestinal villus enterocytes (migration stage 5)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE,
      notes = "Fifth enterocyte villus migration compartment (ENT5)."
    ),
    citrulline = list(
      analyte = "citrulline",
      units = "nM",
      specimen = "plasma",
      verified = TRUE,
      notes = "Endogenous human plasma citrulline concentration state (baseline 40,000 nM, Table 2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 0L,
    disease_state = "Cancer patients receiving intravenous irinotecan chemotherapy (translational QST projection)",
    dose_range = paste(
      "Simulated clinical 90-minute IV infusions: 125 mg/m^2 single dose",
      "(Figure 4a), 125 mg/m^2 once weekly 4 weeks on / 2 weeks off (Figure",
      "4b), 350 mg/m^2 Q3W and 175 mg/m^2 on days 1 and 10 every 3 weeks",
      "(BI3W; Figure 5)."
    ),
    regions = "Translational (literature human PK and clinical GI AE benchmarks)",
    notes = paste(
      "Translational typical-value model with no IIV or residual error.",
      "Human PK parameters are literature values from Klein et al. 2002 (Table",
      "2); intestinal cell dynamics are from Shankaran et al. 2018; citrulline",
      "baseline (40,000 nM) and elimination rate (18.6 1/day) are from human",
      "literature (Crenn et al. 2008; Moinard et al. 2008). Only kkill was",
      "calibrated against published duodenal biopsy villus area loss after",
      "chemotherapy (Keefe et al. 2000), and gamma was set to half the rat",
      "estimate (0.602 / 2 = 0.301). Rat tolerance was removed."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Human PK parameters (Table 2; literature values from Klein 2002).
    # Per-hour rates are multiplied by 24 to run on the day time base.
    # ------------------------------------------------------------------
    lkel <- fixed(log(4.56 * 24))
    label("Conversion rate constant from irinotecan to SN-38, from Klein 2002 (1/day)") # Table 2 ke = 4.56 1/hour; x24 = 109.44 1/day
    lvc <- fixed(log(5.52))
    label("Central volume of distribution of irinotecan, from Klein 2002 (L)") # Table 2 V1 = 5.52 L
    lk12 <- fixed(log(57.8 * 24))
    label("Rate constant from central to peripheral 1 of irinotecan, from Klein 2002 (1/day)") # Table 2 k12 = 57.8 1/hour; x24 = 1387.2 1/day
    lk21 <- fixed(log(2.58 * 24))
    label("Rate constant from peripheral 1 to central of irinotecan, from Klein 2002 (1/day)") # Table 2 k21 = 2.58 1/hour; x24 = 61.92 1/day
    lk13 <- fixed(log(1.96 * 24))
    label("Rate constant from central to peripheral 2 of irinotecan, from Klein 2002 (1/day)") # Table 2 k13 = 1.96 1/hour; x24 = 47.04 1/day
    lk31 <- fixed(log(0.0812 * 24))
    label("Rate constant from peripheral 2 to central of irinotecan, from Klein 2002 (1/day)") # Table 2 k31 = 0.0812 1/hour; x24 = 1.9488 1/day

    lkel_sn38 <- fixed(log(2.52 * 24))
    label("Elimination rate constant of SN-38, from Klein 2002 (1/day)") # Table 2 kem = 2.52 1/hour; x24 = 60.48 1/day
    lvc_sn38 <- fixed(log(200))
    label("Apparent central volume of distribution of SN-38, from Klein 2002 (L)") # Table 2 Vm = 200 L
    lk12_sn38 <- fixed(log(2.6 * 24))
    label("Rate constant from central to peripheral 1 of SN-38, from Klein 2002 (1/day)") # Table 2 mk12 = 2.6 1/hour; x24 = 62.4 1/day
    lk21_sn38 <- fixed(log(0.0584 * 24))
    label("Rate constant from peripheral 1 to central of SN-38, from Klein 2002 (1/day)") # Table 2 mk21 = 0.0584 1/hour; x24 = 1.4016 1/day

    # ------------------------------------------------------------------
    # Human intestinal crypt-villus cell dynamics & citrulline TD (Table 2).
    # nPPC = 5 is encoded structurally by compartments ppc1..ppc5.
    # ------------------------------------------------------------------
    lrbase_stem <- fixed(log(10))
    label("Steady-state number of stem cells per crypt, literature value (cells)") # Table 2 SCss = 10 cells (Shankaran 2018)
    lkgrow_stem <- fixed(log(0.333))
    label("Stem cell doubling rate constant, literature value (1/day)") # Table 2 k1 = 0.333 1/day (Shankaran 2018)
    lk_ppc <- fixed(log(0.75))
    label("Proliferative progenitor cell doubling rate constant, literature value (1/day)") # Table 2 k2 = 0.75 1/day (Shankaran 2018)
    lk_ent <- fixed(log(1.25))
    label("Matured enterocyte transit and shedding rate constant, literature value (1/day)") # Table 2 k3 = 1.25 1/day (Shankaran 2018)
    cv_ratio <- fixed(7)
    label("Number of crypts feeding each villus, literature value (unitless)") # Table 2 CV = 7 crypt/villus (Shankaran 2018)
    lkkill <- log(11.0)
    label("Cytotoxic kill rate constant by SN-38 calibrated to human villus data (1/uM/day)") # Table 2 kkill = 11.0 1/day/uM (0.0328); Methods: fitted with human duodenal biopsy data
    lpow_feedback <- fixed(log(0.301))
    label("Feedback exponent on stem cell proliferation, halved from rat estimate (unitless)") # Table 2 gamma = 0.301 (twofold reduction from rat 0.602)
    hill <- fixed(1)
    label("Hill coefficient on residual fraction of proliferative cells for cytotoxicity (unitless)") # Table 2 hill = 1
    lrbase <- fixed(log(40000))
    label("Baseline human plasma citrulline concentration, literature value (nM)") # Table 2 BL = 40,000 nM (40 uM)
    lkout <- fixed(log(18.6))
    label("Elimination rate constant of human plasma citrulline, literature value (1/day)") # Table 2 kout = 18.6 1/day
  })

  model({
    # 1. Parameters on the natural scale
    kel <- exp(lkel)
    vc <- exp(lvc)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    k13 <- exp(lk13)
    k31 <- exp(lk31)

    kel_sn38 <- exp(lkel_sn38)
    vc_sn38 <- exp(lvc_sn38)
    k12_sn38 <- exp(lk12_sn38)
    k21_sn38 <- exp(lk21_sn38)

    rbase_stem <- exp(lrbase_stem)
    kgrow_stem <- exp(lkgrow_stem)
    k_ppc <- exp(lk_ppc)
    k_ent <- exp(lk_ent)
    kkill <- exp(lkkill)
    pow_feedback <- exp(lpow_feedback)
    rbase <- exp(lrbase)
    kout <- exp(lkout)

    # 2. Steady-state constants (nPPC = 5 -> 2^5 = 32 cells per stem cell)
    kin <- rbase * kout
    ppc1_ss <- rbase_stem * (kgrow_stem / k_ppc)
    enbl <- 32 * rbase_stem * (kgrow_stem / k_ent) * cv_ratio

    # 3. Concentrations and derived cytotoxicity / feedback terms
    # Amounts are in umol and volumes in L -> amount/V is in uM;
    # multiplying by 1000 yields nM.
    Cc <- central / vc * 1000
    c_sn38_um <- central_sn38 / vc_sn38
    Cc_sn38 <- c_sn38_um * 1000

    ent_total <- ent1 + ent2 + ent3 + ent4 + ent5
    ent_res_frac <- ent_total / (5 * enbl)
    fdbc <- (1 / ent_res_frac)^pow_feedback
    # Tolerance was removed for human translation (Supplement 7 lines 49-50)
    kl_tadc <- kkill * c_sn38_um

    # 4. ODE system -- Human PK of irinotecan and SN-38 (Figure S1B; Klein 2002)
    d/dt(central) <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2
    d/dt(central_sn38) <- kel * central - (kel_sn38 + k12_sn38) * central_sn38 + k21_sn38 * peripheral1_sn38
    d/dt(peripheral1_sn38) <- k12_sn38 * central_sn38 - k21_sn38 * peripheral1_sn38

    # 5. ODE system -- Human intestinal crypt-villus cell dynamics (nPPC = 5)
    d/dt(stem) <- kgrow_stem * rbase_stem * fdbc - kgrow_stem * stem - kl_tadc * stem * (abs(rbase_stem / stem))^hill
    d/dt(ppc1) <- kgrow_stem * stem - k_ppc * ppc1 - kl_tadc * ppc1 * (abs(ppc1_ss / ppc1))^hill
    d/dt(ppc2) <- 2 * k_ppc * ppc1 - k_ppc * ppc2 - kl_tadc * ppc2 * (abs(2 * ppc1_ss / ppc2))^hill
    d/dt(ppc3) <- 2 * k_ppc * ppc2 - k_ppc * ppc3 - kl_tadc * ppc3 * (abs(4 * ppc1_ss / ppc3))^hill
    d/dt(ppc4) <- 2 * k_ppc * ppc3 - k_ppc * ppc4 - kl_tadc * ppc4 * (abs(8 * ppc1_ss / ppc4))^hill
    d/dt(ppc5) <- 2 * k_ppc * ppc4 - k_ppc * ppc5 - kl_tadc * ppc5 * (abs(16 * ppc1_ss / ppc5))^hill

    d/dt(ent1) <- 2 * cv_ratio * k_ppc * ppc5 - k_ent * ent1
    d/dt(ent2) <- k_ent * (ent1 - ent2)
    d/dt(ent3) <- k_ent * (ent2 - ent3)
    d/dt(ent4) <- k_ent * (ent3 - ent4)
    d/dt(ent5) <- k_ent * (ent4 - ent5)

    # 6. ODE system -- Human plasma citrulline turnover
    d/dt(citrulline) <- ent_res_frac * kin - kout * citrulline

    # 7. Initial conditions
    stem(0) <- rbase_stem
    ppc1(0) <- ppc1_ss
    ppc2(0) <- 2 * ppc1_ss
    ppc3(0) <- 4 * ppc1_ss
    ppc4(0) <- 8 * ppc1_ss
    ppc5(0) <- 16 * ppc1_ss
    ent1(0) <- enbl
    ent2(0) <- enbl
    ent3(0) <- enbl
    ent4(0) <- enbl
    ent5(0) <- enbl
    citrulline(0) <- rbase

    # 8. Derived PD outputs (Figures 4 and 5)
    pct_ent_loss <- (1 - ent_res_frac) * 100
    pct_cit_change <- (citrulline - rbase) / rbase * 100
  })
}
