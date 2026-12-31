Koride_2019_plateletHomeostasis_qsp <- function() {
  description <- paste(
    "QSP. Systems-pharmacology model of human platelet homeostasis",
    "built around the JAK-STAT pathways that regulate thrombopoietin",
    "(TPO) and platelet production. 12 ODE states: a three-stage",
    "megakaryoblast maturation chain (MB, MB1, MB2), a three-stage",
    "megakaryocyte chain (MK, MK1, MK2) with TPO-dependent",
    "proliferation and differentiation, new and aged circulating",
    "platelets (Pnew, Paged), TPO in liver / blood / bone-marrow",
    "compartments (TL, TB, TBM), and interleukin-6 (IL6). Feedback",
    "and feedforward loops are hyperbolic (Hill) functions embedded in",
    "the differential equations: IL-6 (JAK1) and TPO (JAK2) drive",
    "megakaryoblast production; TPO (JAK2) stimulates megakaryocyte",
    "differentiation while limiting megakaryocyte expansion; aged",
    "platelets (JAK2) and IL-6 (JAK1) drive hepatic TPO production; and",
    "platelets internalize blood TPO. JAK-inhibitor drug effect is a",
    "hyperbolic attenuation of each of six JAK-dependent signals by the",
    "plasma drug concentration CP_NGML (supplied as a forcing function);",
    "six apparent IC50 parameters, one per process. The shipped IC50",
    "values are the model-estimated set for the lead compound PF842",
    "(abrocitinib, PF-04965842); the tofacitinib and baricitinib sets",
    "(paper Table 1) are given in the validation vignette. With CP_NGML = 0",
    "the model reduces to drug-free platelet homeostasis. All systems",
    "parameters are literature-seeded then steady-state-optimized",
    "constants (paper Table S1); the paper reports no IIV and no",
    "residual-error model (drug parameters were fit to mean clinical",
    "platelet data by nonweighted least squares).",
    sep = " "
  )
  reference <- paste(
    "Koride S, Nayak S, Barrett JS, Megerle M, Smith MA, Fiore S,",
    "Hua F, Lloyd D, Doroba C, Fahmi OA, Kaufman D, Khosla S,",
    "Milligan PA. Evaluating the Role of Janus Kinase Pathways in",
    "Platelet Homeostasis Using a Systems Modeling Approach.",
    "CPT Pharmacometrics Syst Pharmacol. 2019;8(7):478-488.",
    "doi:10.1002/psp4.12419.",
    "Equations are from the Supplementary 'Model species description",
    "and related equations' (dMB/dt is also Eq. 1 of the main text;",
    "the JAK-inhibitor attenuation is Eq. 2). Every parameter value,",
    "unit and initial condition is from Supplementary Table S1; the",
    "six drug IC50 values are from main-text Table 1.",
    sep = " "
  )
  vignette <- "Koride_2019_plateletHomeostasis_qsp"

  # Mechanistic states of the published SimBiology model (MATLAB SimBiology
  # 5.4). Names follow the authors' species names so the source trace is
  # unambiguous; none maps to a canonical compartment role, so they are
  # declared as paper-specific mechanistic states.
  paper_specific_compartments <- c(
    "MB",
    "MB1",
    "MB2",
    "MK",
    "MK1",
    "MK2",
    "Pnew",
    "Paged",
    "TL",
    "TB",
    "TBM",
    "IL6"
  )

  paper_specific_parameters <- c(
    "yield_platelet_megakaryocyte",
    "basalIL6",
    "basalMB",
    "basalT",
    "dPaging",
    "dPimmune",
    "fConsume",
    "ic50MBil6",
    "ic50MBtpo",
    "ic50MKdiff",
    "ic50MKprolif",
    "ic50TPOil6",
    "ic50TPOplt",
    "k_tpo_liver_blood",
    "k_tpo_blood_marrow",
    "f_tpo_consumption_aged_platelet",
    "k_differentiation_megakaryocyte"
  )
  units <- list(
    time = "day",
    dosing = "none (drug enters as the CP_NGML forcing function, ng/mL)",
    concentration = "ng/mL"
  )

  # Specimen notes: the megakaryoblast / megakaryocyte chains are bone-marrow
  # precursor cell counts that the model never samples, so "not applicable"
  # (the precursor-state category of the specimen vocabulary) is used rather
  # than forcing a sampled matrix. Platelets circulate in blood ("blood
  # cell"). TPO and IL-6 in the blood compartment are measured in serum; TL
  # (liver) and TBM (bone marrow) are tissue TPO that is not sampled.
  compartmentData <- list(
    MB = list(
      analyte = "megakaryoblasts (early stage)",
      units = "cells/nL",
      specimen = "not applicable",
      verified = TRUE
    ),
    MB1 = list(
      analyte = "megakaryoblasts (mid stage)",
      units = "cells/nL",
      specimen = "not applicable",
      verified = TRUE
    ),
    MB2 = list(
      analyte = "megakaryoblasts (late stage)",
      units = "cells/nL",
      specimen = "not applicable",
      verified = TRUE
    ),
    MK = list(
      analyte = "megakaryocytes (early stage)",
      units = "cells/nL",
      specimen = "not applicable",
      verified = TRUE
    ),
    MK1 = list(
      analyte = "megakaryocytes (mid stage)",
      units = "cells/nL",
      specimen = "not applicable",
      verified = TRUE
    ),
    MK2 = list(
      analyte = "megakaryocytes (late stage)",
      units = "cells/nL",
      specimen = "not applicable",
      verified = TRUE
    ),
    Pnew = list(analyte = "new platelets", units = "cells/nL", specimen = "blood cell", verified = TRUE),
    Paged = list(analyte = "aged platelets", units = "cells/nL", specimen = "blood cell", verified = TRUE),
    TL = list(analyte = "thrombopoietin (liver)", units = "ng/mL", specimen = "tissue", verified = TRUE),
    TB = list(analyte = "thrombopoietin (blood)", units = "ng/mL", specimen = "serum", verified = TRUE),
    TBM = list(analyte = "thrombopoietin (bone marrow)", units = "ng/mL", specimen = "tissue", verified = TRUE),
    IL6 = list(analyte = "interleukin-6", units = "ng/mL", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    CP_NGML = list(
      description = "Plasma JAK-inhibitor concentration time course (forcing function)",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Exogenous, error-free drug-concentration regressor supplied at every row and",
        "linearly interpolated between rows via linear(CP_NGML). The authors drove the",
        "systems model with 'mean JAK inhibitor concentrations over time' from published",
        "or internal population-PK models (Methods, 'Integrating pharmacokinetic models",
        "for JAK inhibitors'; PK parameters in Table S2), so drug exposure is an input to",
        "this PD systems model rather than an embedded PK compartment. Supply CP_NGML = 0 for",
        "drug-free platelet homeostasis. Each of the six JAK-dependent signals is",
        "attenuated by CP_NGML through its own apparent IC50 (Eq. 2 of the main text).",
        sep = " "
      ),
      source_name = "CONC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 3,
    age_range = "not reported",
    disease_state = paste(
      "Platelet homeostasis in healthy physiology plus JAK-inhibitor",
      "clinical trials. Systems parameters are fixed to a non-oscillatory",
      "steady state representing normal physiology (mean platelet count",
      "~290 cells/nL, range 150-450). Drug parameters were fit to mean",
      "platelet data from phase I-III trials of three JAK inhibitors:",
      "PF842 (abrocitinib) and tofacitinib in psoriasis, baricitinib in",
      "rheumatoid arthritis. Disease states (e.g. psoriasis, in which",
      "steady-state TPO is twofold higher than in healthy volunteers) are",
      "represented by adjusting TPO and IL-6 levels and system parameters."
    ),
    dose_range = paste(
      "PF842 (abrocitinib) 200 mg q.d., 200 mg b.i.d., 400 mg q.d.;",
      "tofacitinib 5 mg b.i.d., 10 mg b.i.d., 30 mg b.i.d., 60 mg q.d.;",
      "baricitinib 2 mg q.d., 4 mg q.d."
    ),
    notes = paste(
      "This is a mechanistic systems model, not an observed cohort.",
      "Systems parameters were seeded from the literature (Table S1",
      "reference column) and fixed by steady-state optimization to",
      "literature mean platelet and TPO values; drug IC50 parameters and",
      "cell-transit rates were then fit to the mean clinical platelet",
      "percentage-change-from-baseline data of the three compounds",
      "(seven dose groups) by nonweighted least squares. The model also",
      "reproduces an oscillatory platelet steady state when the Hill",
      "coefficient alpha of the TPO effect on megakaryoblast production",
      "is raised from 1 to 6 (Figure 4); the shipped default alpha = 1 is",
      "the non-oscillatory steady state used for the drug analysis."
    )
  )

  ini({
    # =====================================================================
    # All values are literature-seeded then steady-state-optimized systems
    # constants from Supplementary Table S1 (drug IC50s from Table 1), NOT
    # maximum-likelihood population estimates. Following the QSP convention
    # of Roy_2023_erythropoiesis_qsp / Rao_2023_covid19_qsp, they are
    # exposed as estimable typical values (no fixed() wrapper) so downstream
    # users can recalibrate. Table S1 "Reference" column: a numeric citation
    # = literature-seeded, "Fit" = optimized, "Fixed" = held constant.
    #
    # Model time unit is DAYS. Cell counts are cells/nL; TPO and IL-6 are
    # ng/mL. Greek symbols are spelled out; single-character paper symbols
    # f and K are renamed (fConsume, KAMR) to avoid rxode2 name collisions.
    # =====================================================================

    # ---- Thrombopoietin production / disposition (Table S1) --------------
    basalT <- 0.23 ; label("Basal rate of TPO production (ng/mL/day)") # Table S1 basalT = 0.23
    kprod_tpo_platelet_jak2 <- 0.01 ; label("Maximum rate of TPO production via the aged-platelet JAK2 pathway (ng/mL/day)") # Table S1 kPJ2 = 0.01
    km_platelet_uptake_ashwell_morell <- 47 ; label("Aged-platelet concentration for half-maximal hepatic TPO production / AMR uptake (cells/nL)") # Table S1 K = 47
    hill_platelet_uptake_ashwell_morell <- 2 ; label("Hill coefficient for aged-platelet uptake by the Ashwell-Morell receptor (unitless)") # Table S1 gamma = 2 (Fixed)
    kprod_tpo_il6_jak1 <- 0.03 ; label("Maximum rate of TPO production via the IL-6 JAK1 pathway (ng/mL/day)") # Table S1 kPJ1 = 0.03
    km_il6_jak1_tpo <- 0.3 ; label("IL-6 concentration for half-maximal TPO production (ng/mL)") # Table S1 KJ1 = 0.3
    k_tpo_liver_blood <- 7.1 ; label("TPO transit rate constant from liver to blood (1/day)") # Table S1 kT1 = 7.1 (Fit)
    kdeg_tpo_blood <- 0.25 ; label("TPO decay rate constant in blood (1/day)") # Table S1 dTB = 0.25
    kdeg_tpo_liver <- 0.005 ; label("TPO decay rate constant in liver (1/day)") # Table S1 dT = 0.005
    kdeg_tpo_marrow <- 0.05 ; label("TPO decay rate constant in bone marrow (1/day)") # Table S1 dTBM = 0.05
    k_tpo_blood_marrow <- 0.34 ; label("TPO transit rate constant from blood to bone marrow (1/day)") # Table S1 kT2 = 0.34
    kdeg_tpo_platelet <- 0.15 ; label("Rate constant of TPO consumption by platelets (1/day)") # Table S1 kTc = 0.15
    km_tpo_consumption_platelet <- 3 ; label("TPO concentration for half-maximal consumption by platelets (ng/mL)") # Table S1 KTp = 3
    hill_thrombopoietin_consumption <- 2 ; label("Hill coefficient for TPO consumption by platelets (unitless)") # Table S1 beta = 2 (Fixed)
    f_tpo_consumption_aged_platelet <- 0.06 ; label("Fraction of aged platelets consuming blood TPO (unitless)") # Table S1 wT = 0.06 (Fixed)
    kdeg_tpo_precursor <- 0.5 ; label("Rate constant of TPO consumption by precursors (1/day)") # Table S1 kTcM = 0.5
    km_tpo_consumption_precursor <- 0.04 ; label("TPO concentration for half-maximal consumption by precursors (ng/mL)") # Table S1 KTM = 0.04
    fConsume <- 0.1 ; label("Fraction of precursors consuming bone-marrow TPO (unitless)") # Table S1 f = 0.1 (Fixed)

    # ---- Megakaryoblast production / maturation (Table S1) ---------------
    basalMB <- 0.05 ; label("Basal rate of megakaryoblast production from stem cells (cells/nL/day)") # Table S1 basalMB = 0.05 (Fit)
    kprod_megakaryoblast_il6_jak1 <- 0.06 ; label("Maximum rate of megakaryoblast production via the IL-6 JAK1 pathway (cells/nL/day)") # Table S1 gJ1 = 0.06
    km_il6_jak1_megakaryoblast <- 0.1 ; label("IL-6 concentration for half-maximal megakaryoblast production (ng/mL)") # Table S1 KBJ1 = 0.1
    kprod_megakaryoblast_tpo_jak2 <- 0.2 ; label("Maximum rate of megakaryoblast production via the TPO JAK2 pathway (cells/nL/day)") # Table S1 gJ2 = 0.2
    km_tpo_jak2_megakaryoblast <- 0.12 ; label("TPO concentration for half-maximal megakaryoblast production (ng/mL)") # Table S1 KBJ2 = 0.12
    hill_tpo_jak2_megakaryoblast <- 1 ; label("Hill coefficient for megakaryoblast production via the TPO JAK2 pathway (unitless)") # Table S1 alpha = 1 (Fit; alpha = 6 gives an oscillatory steady state)
    ktr_megakaryoblast <- 0.4 ; label("Megakaryoblast transit rate constant (1/day)") # Table S1 kMB = 0.4

    # ---- Megakaryocyte proliferation / differentiation (Table S1) --------
    kgrow_megakaryocyte <- 0.2 ; label("Megakaryocyte proliferation rate constant (1/day)") # Table S1 gMK = 0.2
    km_tpo_megakaryocyte_proliferation <- 0.03 ; label("TPO concentration for half-maximal (anti)proliferation of megakaryocytes (ng/mL)") # Table S1 AMK = 0.03
    hill_megakaryocyte_proliferation <- 2 ; label("Hill coefficient for megakaryocyte proliferation (unitless)") # Table S1 delta = 2 (Fixed)
    kdeath_megakaryocyte <- 0.1325 ; label("Megakaryocyte decay rate constant (1/day)") # Table S1 dMK = 0.1325 (Fit)
    emax_megakaryocyte_differentiation <- 1 ; label("Rate constant of megakaryocyte differentiation under the influence of TPO (1/day)") # Table S1 Emax = 1 (Fixed)
    ktr_megakaryocyte <- 0.5 ; label("Megakaryocyte transit rate constant (1/day)") # Table S1 kMK = 0.5
    k_differentiation_megakaryocyte <- 2 ; label("Megakaryocyte differentiation rate constant (1/day)") # Table S1 kd = 2
    km_tpo_megakaryocyte_differentiation <- 0.09 ; label("TPO concentration for half-maximal megakaryocyte differentiation (ng/mL)") # Table S1 KBM = 0.09
    hill_megakaryocyte_differentiation <- 2 ; label("Hill coefficient for megakaryocyte differentiation (unitless)") # Table S1 epsilon = 2 (Fixed)
    yield_platelet_megakaryocyte <- 350 ; label("Platelets produced per megakaryocyte per day, corrected for volume (unitless)") # Table S1 PMK = 350

    # ---- Platelet aging / clearance (Table S1) ---------------------------
    dPaging <- 0.4 ; label("Rate constant of platelet aging (1/day)") # Table S1 dPaging = 0.4 (Fixed)
    vmax_platelet_uptake_ashwell_morell <- 0.3 ; label("Maximum rate of aged-platelet uptake by the hepatic Ashwell-Morell receptor (cells/nL/day)") # Table S1 dAMR = 0.3
    dPimmune <- 0.4 ; label("Rate constant of immune clearance of platelets (1/day)") # Table S1 dPimmune = 0.4

    # ---- Interleukin-6 (Table S1) ----------------------------------------
    basalIL6 <- 0.01 ; label("Basal rate of IL-6 production (ng/mL/day)") # Table S1 basalIL6 = 0.01 (Fixed)
    kdeg_il6 <- 0.033 ; label("IL-6 decay rate constant (1/day)") # Table S1 dIL6 = 0.033 (Fixed)

    # ---- JAK-inhibitor apparent IC50s, ng/mL (Table 1) -------------------
    # Default values are the lead compound PF842 (abrocitinib). Tofacitinib
    # and baricitinib sets (Table 1) are applied in the validation vignette:
    #   process                    PF842    tofacitinib  baricitinib
    #   MB prod via IL-6 (JAK1)      1.5      1634.6        7
    #   TPO prod via IL-6 (JAK1)     2.9         0.2        2.1
    #   MB prod via TPO (JAK2)      91.4        36.3        8.9
    #   TPO prod via platelets      14.5        80          11.7
    #   antiprolif TPO on MK      7907.2        20.5        1.9
    #   MK diff via TPO (JAK2)     992.4       369.4      291
    ic50MBil6 <- 1.5 ; label("Apparent IC50 for inhibition of IL-6-driven megakaryoblast production, JAK1 (ng/mL)") # Table 1 PF842 row 'MB production through IL-6 (JAK1)' = 1.5
    ic50TPOil6 <- 2.9 ; label("Apparent IC50 for inhibition of IL-6-driven TPO production, JAK1 (ng/mL)") # Table 1 PF842 row 'TPO production through IL-6 (JAK1)' = 2.9
    ic50MBtpo <- 91.4 ; label("Apparent IC50 for inhibition of TPO-driven megakaryoblast production, JAK2 (ng/mL)") # Table 1 PF842 row 'MB production through TPO (JAK2)' = 91.4
    ic50TPOplt <- 14.5 ; label("Apparent IC50 for inhibition of platelet-driven TPO production, JAK2 (ng/mL)") # Table 1 PF842 row 'TPO production through platelets (JAK2)' = 14.5
    ic50MKprolif <- 7907.2 ; label("Apparent IC50 for inhibition of the antiproliferative TPO effect on megakaryocytes, JAK2 (ng/mL)") # Table 1 PF842 row 'Antiproliferative effect of TPO on MK expansion (JAK2)' = 7907.2
    ic50MKdiff <- 992.4 ; label("Apparent IC50 for inhibition of TPO-driven megakaryocyte differentiation, JAK2 (ng/mL)") # Table 1 PF842 row 'MK differentiation through TPO (JAK2)' = 992.4
  })

  model({
    # Plasma JAK-inhibitor concentration is an exogenous, error-free forcing
    # function supplied in ng/mL at every row and linearly interpolated
    # between rows. CP_NGML = 0 gives drug-free platelet homeostasis.
    linear(CP_NGML)

    # ---- JAK-inhibitor attenuation of each JAK-dependent signal ----------
    # Main-text Eq. 2: a signal X in the presence of drug becomes
    #   X * (1 - CP_NGML / (IC50 + CP_NGML)) = X * IC50 / (IC50 + CP_NGML).
    # The attenuation applies to the signalling concentration that drives
    # each JAK-dependent process; non-JAK terms (AMR clearance of aged
    # platelets, mpl consumption of blood and marrow TPO) are not attenuated.
    IL6mb <- IL6 * ic50MBil6 / (ic50MBil6 + CP_NGML)
    IL6tpo <- IL6 * ic50TPOil6 / (ic50TPOil6 + CP_NGML)
    TBMmb <- TBM * ic50MBtpo / (ic50MBtpo + CP_NGML)
    Paged_tpo <- Paged * ic50TPOplt / (ic50TPOplt + CP_NGML)
    TBMprolif <- TBM * ic50MKprolif / (ic50MKprolif + CP_NGML)
    TBMdiff <- TBM * ic50MKdiff / (ic50MKdiff + CP_NGML)

    # Total precursor pools (consume bone-marrow TPO).
    MBtot <- MB + MB1 + MB2
    MKtot <- MK + MK1 + MK2

    # Megakaryocyte differentiation flux (TPO-stimulated), shared by the
    # late-megakaryocyte loss and new-platelet production terms.
    mkDiffFlux <- k_differentiation_megakaryocyte * MK2 * (1 + emax_megakaryocyte_differentiation * TBMdiff^hill_megakaryocyte_differentiation / (km_tpo_megakaryocyte_differentiation^hill_megakaryocyte_differentiation + TBMdiff^hill_megakaryocyte_differentiation))

    # ---- Megakaryoblast maturation chain (Suppl. eqns; Eq. 1) ------------
    d/dt(MB) <- basalMB +
      kprod_megakaryoblast_il6_jak1 * (IL6mb / (km_il6_jak1_megakaryoblast + IL6mb)) +
      kprod_megakaryoblast_tpo_jak2 * (TBMmb^hill_tpo_jak2_megakaryoblast / (km_tpo_jak2_megakaryoblast^hill_tpo_jak2_megakaryoblast + TBMmb^hill_tpo_jak2_megakaryoblast)) -
      ktr_megakaryoblast * MB
    d/dt(MB1) <- ktr_megakaryoblast * MB - ktr_megakaryoblast * MB1
    d/dt(MB2) <- ktr_megakaryoblast * MB1 - ktr_megakaryoblast * MB2

    # ---- Megakaryocyte chain: proliferation, transit, differentiation ----
    d/dt(MK) <- kgrow_megakaryocyte * MK * (1 - TBMprolif^hill_megakaryocyte_proliferation / (km_tpo_megakaryocyte_proliferation^hill_megakaryocyte_proliferation + TBMprolif^hill_megakaryocyte_proliferation)) +
      ktr_megakaryoblast * MB2 - ktr_megakaryocyte * MK - kdeath_megakaryocyte * MK
    d/dt(MK1) <- ktr_megakaryocyte * MK - ktr_megakaryocyte * MK1
    d/dt(MK2) <- ktr_megakaryocyte * MK1 - mkDiffFlux

    # ---- Platelets (Suppl. eqns) -----------------------------------------
    d/dt(Pnew) <- yield_platelet_megakaryocyte * mkDiffFlux - dPaging * Pnew
    d/dt(Paged) <- dPaging * Pnew -
      vmax_platelet_uptake_ashwell_morell * (Paged^hill_platelet_uptake_ashwell_morell / (km_platelet_uptake_ashwell_morell^hill_platelet_uptake_ashwell_morell + Paged^hill_platelet_uptake_ashwell_morell)) -
      dPimmune * Paged

    # ---- Thrombopoietin: liver, blood, bone marrow (Suppl. eqns) ---------
    d/dt(TL) <- basalT +
      kprod_tpo_il6_jak1 * (IL6tpo / (km_il6_jak1_tpo + IL6tpo)) +
      kprod_tpo_platelet_jak2 * (Paged_tpo^hill_platelet_uptake_ashwell_morell / (km_platelet_uptake_ashwell_morell^hill_platelet_uptake_ashwell_morell + Paged_tpo^hill_platelet_uptake_ashwell_morell)) -
      k_tpo_liver_blood * TL - kdeg_tpo_liver * TL
    d/dt(TB) <- k_tpo_liver_blood * TL - k_tpo_blood_marrow * TB -
      kdeg_tpo_platelet * (TB^hill_thrombopoietin_consumption / (km_tpo_consumption_platelet^hill_thrombopoietin_consumption + TB^hill_thrombopoietin_consumption)) * (Pnew + f_tpo_consumption_aged_platelet * Paged) -
      kdeg_tpo_blood * TB
    d/dt(TBM) <- k_tpo_blood_marrow * TB -
      kdeg_tpo_precursor * (TBM^hill_thrombopoietin_consumption / (km_tpo_consumption_precursor^hill_thrombopoietin_consumption + TBM^hill_thrombopoietin_consumption)) * fConsume * (MKtot + MBtot) -
      kdeg_tpo_marrow * TBM

    # ---- Interleukin-6 (Suppl. eqns) -------------------------------------
    d/dt(IL6) <- basalIL6 - kdeg_il6 * IL6

    # ---- Derived outputs --------------------------------------------------
    PLT <- Pnew + Paged # total circulating platelet count (cells/nL)
    TPOblood <- TB # blood thrombopoietin concentration (ng/mL)

    # ---- Initial conditions (Table S1, "Initial Values") -----------------
    MB(0) <- 0.1
    MB1(0) <- 0.1
    MB2(0) <- 0.1
    MK(0) <- 0.25
    MK1(0) <- 0.25
    MK2(0) <- 0.25
    Pnew(0) <- 120
    Paged(0) <- 140
    TL(0) <- 0.05
    TB(0) <- 0.2
    TBM(0) <- 0.12
    IL6(0) <- 0.3
  })
}
