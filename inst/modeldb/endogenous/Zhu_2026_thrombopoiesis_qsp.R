Zhu_2026_thrombopoiesis_qsp <- function() {
  description <- paste(
    "QSP. Mechanistic eight-state ODE model of human thrombopoiesis and",
    "platelet engraftment after autologous hematopoietic stem cell",
    "transplantation (ASCT). Tracks seven sequential thrombopoietic",
    "maturation stages -- hematopoietic stem cells (hsc), multipotent",
    "progenitors (mpp), common myeloid progenitors (cmp),",
    "megakaryocyte-erythroid progenitors (mep), megakaryoblasts (mkb),",
    "megakaryocytes (mk), and newly produced circulating platelets",
    "(plt_new) -- plus exponentially declining residual pre-ASCT platelets",
    "(plt_res), all in cells/kg body weight. Two thrombopoietin-inspired",
    "first-order Hill negative-feedback signals (sp, sa) driven by total",
    "circulating platelets (plt_new + plt_res) regulate progenitor",
    "proliferation rates and self-renewal fractions. Derived clinical",
    "outputs convert total and newly produced platelet counts to cells/nL",
    "assuming 70 kg body weight and 5 L blood volume. Default ini() values",
    "are the average-patient fit to 53 ASCT patients (Table 1) with mean",
    "mobilized peripheral blood CD34+ graft initial conditions (Table S5",
    "and authors' Simulation_fit.py); no IIV or residual-error model is",
    "reported (deterministic nonlinear least-squares fit in MATLAB fmincon).",
    sep = " "
  )
  reference <- paste(
    "Zhu C, Wilms GM, Wilop S, Gezer DN, Jost E, Bruemmendorf TH,",
    "Koschmieder S, Stiehl T. Mechanistic mathematical modeling links low",
    "graft CD34+ progenitor numbers to delayed platelet engraftment after",
    "ASCT. iScience. 2026;29(12):118191. doi:10.1016/j.isci.2026.118191.",
    "PMID: 43105984; PMCID: PMC13814531.",
    "ODEs: Equations 1-10 (STAR Methods, Method details) and PlateletsModel.py.",
    "Average-patient parameters: Table 1 and config/params.yaml (params_avg).",
    "Equilibrium counts and literature references: Table 2 and Table S3.",
    "Graft subset composition and fitting constraints: Tables S5-S6.",
    "Individual fast/slow patient fits: Tables S1-S2 and",
    "https://github.com/Shelly9018/asct_plt.",
    sep = " "
  )
  vignette <- "Zhu_2026_thrombopoiesis_qsp"

  # Seven sequential thrombopoietic maturation stages plus residual pre-ASCT
  # platelets (paper states c1-c8). Role-based biological names follow the
  # Wilson_2020_hematopoiesis_invitro / Koride_2019_plateletHomeostasis_qsp
  # pattern; none maps to a classical PK compartment canonical.
  paper_specific_compartments <- c(
    "hsc",
    "mpp",
    "cmp",
    "mep",
    "mkb",
    "mk",
    "plt_new",
    "plt_res"
  )

  paper_specific_parameters <- c(
    "prolif_hsc",
    "prolif_mpp",
    "prolif_cmp",
    "prolif_mep",
    "kendo_mkb",
    "kendo_mk",
    "renew_hsc",
    "renew_mpp",
    "renew_cmp",
    "renew_mep",
    "kfb_prolif",
    "kfb_renew",
    "kclear_plt",
    "kdecline_plt",
    "kshed_mk",
    "init_hsc",
    "init_mpp",
    "init_cmp",
    "init_mep",
    "init_mkb",
    "init_mk",
    "init_plt_new",
    "init_plt_res"
  )

  units <- list(
    time = "day",
    dosing = "none (ASCT CD34+ graft enters via t = 0 initial conditions in cells/kg)",
    concentration = "cells/nL"
  )

  # Specimen notes: marrow progenitor and precursor compartments (hsc through
  # mk) are unsampled physiological cell pools ("not applicable" in
  # conventions$specimenVocabulary); circulating platelets (plt_new, plt_res)
  # are blood cells ("blood cell"). All eight states are in cells/kg body
  # weight per STAR Methods (Table 2, Table S3).
  compartmentData <- list(
    hsc = list(
      analyte = "hematopoietic stem cells (paper state c1)",
      units = "cells/kg",
      specimen = "not applicable",
      verified = TRUE
    ),
    mpp = list(
      analyte = "multipotent progenitors (paper state c2)",
      units = "cells/kg",
      specimen = "not applicable",
      verified = TRUE
    ),
    cmp = list(
      analyte = "common myeloid progenitors (paper state c3)",
      units = "cells/kg",
      specimen = "not applicable",
      verified = TRUE
    ),
    mep = list(
      analyte = "megakaryocyte-erythroid progenitors (paper state c4)",
      units = "cells/kg",
      specimen = "not applicable",
      verified = TRUE
    ),
    mkb = list(
      analyte = "megakaryoblasts (paper state c5)",
      units = "cells/kg",
      specimen = "not applicable",
      verified = TRUE
    ),
    mk = list(
      analyte = "megakaryocytes (paper state c6)",
      units = "cells/kg",
      specimen = "not applicable",
      verified = TRUE
    ),
    plt_new = list(
      analyte = "newly produced circulating platelets (paper state c7)",
      units = "cells/kg",
      specimen = "blood cell",
      verified = TRUE
    ),
    plt_res = list(
      analyte = "residual pre-ASCT circulating platelets (paper state c8)",
      units = "cells/kg",
      specimen = "blood cell",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 53L,
    n_studies = 1L,
    age_range = "26-73 years",
    age_median = "58 years",
    sex_female_pct = 47,
    disease_state = paste(
      "Patients undergoing autologous peripheral blood hematopoietic stem",
      "cell transplantation (ASCT): multiple myeloma (n = 27), non-Hodgkin",
      "lymphoma (n = 22), and Hodgkin lymphoma (n = 4)."
    ),
    dose_range = paste(
      "Transfused peripheral blood CD34+ graft dose 1e6 to 8e6 cells/kg",
      "(mean 3.46e6/kg in paper text; 3.47e6/kg in Simulation_fit.py; no",
      "patients between 6e6 and 7e6/kg). All patients received standard",
      "post-transplant G-CSF per institutional protocol."
    ),
    regions = "Germany (RWTH Aachen University Hospital, 2014-2021)",
    notes = paste(
      "Retrospective clinical cohort of 53 adult patients (28 male [53%],",
      "25 female [47%]) with longitudinal platelet counts from day -30 to",
      "day +100 relative to ASCT (day 0). Average-patient parameters",
      "(Table 1) were fitted to the 53-patient daily mean platelet curve",
      "constrained to healthy bone marrow equilibrium counts from the",
      "literature (Table 2, Table S3; assuming 70 kg body weight and 5 L",
      "blood volume). Individual-patient fits were performed in 42 of 53",
      "patients (14 fast engrafting, 28 slow engrafting; Tables S1-S2 and",
      "published GitHub params.yaml); no parameter differed significantly",
      "between sexes (Mann-Whitney U, all p > 0.05)."
    )
  )

  ini({
    # =====================================================================
    # Average-patient parameter set (Table 1 and config/params.yaml
    # 'params_avg'). Per STAR Methods ('Parameter identifiability analysis')
    # and Table S6, seven parameters (p1, p2, a1, kp, ka, d7, kshed) were
    # held constant from prior literature or equilibrium relations and are
    # wrapped in fixed(); the remaining eight (p3, p4, e5, e6, a2, a3, a4,
    # kdecline) were free in the optimization.
    # =====================================================================

    # ---- Progenitor maximal proliferation rates (Table 1, Table S6) ------
    prolif_hsc <- fixed(0.027); label("Maximal proliferation rate of HSC; paper p1, from Stiehl et al. (1/day)") # Table 1 & Table S6: p1 = 0.027 /day
    prolif_mpp <- fixed(0.035); label("Maximal proliferation rate of MPP; paper p2, from Stiehl et al. (1/day)") # Table 1 & Table S6: p2 = 0.035 /day
    prolif_cmp <- 0.808; label("Maximal proliferation rate of CMP; paper p3 (1/day)") # Table 1: p3 = 0.808 /day
    prolif_mep <- 1.52; label("Maximal proliferation rate of MEP; paper p4 (1/day)") # Table 1: p4 = 1.52 /day

    # ---- Endomitosis entry and exit rates (Table 1) ----------------------
    kendo_mkb <- 0.16; label("Endomitosis entry rate constant of megakaryoblasts; paper e5 (1/day)") # Table 1: e5 = 0.16 /day
    kendo_mk <- 0.16; label("Endomitosis exit rate constant of megakaryocytes; paper e6 (1/day)") # Table 1: e6 = 0.16 /day

    # ---- Progenitor maximal self-renewal fractions (Table 1, Table S6) ---
    renew_hsc <- fixed(0.877); label("Maximal self-renewal fraction of HSC; paper a1, from Stiehl et al. (unitless)") # Table 1 & Table S6: a1 = 0.877
    renew_mpp <- 0.854; label("Maximal self-renewal fraction of MPP; paper a2 (unitless)") # Table 1 & params_avg: a2 = 0.854
    renew_cmp <- 0.853; label("Maximal self-renewal fraction of CMP; paper a3 (unitless)") # Table 1: a3 = 0.853
    renew_mep <- 0.688; label("Maximal self-renewal fraction of MEP; paper a4 (unitless)") # Table 1: a4 = 0.688

    # ---- TPO-inspired negative feedback constants (Table 1, Table S6) ----
    kfb_prolif <- fixed(1.4e-9); label("Negative-feedback constant regulating proliferation rate; paper kp (kg/cell)") # Table 1 & Table S6: kp = 1.4e-9 kg
    kfb_renew <- fixed(5.4e-11); label("Negative-feedback constant regulating self-renewal fraction; paper ka (kg/cell)") # Table 1 & Table S6: ka = 5.4e-11 kg

    # ---- Platelet clearance and megakaryocyte shedding (Table 1, Table S6)
    kclear_plt <- fixed(0.19); label("Clearance rate constant of newly produced platelets; paper d7, from Harker et al. (1/day)") # Table 1 & Table S6: d7 = 0.19 /day
    kdecline_plt <- 0.345; label("Clearance rate constant of residual pre-ASCT platelets; paper kdecline (1/day)") # Table 1: kdecline = 0.345 /day
    kshed_mk <- fixed(1037); label("Number of platelets shed per mature megakaryocyte; paper kshed, from Harker et al. (unitless)") # Table 1 & Table S6: kshed = 1037

    # ---- Initial conditions at t = 0, day of ASCT (STAR Methods, Table S5, Simulation_fit.py)
    # Authors' Simulation_fit.py uses mean graft CD34+ = 3.47e6 cells/kg
    # multiplied by Scala et al. mobilized PB CD34+ fractions (Table S5:
    # 4.08% HSC, 7.19% MPP, 28.39% CMP, 14.84% MEP) and day-0 mean platelet
    # count 196.8107065 /nL (data_average.csv) converted by 5e9 nL / 70 kg.
    # STAR Methods text prints these rounded to 1.41e5, 2.49e5, 9.84e5,
    # 5.15e5, and 1.4e10 cells/kg. Override via rxSolve(params = ...) for
    # virtual graft trials (Fig. 4) or healthy-equilibrium checks (Table 2).
    init_hsc <- fixed(3.47e6 * 0.0408); label("Initial HSC count in ASCT graft (cells/kg)") # Simulation_fit.py & Table S5: 3.47e6 * 0.0408 = 141576 (STAR Methods: 1.41e5/kg)
    init_mpp <- fixed(3.47e6 * 0.0719); label("Initial MPP count in ASCT graft (cells/kg)") # Simulation_fit.py & Table S5: 3.47e6 * 0.0719 = 249493 (STAR Methods: 2.49e5/kg)
    init_cmp <- fixed(3.47e6 * 0.2839); label("Initial CMP count in ASCT graft (cells/kg)") # Simulation_fit.py & Table S5: 3.47e6 * 0.2839 = 985133 (STAR Methods: 9.84e5/kg)
    init_mep <- fixed(3.47e6 * 0.1484); label("Initial MEP count in ASCT graft (cells/kg)") # Simulation_fit.py & Table S5: 3.47e6 * 0.1484 = 514948 (STAR Methods: 5.15e5/kg)
    init_mkb <- fixed(0); label("Initial megakaryoblast count at ASCT (cells/kg)") # STAR Methods & Table S5: 0 in CD34+ graft
    init_mk <- fixed(0); label("Initial megakaryocyte count at ASCT (cells/kg)") # STAR Methods & Table S5: 0 in CD34+ graft
    init_plt_new <- fixed(0); label("Initial newly produced platelet count at ASCT (cells/kg)") # STAR Methods & Table S5: 0 newly produced platelets at day 0
    init_plt_res <- fixed(196.8107065 * 5e9 / 70); label("Initial residual pre-ASCT platelet count (cells/kg)") # Simulation_fit.py & data_average.csv day 0: 196.8107065 * 5e9 / 70 (STAR Methods: 197/nL -> 1.4e10/kg)
  })

  model({
    # 1. Thrombopoietin-inspired negative feedback signals (Eqs. 9-10)
    plt_total <- plt_new + plt_res
    sp <- 1 / (1 + kfb_prolif * plt_total)
    sa <- 1 / (1 + kfb_renew * plt_total)

    # 2. Seven-stage thrombopoiesis ODEs and residual pre-ASCT platelets (Eqs. 1-8)
    d/dt(hsc) <- (2 * renew_hsc * sa - 1) * prolif_hsc * sp * hsc
    d/dt(mpp) <- (2 * renew_mpp * sa - 1) * prolif_mpp * sp * mpp +
      2 * (1 - renew_hsc * sa) * prolif_hsc * sp * hsc
    d/dt(cmp) <- (2 * renew_cmp * sa - 1) * prolif_cmp * sp * cmp +
      2 * (1 - renew_mpp * sa) * prolif_mpp * sp * mpp
    d/dt(mep) <- (2 * renew_mep * sa - 1) * prolif_mep * sp * mep +
      2 * (1 - renew_cmp * sa) * prolif_cmp * sp * cmp
    d/dt(mkb) <- 2 * (1 - renew_mep * sa) * prolif_mep * sp * mep -
      kendo_mkb * mkb
    d/dt(mk) <- kendo_mkb * mkb - kendo_mk * mk
    d/dt(plt_new) <- kshed_mk * kendo_mk * mk - kclear_plt * plt_new
    d/dt(plt_res) <- -kdecline_plt * plt_res

    # 3. Initial conditions (day 0 = time of ASCT infusion)
    hsc(0) <- init_hsc
    mpp(0) <- init_mpp
    cmp(0) <- init_cmp
    mep(0) <- init_mep
    mkb(0) <- init_mkb
    mk(0) <- init_mk
    plt_new(0) <- init_plt_new
    plt_res(0) <- init_plt_res

    # 4. Clinical circulating platelet concentrations (cells/nL)
    # Conversion assumes 70 kg average body weight and 5 L (= 5e9 nL) blood
    # volume (Table S3; Simulation_fit.py): (cells/kg) * 70 / 5e9 = cells/nL.
    PLT <- plt_total * 70 / 5e9
    PLT_new <- plt_new * 70 / 5e9
  })
}
