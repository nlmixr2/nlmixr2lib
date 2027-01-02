Jayachandran_2014_mercaptopurine_qsp <- function() {
  description <- "QSP. Semi-mechanistic systems-pharmacology model of oral 6-mercaptopurine (6-MP) maintenance therapy in childhood acute lymphoblastic leukemia (ALL). A four-state 6-MP metabolism model (gut, plasma, and intracellular 6-thioguanine-nucleotide [6-TGN, active] and methyl-mercaptopurine [MeMP, inactive] in red blood cells, formed by Michaelis-Menten conversion whose split is set by relative TPMT enzyme activity) drives two Friberg-type cell-production cascades through the 6-TGN concentration: leukopoiesis (circulating leukocyte count, the dose-limiting toxicity) and erythropoiesis feeding red-cell mean corpuscular volume (MCV, an efficacy surrogate). Each cascade has a proliferating pool with saturating cytokine feedback, three maturation compartments, and Hill-type 6-TGN cytotoxicity. Fifteen ODEs, deterministic average-patient fit (no IIV or residual error reported). Time in days."
  reference <- paste(
    "Jayachandran D, Rundell AE, Hannemann RE, Vik TA, Ramkrishna D.",
    "Optimal chemotherapy for leukemia: a model-based strategy for individualized treatment.",
    "PLoS One. 2014;9(10):e109623.",
    "doi:10.1371/journal.pone.0109623.",
    sep = " "
  )
  vignette <- "Jayachandran_2014_mercaptopurine_qsp"

  # Genuinely paper-mechanistic states that do not map onto a canonical
  # compartment name: the two proliferating stem/progenitor pools, the three
  # maturation compartments of each cascade, and the red-cell MCV output
  # compartment. The canonical states used alongside these are depot (6-MP in
  # gut), central (6-MP in plasma), rbc_tgn / rbc_memp (6-TGN and MeMP
  # accumulating inside red cells, the rbc_<analyte> family), circ_wbc
  # (circulating leukocytes, circ_<celltype>) and erythrocytes (red-cell count).
  paper_specific_compartments <- c(
    "prol_wbc",
    "mat_wbc1",
    "mat_wbc2",
    "mat_wbc3",
    "prol_rbc",
    "mat_rbc1",
    "mat_rbc2",
    "mat_rbc3",
    "mcv"
  )

  paper_specific_parameters <- c(
    "ECL50",
    "ECR50",
    "ELmax",
    "ERmax",
    "conv_wbc",
    "activity_tpmt",
    "kpl_max",
    "kpr_max",
    "stoich_central_rbc_memp",
    "stoich_central_rbc_tgn"
  )
  units <- list(time = "day", dosing = "pmol", concentration = "pmol/8e8 cells")
  dosing <- "depot"

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen read from the paper's Tables 1-3;
  # verified = TRUE where the paper's glossary tables name the state directly.
  compartmentData <- list(
    depot = list(analyte = "6-mercaptopurine", units = "pmol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "6-mercaptopurine", units = "pmol", specimen = "plasma", verified = TRUE),
    rbc_tgn = list(
      analyte = "6-thioguanine nucleotide",
      units = "pmol/8e8 cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    rbc_memp = list(
      analyte = "methyl-mercaptopurine",
      units = "pmol/8e8 cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    prol_wbc = list(
      analyte = "proliferating leukocyte progenitors",
      units = "cells/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    mat_wbc1 = list(
      analyte = "maturing leukocyte precursors",
      units = "cells/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    mat_wbc2 = list(
      analyte = "maturing leukocyte precursors",
      units = "cells/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    mat_wbc3 = list(
      analyte = "maturing leukocyte precursors",
      units = "cells/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    circ_wbc = list(
      analyte = "circulating leukocytes",
      units = "cells/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    prol_rbc = list(
      analyte = "proliferating erythroid progenitors",
      units = "cells/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    mat_rbc1 = list(
      analyte = "maturing erythroid precursors",
      units = "cells/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    mat_rbc2 = list(
      analyte = "maturing erythroid precursors",
      units = "cells/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    mat_rbc3 = list(
      analyte = "maturing erythroid precursors",
      units = "cells/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    erythrocytes = list(
      analyte = "circulating erythrocytes",
      units = "cells/kg",
      specimen = "whole blood",
      verified = TRUE
    ),
    mcv = list(analyte = "mean corpuscular volume", units = "fL", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "children (pediatric ALL maintenance therapy)",
    weight_range = "dose schedule assumed for a 70 kg patient (6-MP model fit)",
    sex_female_pct = NA_real_,
    disease_state = "Childhood acute lymphoblastic leukemia during 6-mercaptopurine maintenance therapy.",
    dose_range = "Standard oral 6-MP 75 mg/m2 (or 75 mg/day), titrated to a target leukocyte count.",
    regions = "United States",
    notes = paste(
      "Average-patient 6-MP and leukopoiesis parameters estimated from a 'per protocol' cohort of 8 patients",
      "reported by Hawwa et al. (refs 50, 55). MCV model parameters estimated from literature (Decaux, ref 23)",
      "and validated against de-identified MCV data from pediatric ALL patients at Riley Hospital for Children,",
      "Indianapolis (IRB 0505002519). The published model is a deterministic least-squares (genetic-algorithm) fit",
      "to average-patient data with no inter-individual variability or residual-error model; patient-specific",
      "parameters (Table 5) are individual fits, not a random-effects distribution."
    )
  )

  ini({
    # ---------------------------------------------------------------------
    # 6-MP metabolism model (Jayachandran 2014 Table 1, final values).
    # All rates per day; 6-MP amounts in pmol; 6-TGN / MeMP in pmol/8e8 RBCs.
    # Deterministic average-patient fit: every parameter is held fixed.
    # ---------------------------------------------------------------------
    lka <- fixed(log(4.8))  ; label("6-MP absorption rate from gut (1/day)")  # Table 1 ka = 4.8
    kel <- fixed(5.0)        ; label("6-MP elimination rate from plasma (1/day)")  # Table 1 ke = 5.0
    vmax_central_rbc_tgn <- fixed(29.8)      ; label("6-MP to 6-TGN maximum conversion rate (pmol/day)")  # Table 1 kpt = 29.8 (pmol 6-MP converted per day)
    km_tgn <- fixed(4.04e5) ; label("Michaelis-Menten constant for the 6-TGN pathway (pmol)")  # Table 1 Kt = 4.04e5
    vmax_central_rbc_memp <- fixed(655.8)     ; label("6-MP to MeMP maximum conversion rate (pmol/day)")  # Table 1 kpm = 655.8 (pmol 6-MP converted per day)
    km_memp <- fixed(3.28e5); label("Michaelis-Menten constant for the MeMP pathway (pmol)")  # Table 1 Km = 3.28e5
    kel_rbc_tgn <- fixed(0.0714)    ; label("6-TGN elimination rate from RBCs (1/day)")  # Table 1 kte = 0.0714
    kel_rbc_memp <- fixed(0.06)      ; label("MeMP elimination rate from RBCs (1/day)")  # Table 1 kme = 0.06
    activity_tpmt <- fixed(13)          ; label("Actual TPMT enzyme activity (U/mL)")  # Table 1 e = 13 (median; units per mL RBC)
    emax <- fixed(26)       ; label("Maximum TPMT enzyme activity (U/mL)")  # Table 1 emax = 26 (units per mL RBC)
    stoich_central_rbc_tgn <- fixed(1)         ; label("Stoichiometric coefficient for 6-TGN conversion (unitless)")  # Table 1 nu_pt = 1 (pmol 6-TGN per pmol 6-MP/8e8 RBCs; unit-consistency factor)
    stoich_central_rbc_memp <- fixed(1)         ; label("Stoichiometric coefficient for MeMP conversion (unitless)")  # Table 1 nu_pm = 1 (pmol MeMP per pmol 6-MP/8e8 RBCs; unit-consistency factor)

    # ---------------------------------------------------------------------
    # Leukopoiesis model (Jayachandran 2014 Table 2, final values).
    # Progenitor / precursor amounts in cells/kg; circulating leukocytes in
    # cells/L blood (converted with conv_wbc, see model()).
    # ---------------------------------------------------------------------
    kpl_max <- fixed(0.3287) ; label("Maximum leukocyte-progenitor proliferation rate (1/day)")  # Table 2 kpl_max = 0.3287
    ic50_circ_wbc <- fixed(8.2e9)      ; label("Leukocyte feedback parameter (cells/L)")  # Table 2 rho = 8.2e9 (cells per liter blood)
    hill_feedback_leukocyte <- fixed(0.4368)  ; label("Steepness parameter for leukocyte feedback (unitless)")  # Table 2 gamma_l = 0.4368
    ELmax <- fixed(0.0782)   ; label("Maximum 6-TGN effect on leukocyte progenitors (1/day)")  # Table 2 ELmax = 0.0782
    ECL50 <- fixed(84)       ; label("6-TGN concentration for half-maximal leukocyte effect (pmol/8e8 cells)")  # Table 2 ECL50 = 84 (pmol/8e8 RBCs)
    ktr_leukocyte <- fixed(0.1207)     ; label("Leukocyte inter-compartmental transfer rate (1/day)")  # Table 2 ktl = 0.1207
    kdeath_leukocyte <- fixed(0.5346)     ; label("Clearance rate of circulating leukocytes (1/day)")  # Table 2 kdl = 0.5346

    # ---------------------------------------------------------------------
    # Erythropoiesis / MCV model (Jayachandran 2014 Table 3, final values).
    # Erythroid amounts and circulating erythrocytes in cells/kg; MCV in fL.
    # ---------------------------------------------------------------------
    kpr_max <- fixed(1.4)    ; label("Maximum erythroid-progenitor proliferation rate (1/day)")  # Table 3 kpr_max = 1.4
    ic50_feedback_erythrocytes <- fixed(4.02e11)    ; label("Erythrocyte feedback parameter (cells/kg)")  # Table 3 psi = 4.02e11
    hill_feedback_erythrocytes <- fixed(0.1)     ; label("Steepness parameter for erythrocyte feedback (unitless)")  # Table 3 gamma_r = 0.1
    ERmax <- fixed(0.0022)   ; label("Maximum 6-TGN effect on erythroid progenitors (1/day)")  # Table 3 ERmax = 0.0022
    ECR50 <- fixed(82.2)     ; label("6-TGN concentration for half-maximal erythroid effect (pmol/8e8 cells)")  # Table 3 ECR50 = 82.2 (pmol/8e8 RBCs)
    ktr <- fixed(0.702)      ; label("Erythroid inter-compartmental transfer rate (1/day)")  # Table 3 ktr = 0.702
    kdeg_erythrocytes <- fixed(0.0085)     ; label("Clearance rate of circulating erythrocytes (1/day)")  # Table 3 kdr = 0.0085
    slope_6tgn_mcv <- fixed(0.055)    ; label("Empiric coefficient for 6-TGN effect on MCV (fL*8e8 cells/pmol)")  # Table 3 alpha = 0.055 (fL per pmol/8e8 RBCs)
    rbase_mcv <- fixed(85)          ; label("Baseline (untreated) MCV (fL)")  # Table 3 M0 = 85

    # Unit-conversion factor applied to the leukocyte inflow so that the
    # circulating-leukocyte compartment carries cells/L blood while the
    # bone-marrow pools carry cells/kg (Results section 3.1.2: 'A conversion
    # factor of 15.5 kg/liter of blood was used to convert the cells per kg to
    # cells per liter blood in the equation for leukocytes'). The printed
    # Eqn. 4 omits this factor; the text states it was applied.
    conv_wbc <- fixed(15.5)  ; label("Leukocyte cells/kg to cells/L conversion (kg/L)")  # Results 3.1.2
  })

  model({
    # Relative TPMT enzyme activity (Eqn. 3). A fraction erel of 6-MP is
    # methylated to MeMP (TPMT pathway); the remaining (1 - erel) forms
    # active 6-TGN (HGPRT pathway).
    erel <- activity_tpmt / emax
    ka <- exp(lka)

    # Saturating cytokine feedback on progenitor proliferation (Eqn. 5 for
    # leukocytes, Eqn. 8 for erythrocytes): proliferation is amplified when the
    # circulating count falls below the feedback set-point.
    kpl <- kpl_max * ic50_circ_wbc^hill_feedback_leukocyte / (ic50_circ_wbc^hill_feedback_leukocyte + circ_wbc^hill_feedback_leukocyte)
    kpr <- kpr_max * ic50_feedback_erythrocytes^hill_feedback_erythrocytes / (ic50_feedback_erythrocytes^hill_feedback_erythrocytes + erythrocytes^hill_feedback_erythrocytes)

    # Hill-type 6-TGN cytotoxicity on the proliferating pools (Eqn. 6 for
    # leukocytes, Eqn. 9 for erythrocytes); driven by intracellular 6-TGN.
    ELdrug <- ELmax * rbc_tgn / (ECL50 + rbc_tgn)
    ERdrug <- ERmax * rbc_tgn / (ECR50 + rbc_tgn)

    # 6-MP metabolism (Eqn. 2). 6-MP is absorbed into plasma, eliminated by
    # first-pass routes, and converted intracellularly (Michaelis-Menten) into
    # active 6-TGN and inactive MeMP, which are eliminated from RBCs.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central -
      vmax_central_rbc_tgn * (1 - erel) * central / (km_tgn + central) -
      vmax_central_rbc_memp * erel * central / (km_memp + central)
    d/dt(rbc_tgn) <- stoich_central_rbc_tgn * vmax_central_rbc_tgn * (1 - erel) * central / (km_tgn + central) - kel_rbc_tgn * rbc_tgn
    d/dt(rbc_memp) <- stoich_central_rbc_memp * vmax_central_rbc_memp * erel * central / (km_memp + central) - kel_rbc_memp * rbc_memp

    # Leukopoiesis (Eqn. 4): proliferating pool under feedback and drug effect,
    # three maturation compartments, and the circulating leukocyte pool. The
    # 15.5 kg/L factor converts the bone-marrow inflow (cells/kg) to the
    # circulating units (cells/L blood).
    d/dt(prol_wbc) <- kpl * prol_wbc - ELdrug * prol_wbc - ktr_leukocyte * prol_wbc
    d/dt(mat_wbc1) <- ktr_leukocyte * prol_wbc - ktr_leukocyte * mat_wbc1
    d/dt(mat_wbc2) <- ktr_leukocyte * mat_wbc1 - ktr_leukocyte * mat_wbc2
    d/dt(mat_wbc3) <- ktr_leukocyte * mat_wbc2 - ktr_leukocyte * mat_wbc3
    d/dt(circ_wbc) <- conv_wbc * ktr_leukocyte * mat_wbc3 - kdeath_leukocyte * circ_wbc

    # Erythropoiesis and MCV dynamics (Eqn. 7). The erythroid cascade mirrors
    # leukopoiesis; MCV rises with the inflow of new (larger, 6-TGN-enlarged)
    # cells and falls with erythrocyte death.
    d/dt(prol_rbc) <- kpr * prol_rbc - ERdrug * prol_rbc - ktr * prol_rbc
    d/dt(mat_rbc1) <- ktr * prol_rbc - ktr * mat_rbc1
    d/dt(mat_rbc2) <- ktr * mat_rbc1 - ktr * mat_rbc2
    d/dt(mat_rbc3) <- ktr * mat_rbc2 - ktr * mat_rbc3
    d/dt(erythrocytes) <- ktr * mat_rbc3 - kdeg_erythrocytes * erythrocytes
    d/dt(mcv) <- ((slope_6tgn_mcv * rbc_tgn + rbase_mcv) * ktr * mat_rbc3 - kdeg_erythrocytes * mcv * erythrocytes) / erythrocytes

    # Untreated steady-state initial conditions, derived in closed form from
    # the feedback relations (proliferation balances transfer when kpl = ktl
    # and kpr = ktr). The three maturation compartments equal the proliferating
    # pool at steady state; the circulating pools follow from their clearance.
    prol_wbc(0) <- kdeath_leukocyte * (ic50_circ_wbc * ((kpl_max / ktr_leukocyte) - 1)^(1 / hill_feedback_leukocyte)) / (conv_wbc * ktr_leukocyte)
    mat_wbc1(0) <- kdeath_leukocyte * (ic50_circ_wbc * ((kpl_max / ktr_leukocyte) - 1)^(1 / hill_feedback_leukocyte)) / (conv_wbc * ktr_leukocyte)
    mat_wbc2(0) <- kdeath_leukocyte * (ic50_circ_wbc * ((kpl_max / ktr_leukocyte) - 1)^(1 / hill_feedback_leukocyte)) / (conv_wbc * ktr_leukocyte)
    mat_wbc3(0) <- kdeath_leukocyte * (ic50_circ_wbc * ((kpl_max / ktr_leukocyte) - 1)^(1 / hill_feedback_leukocyte)) / (conv_wbc * ktr_leukocyte)
    circ_wbc(0) <- ic50_circ_wbc * ((kpl_max / ktr_leukocyte) - 1)^(1 / hill_feedback_leukocyte)
    prol_rbc(0) <- kdeg_erythrocytes * (ic50_feedback_erythrocytes * ((kpr_max / ktr) - 1)^(1 / hill_feedback_erythrocytes)) / ktr
    mat_rbc1(0) <- kdeg_erythrocytes * (ic50_feedback_erythrocytes * ((kpr_max / ktr) - 1)^(1 / hill_feedback_erythrocytes)) / ktr
    mat_rbc2(0) <- kdeg_erythrocytes * (ic50_feedback_erythrocytes * ((kpr_max / ktr) - 1)^(1 / hill_feedback_erythrocytes)) / ktr
    mat_rbc3(0) <- kdeg_erythrocytes * (ic50_feedback_erythrocytes * ((kpr_max / ktr) - 1)^(1 / hill_feedback_erythrocytes)) / ktr
    erythrocytes(0) <- ic50_feedback_erythrocytes * ((kpr_max / ktr) - 1)^(1 / hill_feedback_erythrocytes)
    mcv(0) <- rbase_mcv

    # Reported model outputs (Jayachandran 2014). The deterministic average-
    # patient model is published without a residual-error model, so these are
    # simulation outputs rather than fitted endpoints.
    tgn <- rbc_tgn           # active metabolite 6-TGN (pmol/8e8 RBCs), Figs 4A, 7
    memp <- rbc_memp         # inactive metabolite MeMP (pmol/8e8 RBCs), Fig 4B
    leukocytes <- circ_wbc   # circulating leukocyte count (cells/L blood), Figs 5, 8
    deltaMCV <- mcv - rbase_mcv     # change in MCV from baseline (fL), Figs 6, 9
  })
}
