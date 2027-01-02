Burghaus_2014_warfarin_qsp <- function() {
  description <- paste(
    "QSP. Warfarin action-and-decay turnover module of the Burghaus 2011 blood-coagulation",
    "quantitative systems pharmacology model, as extended by Burghaus 2014 to study a warfarin",
    "to rivaroxaban switch. Warfarin pharmacokinetics are represented implicitly by effective",
    "R- and S-warfarin concentrations (arbitrary units) that decay exponentially after",
    "discontinuation; together they inhibit the synthesis of the six vitamin K-dependent",
    "coagulation proteins (Factors II, VII, IX, X, protein C, protein S), each modelled as a",
    "first-order turnover pool holding its drug-free steady state. A single pre-factor",
    "W = 1 / (1 + (R-warfarin + 3.25 * S-warfarin)^2) scales every synthesis rate; the square",
    "reflects the two warfarin-inhibited steps of the vitamin K hydroquinone/epoxide cycle and",
    "3.25 is the S- over R-warfarin potency ratio. The model outputs the factor concentrations",
    "relative to their drug-free baseline (Figure 2); it does NOT compute the downstream",
    "prothrombin time / INR, which in the source requires the full Burghaus 2011 coagulation",
    "cascade (distributed only as an encrypted MoBi binary, a separate model and out of scope here)."
  )
  reference <- paste(
    "Burghaus R, Coboeken K, Gaub T, Niederalt C, Sensse A, Siegmund HU, Weiss W, Mueck W,",
    "Tanigawa T, Lippert J. Computational investigation of potential dosing schedules for a",
    "switch of medication from warfarin to rivaroxaban-an oral, direct Factor Xa inhibitor.",
    "Front Physiol. 2014;5:417. doi:10.3389/fphys.2014.00417.",
    "Turnover reactions, baseline concentrations and half-lives from Table 1 (A, B, C);",
    "warfarin pre-factor W and S-warfarin potency from the Methods (Turnover model section);",
    "the effective warfarin value 0.4 (reproducing a steady-state INR of 2.5) from the Results.",
    "Structural parentage: Burghaus R, Coboeken K, Gaub T, et al. Evaluation of the efficacy",
    "and safety of rivaroxaban using a computer model for blood coagulation.",
    "PLoS One. 2011;6(4):e17626. doi:10.1371/journal.pone.0017626.",
    "The authors' MoBi/Matlab model code is Supplementary Material 1 of the 2014 paper."
  )
  vignette <- "Burghaus_2014_warfarin_qsp"

  paper_specific_compartments <- c(
    "factor_ii",
    "factor_vii",
    "factor_ix",
    "factor_x",
    "protein_c",
    "protein_s",
    "warfarin_r",
    "warfarin_s"
  )

  # Time in hours (Table 1C half-lives converted from seconds, e.g. 205200 s = 57 h).
  # The vitamin K-dependent factor states hold plasma concentrations in mol/L
  # (Table 1B). The two warfarin enantiomer states carry EFFECTIVE concentrations
  # in arbitrary units of unknown proportionality to the in vivo warfarin
  # concentration (Table 1B footnote); they are not a dose-driven PK compartment.
  paper_specific_parameters <- c("s_potency", "warfarin0")
  units <- list(time = "h", dosing = "mg", concentration = "mol/L")

  compartmentData <- list(
    warfarin_r = list(
      analyte = "R-warfarin (effective)",
      units = "arbitrary units",
      specimen = "plasma",
      verified = TRUE
    ),
    warfarin_s = list(
      analyte = "S-warfarin (effective)",
      units = "arbitrary units",
      specimen = "plasma",
      verified = TRUE
    ),
    factor_ii = list(
      analyte = "coagulation Factor II (prothrombin)",
      units = "mol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    factor_vii = list(analyte = "coagulation Factor VII", units = "mol/L", specimen = "plasma", verified = TRUE),
    factor_ix = list(analyte = "coagulation Factor IX", units = "mol/L", specimen = "plasma", verified = TRUE),
    factor_x = list(analyte = "coagulation Factor X", units = "mol/L", specimen = "plasma", verified = TRUE),
    protein_c = list(analyte = "protein C", units = "mol/L", specimen = "plasma", verified = TRUE),
    protein_s = list(analyte = "protein S (free)", units = "mol/L", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human (in silico; typical-value deterministic simulation, no clinical data fitted)",
    n_subjects = 0L,
    n_studies = 0L,
    disease_state = paste(
      "Virtual adults with atrial fibrillation on chronic warfarin anticoagulation being",
      "switched to rivaroxaban. The turnover model is a typical-value mechanistic module: it",
      "carries no inter-individual variability and no residual error. Its drug-free baseline",
      "factor concentrations are literature average plasma values (Hockin 2002 for the",
      "procoagulant factors, Bungay 2003 for protein C/S), and the factor half-lives are",
      "typical human values (Wittkowsky 2003)."
    ),
    ethnicity_note = paste(
      "The base parameterisation is for Caucasian patients. The paper also simulates Japanese",
      "patients, for whom the ONLY turnover-model change is a shorter S-warfarin half-life,",
      "obtained by scaling the Caucasian value by the relative S-warfarin clearance 469.4/654.3",
      "(Takahashi 2006); the reduced Factor VII pre-activation reported for Japanese patients",
      "(0.5% vs 1.0%) acts in the downstream coagulation cascade, not in this turnover module.",
      "Reproduce the Japanese scenario by overriding lkel_warfarin_s (see the vignette)."
    ),
    warfarin_halflife_note = paste(
      "Typical (median) warfarin half-lives are R-warfarin 45 h and S-warfarin 29 h (Table 1C).",
      "The paper also explores slow (R 70 h, S 52 h) and fast (R 20 h, S 18 h) decay as a",
      "sensitivity analysis (Methods). A later passage (Figure 9 text) mislabels the typical",
      "R-warfarin half-life as 20 h; Table 1C and the Methods corridor paragraph agree on 45 h,",
      "which is used here."
    ),
    dose_range = paste(
      "No warfarin dose is administered: therapy is represented by the effective warfarin",
      "starting value (0.4 arbitrary units reproduces a steady-state INR of 2.5). Discontinuation",
      "is simulated as exponential decay of the two enantiomers over about 10 days (240 h)."
    ),
    notes = paste(
      "Baseline (drug-free) factor concentrations, mol/L (Table 1B): Factor II 1.40e-6,",
      "Factor VII 1.00e-8, Factor IX 9.00e-8, Factor X 1.60e-7, protein C 6.00e-8,",
      "protein S 1.40e-7. Protein S is the free plasma fraction (40% of total)."
    )
  )

  ini({
    # ===============================================================
    # Drug-free baseline (normal) plasma concentrations of the six
    # vitamin K-dependent proteins (mol/L). These are the k_F in the
    # Table 1A formation kinetics: at no warfarin (W = 1) each pool
    # sits at its baseline, so k_F IS the drug-free steady state.
    # Burghaus 2014 Table 1B. Not estimated -- literature values.
    # ===============================================================
    bl_ii <- fixed(1.40e-6); label("Drug-free baseline Factor II (prothrombin) concentration (mol/L)") # Table 1B
    bl_vii <- fixed(1.00e-8); label("Drug-free baseline Factor VII concentration (mol/L)") # Table 1B
    bl_ix <- fixed(9.00e-8); label("Drug-free baseline Factor IX concentration (mol/L)") # Table 1B
    rbase_factor_x <- fixed(1.60e-7); label("Drug-free baseline Factor X concentration (mol/L)") # Table 1B
    bl_pc <- fixed(6.00e-8); label("Drug-free baseline protein C concentration (mol/L)") # Table 1B
    bl_ps <- fixed(1.40e-7); label("Drug-free baseline protein S (free) concentration (mol/L)") # Table 1B

    # ===============================================================
    # First-order turnover (synthesis = degradation) rate constants,
    # kdeg = ln(2) / t-half, log-transformed (1/h). Half-lives from
    # Burghaus 2014 Table 1C (converted from seconds; e.g. Factor II
    # 205200 s = 57 h). Degradation and formation share the same rate
    # constant per Table 1A. Not estimated -- literature half-lives
    # (Wittkowsky 2003).
    # ===============================================================
    lkdeg_ii <- fixed(log(log(2) / 57)); label("Factor II turnover rate constant; t-half 57 h (1/h)") # Table 1C
    lkdeg_vii <- fixed(log(log(2) / 5)); label("Factor VII turnover rate constant; t-half 5 h (1/h)") # Table 1C
    lkdeg_ix <- fixed(log(log(2) / 25.5)); label("Factor IX turnover rate constant; t-half 25.5 h (1/h)") # Table 1C
    lkdeg_x <- fixed(log(log(2) / 37.5)); label("Factor X turnover rate constant; t-half 37.5 h (1/h)") # Table 1C
    lkdeg_pc <- fixed(log(log(2) / 9)); label("Protein C turnover rate constant; t-half 9 h (1/h)") # Table 1C
    lkdeg_ps <- fixed(log(log(2) / 60)); label("Protein S turnover rate constant; t-half 60 h (1/h)") # Table 1C

    # ===============================================================
    # Effective warfarin enantiomer decay (elimination) rate
    # constants, kel = ln(2) / t-half, log-transformed (1/h). Typical
    # (median) half-lives: R-warfarin 45 h (162000 s), S-warfarin 29 h
    # (104400 s). Burghaus 2014 Table 1C. For Japanese patients scale
    # the S-warfarin value by 469.4/654.3 (see population metadata).
    # ===============================================================
    lkel_warfarin_r <- fixed(log(log(2) / 45)); label("Effective R-warfarin decay rate constant; t-half 45 h (1/h)") # Table 1C
    lkel_warfarin_s <- fixed(log(log(2) / 29)); label("Effective S-warfarin decay rate constant; t-half 29 h (1/h)") # Table 1C

    # ===============================================================
    # Warfarin inhibition pre-factor constants. W reduces every factor
    # synthesis rate: W = 1 / (1 + (R-warfarin + s_potency*S-warfarin)^2).
    # s_potency is the S- over R-warfarin potency ratio; the square
    # captures the two warfarin-inhibited steps of the vitamin K cycle
    # (Burghaus 2014 Methods, Turnover model section). warfarin0 is the
    # effective warfarin concentration at discontinuation, equal for
    # both enantiomers (racemic 1:1); 0.4 reproduces a steady-state INR
    # of 2.5 (Results; Figure 2).
    # ===============================================================
    s_potency <- fixed(3.25); label("S- over R-warfarin inhibitory potency ratio (unitless)") # Methods, W equation
    warfarin0 <- fixed(0.4); label("Effective warfarin per enantiomer at discontinuation, arbitrary units; INR 2.5 base case (unitless)") # Results; Figure 2
  })

  model({
    # Turnover rate constants (1/h) and warfarin decay rate constants.
    kdeg_ii <- exp(lkdeg_ii)
    kdeg_vii <- exp(lkdeg_vii)
    kdeg_ix <- exp(lkdeg_ix)
    kdeg_x <- exp(lkdeg_x)
    kdeg_pc <- exp(lkdeg_pc)
    kdeg_ps <- exp(lkdeg_ps)
    kel_warfarin_r <- exp(lkel_warfarin_r)
    kel_warfarin_s <- exp(lkel_warfarin_s)

    # Starting (steady-state warfarin) suppression of factor synthesis,
    # evaluated at the discontinuation initial warfarin levels
    # (R = S = warfarin0). With warfarin0 = 0.4 and s_potency = 3.25 this
    # is 1 / (1 + (0.4 + 3.25*0.4)^2) = 1 / (1 + 1.7^2) = 0.257, i.e. the
    # factors start at ~30% of baseline (Results; Figure 2).
    w_suppress0 <- 1 / (1 + (warfarin0 + s_potency * warfarin0)^2)

    # Initial conditions: warfarin enantiomers at their discontinuation
    # value; each factor at its warfarin-suppressed steady state.
    warfarin_r(0) <- warfarin0
    warfarin_s(0) <- warfarin0
    factor_ii(0) <- bl_ii * w_suppress0
    factor_vii(0) <- bl_vii * w_suppress0
    factor_ix(0) <- bl_ix * w_suppress0
    factor_x(0) <- rbase_factor_x * w_suppress0
    protein_c(0) <- bl_pc * w_suppress0
    protein_s(0) <- bl_ps * w_suppress0

    # Exponential decay of the effective warfarin enantiomers after
    # discontinuation (Table 1A R-warfarin/S-warfarin decay reactions).
    d/dt(warfarin_r) <- -kel_warfarin_r * warfarin_r
    d/dt(warfarin_s) <- -kel_warfarin_s * warfarin_s

    # Instantaneous warfarin inhibition pre-factor W (Methods).
    w <- 1 / (1 + (warfarin_r + s_potency * warfarin_s)^2)

    # Vitamin K-dependent factor turnover: synthesis = kdeg * baseline * W,
    # degradation = kdeg * factor (Table 1A). As warfarin decays, W rises
    # toward 1 and each pool returns to its baseline (Figure 2).
    d/dt(factor_ii) <- kdeg_ii * (bl_ii * w - factor_ii)
    d/dt(factor_vii) <- kdeg_vii * (bl_vii * w - factor_vii)
    d/dt(factor_ix) <- kdeg_ix * (bl_ix * w - factor_ix)
    d/dt(factor_x) <- kdeg_x * (rbase_factor_x * w - factor_x)
    d/dt(protein_c) <- kdeg_pc * (bl_pc * w - protein_c)
    d/dt(protein_s) <- kdeg_ps * (bl_ps * w - protein_s)

    # Factor concentrations relative to drug-free baseline (1.0 = normal),
    # the quantities plotted in Burghaus 2014 Figure 2 (middle panels).
    rel_ii <- factor_ii / bl_ii
    rel_vii <- factor_vii / bl_vii
    rel_ix <- factor_ix / bl_ix
    rel_x <- factor_x / rbase_factor_x
    rel_pc <- protein_c / bl_pc
    rel_ps <- protein_s / bl_ps
  })
}
