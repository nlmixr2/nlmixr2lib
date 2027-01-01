# In-vitro cell-level QSP model of CAR-T-cell cytotoxicity and proliferation
# for the bispecific anti-CD19/CD20 CAR-T product "LV20.19", published by
# Shah et al. 2026 (Front Immunol 17:1707783, Figure 1 and Equations 6-10).
#
# The model characterises an xCELLigence co-culture cytotoxicity assay: CD19/20+
# Raji tumour cells (T) grow logistically and are lysed by CAR-T cells (CART)
# through a ratio-dependent Hill cytolysis function FC; the cytolysis then drives
# CAR-T proliferation through a sigmoidal (Hill) function FP modulated by a
# Gompertz-type logarithmic effector carrying-capacity term; untransduced
# T-cells (TC) are co-administered with the CAR-T (transduction efficiency < 1)
# and decay at the same basal rate kd without anti-tumour activity.
#
# SOURCES. Equations: main-text Equations 6-10 (confirmed against the JATS
# MathML). Parameter values: Supplementary Table 1, "Mean data parameter
# estimate" column (the single parameter set estimated from the mean of all 45
# patient datasets). No residual-error model and no IIV were estimated (the
# authors minimised an unweighted SSR with fmincon in MATLAB, not a mixed-effects
# fit); residual error is encoded as fixed(0) and no etas are included. The
# per-parameter "Mean standard deviation" column is the descriptive SD across the
# 45 individual point estimates, not an estimation omega, so it is not encoded.
#
# STATE UNITS. tumor, cart and tc are cell NUMBERS. Rates are per hour. The
# assay seeds 4e4 Raji cells at t = 0 and adds effectors (CART + TC) at t = 24 h
# at E:T ratios of 1:1, 6.25:1 and 25:1; dose amounts and the CART/TC split
# (by transduction efficiency) are supplied through the event table.

Shah_2026_lv2019cart_invitro <- function() {
  description <- paste(
    "In vitro (Raji tumour cells + patient LV20.19 CAR-T products).",
    "QSP cell-level model of bispecific anti-CD19/CD20 (LV20.19) CAR-T-cell",
    "cytotoxicity and proliferation in an xCELLigence co-culture assay.",
    "Raji tumour cells grow logistically and are lysed by CAR-T cells through a",
    "ratio-dependent Hill cytolysis function (FC) of the CAR-T:tumour ratio;",
    "the cytolysis drives CAR-T proliferation through a sigmoidal (Hill)",
    "function (FP) modulated by a Gompertz-type logarithmic effector",
    "carrying-capacity term; co-administered untransduced T cells decay at the",
    "basal death rate with no anti-tumour activity. Typical-value (mean-data)",
    "parameter set; output is the tumour-cell population.",
    sep = " "
  )
  reference <- paste(
    "Shah V, Womack JA, Palen K, Johnson B, Hematti P, Kearl TJ, Shah NN,",
    "Terhune SS, Dash RK (2026).",
    "Data-driven computational modeling of CAR-T cell function.",
    "Front Immunol 17:1707783.",
    "doi:10.3389/fimmu.2026.1707783.",
    "Equations 6-10; parameter values from Supplementary Table 1",
    "('Mean data parameter estimate' column).",
    "CAR-T products from clinical trial NCT04186520 (Methods);",
    "figure captions additionally cite NCT03019055.",
    sep = " "
  )
  vignette <- "Shah_2026_lv2019_cart"

  units <- list(
    time = "h",
    dosing = "cells (tumour and effector cells seeded into the assay well as amt)",
    concentration = "cells (tumour-cell population)"
  )
  dosing <- c("tumor", "cart", "tc")

  # No patient covariates enter the typical-value model: the per-patient
  # transduction efficiency only sets the CART/TC dose split (event table), and
  # the clinical covariates in the paper (CD4:CD8 ratio, disease type, response,
  # relapse) were correlated with parameter estimates post hoc, not built into
  # the model.
  covariateData <- list()

  # All three states are cell numbers in the co-culture well; none has an
  # analogue in the canonical compartment register, so they are declared
  # paper-specific.
  paper_specific_compartments <- c("tumor", "cart", "tc")

  compartmentData <- list(
    tumor = list(
      analyte = "CD19/20+ Raji tumour cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    cart = list(
      analyte = "bispecific anti-CD19/CD20 (LV20.19) CAR-T cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    tc = list(
      analyte = "untransduced T cells (co-administered with the CAR-T product)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    )
  )

  # Mechanistic rate and capacity constants specific to this assay model; no
  # canonical register analogue (operator QSP paper-specific policy).
  population <- list(
    species = "in vitro (Raji B-lymphoblastoid tumour cells co-cultured with patient LV20.19 CAR-T products)",
    n_subjects = 45L,
    n_studies = 1L,
    disease_state = paste(
      "In vitro xCELLigence co-culture cytotoxicity assay; CAR-T products from",
      "patients with B-cell malignancies (CLL, DLBCL, FL, MCL) receiving",
      "LV20.19 CAR-T therapy"
    ),
    dose_range = paste(
      "Tumour: 4e4 Raji cells seeded at t = 0. Effectors added at t = 24 h at",
      "E:T ratios 1:1 (4e4), 6.25:1 (2.5e5) and 25:1 (1e6 total effectors);",
      "the CART/TC split follows the product transduction efficiency",
      "(mean 24.87%, SD 8.75%, range 9.8-48.8%)."
    ),
    notes = paste(
      "The 'Mean data parameter estimate' set is a single parameter vector",
      "estimated from the mean of all 45 patient cytotoxicity datasets",
      "(Supplementary Table 1). Parameters were estimated per product by",
      "minimising an unweighted SSR with the fmincon algorithm (MATLAB 2024b),",
      "selecting from 1000 Monte Carlo restarts; there is no mixed-effects IIV",
      "or residual-error model."
    )
  )

  ini({
    # ================================================================
    # Typical-value (mean-data) parameter estimates, Supplementary Table 1,
    # 'Mean data parameter estimate' column. Estimation bounds in brackets.
    # No parameter was fixed to a literature value; all nine were estimated.
    # ================================================================
    kgrow_tumor <- 0.11
    label("Tumour (Raji) logistic proliferation rate (1/h)") # Supp Table 1: mean-data = 0.11 [0, 0.40]
    popmax_tumor <- 1.27e5
    label("Assay tumour carrying capacity, CT (cells)") # Supp Table 1: mean-data = 1.27e5 [4e4, 3e5]; enters Eq 6 as (1 - T/CT)
    kkill_cart <- 0.12
    label("CAR-T cytolytic rate, saturated (1/h)") # Supp Table 1: mean-data = 0.12 [0, 0.40]
    ec50_effector_tumor_ratio <- 1.16
    label("CAR-T/tumour ratio half-saturation constant, Kmr (unitless)") # Supp Table 1: mean-data = 1.16 [0, 4]
    hill <- 0.80
    label("CAR-T cooperativity exponent on the cytolysis ratio, n (unitless)") # Supp Table 1: mean-data = 0.80 [0, 4]; paper symbol 'n'
    kgrow_cart <- 0.04
    label("CAR-T proliferation rate, tumour-driven (1/h)") # Supp Table 1: mean-data = 0.04 [0, 0.20]
    ec50_cytolysis <- 2.30e3
    label("CAR-T proliferation half-saturation constant, Kmp (cells/h)") # Supp Table 1: mean-data = 2.30e3 [1e2, 4e4]
    popmax_effector <- 4.49e5
    label("Assay effector carrying capacity, CE (cells)") # Supp Table 1: mean-data = 4.49e5 [9e4, 6e5]
    kdeath_tcell <- 3.20e-3
    label("CAR-T / T-cell basal death rate, kd (1/h)") # Supp Table 1: mean-data = 3.20e-3 [0, 0.02]

    # No residual-error magnitude was estimated (deterministic SSR fit); encoded
    # as fixed(0) on the tumour-cell output. See the vignette Errata.
    addSd_tumor_cells <- fixed(0)
    label("Additive residual error on the tumour-cell population (cells)") # not estimated (deterministic SSR fit)
  })

  model({
    # ----------------------------------------------------------------------
    # Ratio-dependent Hill cytolysis function FC (Eq 9).
    #   FC = kc * (CART/T)^n / (Kmr^n + (CART/T)^n) * T
    # Guard the non-integer power: floor the ratio base so integration
    # undershoot (a slightly negative state) cannot produce (negative)^n = NaN.
    # ----------------------------------------------------------------------
    tumor_pos <- max(tumor, 1e-8)
    cart_pos <- max(cart, 0.0)
    ratio <- cart_pos / tumor_pos
    hill_fc <- ratio^hill / (ec50_effector_tumor_ratio^hill + ratio^hill)
    fc <- kkill_cart * hill_fc * tumor

    # ----------------------------------------------------------------------
    # Sigmoidal CAR-T proliferation function FP (Eq 10).
    #   FP = kp2 * FC^2 / (Kmp^2 + FC^2) * CART
    # ----------------------------------------------------------------------
    fp <- kgrow_cart * fc^2 / (ec50_cytolysis^2 + fc^2) * cart

    # ----------------------------------------------------------------------
    # Gompertz-type effector carrying-capacity modulation (Eq 7 log term).
    # Floor the total-effector argument so log() stays finite as the effector
    # populations decay toward zero; fp carries a factor of CART, so the product
    # fp * log(.) tends to 0 there.
    # ----------------------------------------------------------------------
    eff_total <- max(tc + cart, 1e-8)
    cart_growth <- fp * log(eff_total / popmax_effector)

    # ----------------------------------------------------------------------
    # ODE system (Eqs 6-8). States are cell numbers.
    # ----------------------------------------------------------------------
    d/dt(tumor) <- kgrow_tumor * tumor * (1 - tumor / popmax_tumor) - fc
    d/dt(cart) <- cart_growth - kdeath_tcell * cart
    d/dt(tc) <- -kdeath_tcell * tc

    # ----------------------------------------------------------------------
    # Output: the tumour-cell population (cells). Percent cytolysis relative to
    # an effector-free target-control arm is reproduced in the vignette.
    # ----------------------------------------------------------------------
    tumor_cells <- tumor
    tumor_cells ~ add(addSd_tumor_cells)
  })
}
