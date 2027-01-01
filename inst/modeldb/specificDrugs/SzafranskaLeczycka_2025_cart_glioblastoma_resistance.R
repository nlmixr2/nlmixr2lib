SzafranskaLeczycka_2025_cart_glioblastoma_resistance <- function() {
  description <- paste(
    "QSP. Mechanistic tumour - CAR-T cell model with acquired drug resistance",
    "for glioblastoma treated with intracranial (intraventricular / resection",
    "cavity) IL13Ralpha2-targeted CAR-T cells (Szafranska-Leczycka 2025,",
    "Equation 2; the 'first approach to treatment'). Three ODE states: glioma",
    "cell count (logistic growth to a carrying capacity, killed by CAR-T cells",
    "through a bilinear law), CAR-T cell count (tumour-stimulated saturable",
    "expansion, tumour-induced inactivation saturable in the CAR-T count, and",
    "first-order death with a mean lifetime) and a dimensionless resistance",
    "strength in [0, 1] that rises in proportion to the CAR-T count and scales",
    "both the kill rate and the expansion rate by (1 - resistance). CAR-T",
    "doses are bolus impulses into the CAR-T state (cells). Deterministic",
    "simulation model with literature / assumed reference values; nothing was",
    "fitted to data, there is no between-subject variability and no residual",
    "error. The companion intravenous model with an activation delay is",
    "modellib('SzafranskaLeczycka_2025_cart_glioblastoma_delay').",
    sep = " "
  )
  reference <- paste(
    "Szafranska-Leczycka A, Bodnar M, Forys U, Bodzioch M, Kubiak M,",
    "Wasiak M, Piotrowska MJ. CAR-T cell therapy for glioblastoma: insight",
    "from mathematical modeling. Front Immunol. 2025;16:1563829.",
    "doi:10.3389/fimmu.2025.1563829. Model Equation 2, initial condition",
    "Equation 5, parameters Table 1, dosing Table 2 and Section 2.2.3.",
    sep = " "
  )
  vignette <- "SzafranskaLeczycka_2025_cart_glioblastoma"

  units <- list(
    time = "day",
    dosing = "cells",
    concentration = "cells (tumor and cart are cell counts; resistance is dimensionless)"
  )

  # CAR-T cells are administered as impulses into the CAR-T state.
  dosing <- c("cart")

  # `tumor` is the registered tumour state. The CAR-T effector-cell count and
  # the dimensionless resistance strength are this paper's own states.
  paper_specific_compartments <- c("cart", "resistance")

  # Szafranska-Leczycka 2025 Table 1 symbols with no registered canonical:
  # g_T (tumour half-saturation level of CAR-T expansion), alpha_C (maximum
  # tumour-induced CAR-T inactivation rate), g_C (CAR-T half-saturation level
  # of that inactivation) and tau_C (mean lifetime of active CAR-T cells).
  paper_specific_parameters <- c(
    "ltumor50_expansion",
    "tumor50_expansion",
    "lkinactivation_max",
    "kinactivation_max",
    "lcart50_inactivation",
    "cart50_inactivation",
    "lt_cart_lifetime",
    "t_cart_lifetime"
  )

  covariateData <- list()

  compartmentData <- list(
    tumor = list(
      analyte = "glioblastoma (glioma) cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    cart = list(
      analyte = "active IL13Ralpha2-targeted CAR-T cells at the tumour site",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    resistance = list(
      analyte = "strength of acquired resistance to CAR-T therapy (dimensionless, 0 to 1)",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 0L,
    weight_range = "70 kg, 180 cm sample patient (Haycock body surface area)",
    disease_state = "Recurrent glioblastoma treated with IL13Ralpha2-targeted CAR-T cells",
    dose_range = paste(
      "Intracranial: 2 x 10^6 cells at day 0, then 19 weekly doses of 1 x",
      "10^7 cells with a 5-week break after the 15th of them (Table 2,",
      "Figure 1A); dose-redistribution studies keep 1.9 x 10^8 cells in",
      "1-19 equal doses (Equation 8)."
    ),
    notes = paste(
      "Not a population analysis: a deterministic mechanistic model whose",
      "parameters come from the literature (Stein 2019, Radunskaya 2018,",
      "Ghorashian 2019, Leon-Triana 2021) or were set by the authors",
      "('estimated' in Table 1 means chosen, not fitted). The dosing",
      "scenario mimics the IL13Ralpha2 CAR-T trial reviewed by Migliorini",
      "2018 (Clin Cancer Res 24:535). Typical",
      "tumour 1.5 x 10^10 cells at treatment start."
    )
  )

  ini({
    # All values are the Table 1 'Ref. value' column; the paper fits nothing,
    # so every value is held fixed. Table 1 gives each a +/- 20 % range for
    # the Morris sensitivity analysis.
    lkgrow_tumor <- fixed(log(0.01))
    label("Tumour net growth rate rho_T (1/day)") # Table 1 rho_T = 0.01 day^-1 (Stein 2019)
    ltsmax <- fixed(log(2e12))
    label("Tumour carrying capacity (maximum tumour size) K (cells)") # Table 1 K = 2 x 10^12 cell (Stein 2019)
    lkkill <- fixed(log(2.5e-10))
    label("Second-order tumour kill rate by CAR-T cells alpha_T (1/(cells*day))") # Table 1 alpha_T = 2.5 x 10^-10 day^-1 cell^-1 (estimated / Leon-Triana 2021)
    lkexp_max <- fixed(log(0.9))
    label("Maximum tumour-stimulated CAR-T expansion rate rho_C (1/day)") # Table 1 rho_C = 0.9 day^-1 (Stein 2019)
    ltumor50_expansion <- fixed(log(1e10))
    label("Tumour size giving half-maximal CAR-T expansion g_T (cells)") # Table 1 g_T = 1 x 10^10 cell (Stein 2019)
    lkinactivation_max <- fixed(log(0.05))
    label("Maximum tumour-induced CAR-T inactivation rate alpha_C (1/day)") # Table 1 alpha_C = 0.05 day^-1 (Radunskaya 2018)
    lcart50_inactivation <- fixed(log(2e9))
    label("CAR-T count giving half-saturation of the inactivation term g_C (cells)") # Table 1 g_C = 2 x 10^9 cell (Radunskaya 2018)
    lt_cart_lifetime <- fixed(log(7))
    label("Mean lifetime of active CAR-T cells at the tumour site tau_C (day)") # Table 1 tau_C = 7 day (Ghorashian 2019)
    k_resistance_on <- fixed(8e-10)
    label("Rate of resistance build-up per CAR-T cell alpha_R (1/(cells*day))") # Table 1 alpha_R = 8 x 10^-10 day^-1 (estimated); per-cell units from Equation 2
    tumor0 <- fixed(1.5e10)
    label("Tumour cell count at the start of treatment T_0 (cells)") # Table 1 T_0 = 1.5 x 10^10 cell (estimated)
  })

  model({
    kgrow_tumor <- exp(lkgrow_tumor)
    tsmax <- exp(ltsmax)
    kkill <- exp(lkkill)
    kexp_max <- exp(lkexp_max)
    tumor50_expansion <- exp(ltumor50_expansion)
    kinactivation_max <- exp(lkinactivation_max)
    cart50_inactivation <- exp(lcart50_inactivation)
    t_cart_lifetime <- exp(lt_cart_lifetime)

    # Equation 2. (1 - resistance) scales both the kill rate alpha_T and the
    # expansion rate rho_C.
    d/dt(tumor) <- kgrow_tumor * tumor * (1 - tumor / tsmax) -
      kkill * (1 - resistance) * cart * tumor
    d/dt(cart) <- (kexp_max * (1 - resistance) * tumor / (tumor50_expansion + tumor) -
      kinactivation_max * tumor / (cart50_inactivation + cart) -
      1 / t_cart_lifetime) * cart
    d/dt(resistance) <- k_resistance_on * cart * (1 - resistance)

    # Equation 5: T(0) = T_0, R(0) = R_0 = 0 (Table 1). C(0) = C_0 is the
    # first CAR-T dose, given as a bolus into `cart` at time 0.
    tumor(0) <- tumor0
    resistance(0) <- 0
  })
}
