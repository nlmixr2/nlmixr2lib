SzafranskaLeczycka_2025_cart_glioblastoma_delay <- function() {
  description <- paste(
    "QSP. Mechanistic tumour - CAR-T cell delay differential equation model",
    "for glioblastoma treated with intravenous CAR-T cells targeting HER2",
    "(cyclic dosing) or EGFRvIII (single dose) (Szafranska-Leczycka 2025,",
    "Equation 3; the 'second' and 'third approaches to treatment'). Two",
    "states: glioma cell count (logistic growth to a carrying capacity,",
    "killed by CAR-T cells through a bilinear law) and CAR-T cell count. CAR-T",
    "expansion is driven by the tumour and CAR-T counts a fixed delay tau",
    "earlier (time to cross the blood-brain barrier, reach the tumour and",
    "activate), saturable in the delayed tumour count; CAR-T cells are also",
    "inactivated by the tumour (saturable in the CAR-T count) and die with a",
    "mean lifetime. Pre-treatment history follows Equations 6 and 7: logistic",
    "tumour growth back-extrapolated from T_0 and no CAR-T cells before the",
    "first dose. CAR-T doses are bolus impulses into the CAR-T state (cells).",
    "Encoded with rxode2 delay(); solve with method = 'dop853'. Deterministic",
    "simulation model with literature / assumed reference values; nothing was",
    "fitted to data, there is no between-subject variability and no residual",
    "error. The companion intracranial model with acquired resistance is",
    "modellib('SzafranskaLeczycka_2025_cart_glioblastoma_resistance').",
    sep = " "
  )
  reference <- paste(
    "Szafranska-Leczycka A, Bodnar M, Forys U, Bodzioch M, Kubiak M,",
    "Wasiak M, Piotrowska MJ. CAR-T cell therapy for glioblastoma: insight",
    "from mathematical modeling. Front Immunol. 2025;16:1563829.",
    "doi:10.3389/fimmu.2025.1563829. Model Equation 3, initial history",
    "Equations 6 and 7, parameters Table 1, dosing Table 2 and Section 2.2.3.",
    sep = " "
  )
  vignette <- "SzafranskaLeczycka_2025_cart_glioblastoma"

  units <- list(
    time = "day",
    dosing = "cells",
    concentration = "cells (tumor and cart are cell counts)"
  )

  # CAR-T cells are administered as impulses into the CAR-T state.
  dosing <- c("cart")

  # `tumor` is the registered tumour state; the CAR-T effector-cell count is
  # this paper's own state.
  paper_specific_compartments <- c("cart")

  # Szafranska-Leczycka 2025 Table 1 symbols with no registered canonical:
  # g_T, alpha_C, g_C and tau_C as in the companion resistance model, plus
  # tau, the delay before CAR-T expansion starts at the tumour site.
  paper_specific_parameters <- c(
    "ltumor50_expansion",
    "tumor50_expansion",
    "lkinactivation_max",
    "kinactivation_max",
    "lcart50_inactivation",
    "cart50_inactivation",
    "lt_cart_lifetime",
    "t_cart_lifetime",
    "lt_activation_delay",
    "t_activation_delay"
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
      analyte = "active HER2- or EGFRvIII-targeted CAR-T cells at the tumour site",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 0L,
    weight_range = "70 kg, 180 cm sample patient (Haycock body surface area)",
    disease_state = "Glioblastoma treated with intravenous HER2- or EGFRvIII-targeted CAR-T cells",
    dose_range = paste(
      "HER2: 1-7 equal intravenous doses of 1.89 x 10^6, 1.89 x 10^7 or",
      "1.89 x 10^8 cells every 6-12 weeks (1 x 10^6 - 1 x 10^8 cells/m^2 for",
      "a 70 kg, 180 cm patient); 7 doses of 7.23 x 10^7, 1 x 10^8 or 1.89 x",
      "10^8 cells every 1-15 weeks. EGFRvIII: one dose of 5 x 10^8 cells",
      "(Table 2, Figure 1B)."
    ),
    notes = paste(
      "Not a population analysis: a deterministic mechanistic model whose",
      "parameters come from the literature (Stein 2019, Radunskaya 2018,",
      "Ghorashian 2019, Qi 2022, Leon-Triana 2021) or were set by the",
      "authors ('estimated' in Table 1 means chosen, not fitted). The dosing",
      "scenarios mimic the HER2 and EGFRvIII",
      "CAR-T trials reviewed by Migliorini 2018 (Clin Cancer Res 24:535).",
      "Typical tumour 1.5 x 10^10 cells at treatment start."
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
    lt_activation_delay <- fixed(log(2))
    label("Delay before infused CAR-T cells expand at the tumour site tau (day)") # Table 1 tau = 2 day (Qi 2022)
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
    t_activation_delay <- exp(lt_activation_delay)

    # States at t - tau. Before t = tau the delayed time falls in the
    # pre-treatment history: Equation 6 (logistic tumour growth ending at
    # T_0 at t = 0) and Equation 7 (no CAR-T cells before the first dose).
    if (t < t_activation_delay) {
      tumor_delayed <- tsmax /
        (1 - (1 - tsmax / tumor0) * exp(-kgrow_tumor * (t - t_activation_delay)))
      cart_delayed <- 0
    } else {
      tumor_delayed <- delay(tumor, t_activation_delay)
      cart_delayed <- delay(cart, t_activation_delay)
    }

    # Equation 3.
    d/dt(tumor) <- kgrow_tumor * tumor * (1 - tumor / tsmax) - kkill * cart * tumor
    d/dt(cart) <- kexp_max * tumor_delayed * cart_delayed /
      (tumor50_expansion + tumor_delayed) -
      (kinactivation_max * tumor / (cart50_inactivation + cart) +
        1 / t_cart_lifetime) * cart

    # Equations 6 and 7 at t = 0: T(0) = T_0; C(0) = C_0 is the first CAR-T
    # dose, given as a bolus into `cart` at time 0.
    tumor(0) <- tumor0
  })
}
