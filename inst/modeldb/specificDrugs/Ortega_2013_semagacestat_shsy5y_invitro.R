Ortega_2013_semagacestat_shsy5y_invitro <- function() {
  description <- paste(
    "QSP. In vitro (SH-SY5Y neuroblastoma cells expressing wild-type APP).",
    "Secretase-network model of amyloid precursor protein (APP) processing",
    "under the gamma-secretase inhibitor semagacestat (LY450139)",
    "(Ortega 2013, Supplemental Section 4): zero-order APP production;",
    "alpha-secretase cleaves APP to C83 and C99 to C83 with APP and C99",
    "competing for the enzyme; beta-secretase cleaves APP to C99;",
    "gamma-secretase cleaves C83 to p3 and C99 to A-beta with C83 and C99",
    "competing for the enzyme; all steps are Michaelis-Menten. The fit",
    "returned 'Large' uncompetitive constants, so semagacestat acts as a",
    "purely competitive gamma-secretase inhibitor (Kic only). Five ODE",
    "states; abeta and p3 accumulate the secreted products from time 0,",
    "so the endpoint is abeta relative to a drug-free control incubated",
    "for the same time (biphasic: ~160% at 3 nM, ~20% at 330 nM;",
    "Supplemental Figure S2). The applied semagacestat concentration is",
    "the covariate CONC_SEMAGACESTAT_NM. Intermediates start at their",
    "drug-free steady state. Deterministic: no between-subject",
    "variability or residual error. These system parameters drive the",
    "human plasma A-beta model Ortega_2013_semagacestat_qsp.",
    sep = " "
  )
  reference <- paste(
    "Ortega F, Stott J, Visser SAG, Bendtsen C. Interplay between alpha-,",
    "beta-, and gamma-secretases determines biphasic amyloid-beta protein",
    "level in the presence of a gamma-secretase inhibitor. J Biol Chem.",
    "2013;288(2):785-792. doi:10.1074/jbc.M112.419135.",
    "Rate laws in Tables 1 and 2, mass balances in Equations 5-9;",
    "parameter values in Supplemental Tables S2a and S2b; in-vitro data",
    "of Jamsa et al. 2011 (Ortega 2013 reference 21).",
    sep = " "
  )
  vignette <- "Ortega_2013_secretase_gsi"

  # APP, its C-terminal fragments and the secreted peptides have no canonical
  # compartment role; app and c99 follow Ramakrishnan_2023_amyloid_qsp.
  paper_specific_compartments <- c("app", "c99", "c83", "abeta", "p3")

  paper_specific_parameters <- c(
    "km_beta_secretase",
    "vmax_alpha_secretase_app",
    "vmax_gamma_secretase_c83",
    "vmax_gamma_secretase_c99",
    "vmax_alpha_secretase_c99",
    "ki_gamma_secretase"
  )
  units <- list(
    time = "h",
    dosing = "(no dosing; CONC_SEMAGACESTAT_NM is the applied in-vitro semagacestat concentration in nM)",
    concentration = paste(
      "arbitrary concentration units (a.c.u.) for app, c99, c83, abeta and",
      "p3, as in Supplemental Table S2a; inhibitor constant in nM"
    )
  )

  covariateData <- list(
    CONC_SEMAGACESTAT_NM = list(
      description = "Applied semagacestat concentration in the in-vitro culture medium",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Held constant during the incubation; enters the gamma-secretase",
        "rate laws of Table 2 as X. Set to 0 for the drug-free control",
        "incubation that defines the A-beta reference level (Supplemental",
        "Figure S2 y-axis A-beta / A-beta(X = 0))."
      ),
      source_name = "X"
    )
  )

  compartmentData <- list(
    app = list(
      analyte = "amyloid precursor protein (APP)",
      units = "a.c.u.",
      specimen = "not applicable",
      verified = TRUE
    ),
    c99 = list(
      analyte = "C99 (beta-secretase C-terminal fragment of APP)",
      units = "a.c.u.",
      specimen = "not applicable",
      verified = TRUE
    ),
    c83 = list(
      analyte = "C83 (alpha-secretase C-terminal fragment of APP)",
      units = "a.c.u.",
      specimen = "not applicable",
      verified = TRUE
    ),
    abeta = list(
      analyte = "secreted A-beta (all species), cumulative since time 0",
      units = "a.c.u.",
      specimen = "culture medium",
      verified = TRUE
    ),
    p3 = list(
      analyte = "secreted p3 peptide, cumulative since time 0",
      units = "a.c.u.",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (SH-SY5Y APPwt cell line)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "n/a (SH-SY5Y human neuroblastoma cells expressing wild-type APP)",
    dose_range = "Semagacestat 0.1-330 nM (static applied concentrations, Supplemental Figure S2)",
    notes = paste(
      "Secreted A-beta dose-response of SH-SY5Y APPwt cells exposed to",
      "semagacestat, taken from Jamsa et al. 2011 (Ortega 2013",
      "reference 21) and fitted in Supplemental Section 4. The incubation",
      "time is not stated in Ortega 2013."
    )
  )

  ini({
    # Supplemental Table S2a: Km in arbitrary concentration units (a.c.u.),
    # Vm in a.c.u. per second (the units stated for Table S1a).
    vmax_alpha_secretase_app <- 1.003; label("Vm1, alpha-secretase APP -> C83 maximum rate (conc_unit/s)") # Table S2a row v_r1,alpha Vm 1.003
    km_alpha_secretase_app <- 0.007834; label("Km1, alpha-secretase Michaelis constant for APP (conc_unit)") # Table S2a row v_r1,alpha Km 0.007834
    vmax_beta_secretase <- 0.03; label("Vm2, beta-secretase APP -> C99 maximum rate (conc_unit/s)") # Table S2a row v_r2,beta Vm 0.03
    km_beta_secretase <- 4.283; label("Km2, beta-secretase Michaelis constant for APP (conc_unit)") # Table S2a row v_r2,beta Km 4.283
    vmax_gamma_secretase_c83 <- 1.523; label("Vm3, gamma-secretase C83 -> p3 maximum rate (conc_unit/s)") # Table S2a row v_r3,gamma Vm 1.523
    km_gamma_secretase_c83 <- 1.999; label("Km3, gamma-secretase Michaelis constant for C83 (conc_unit)") # Table S2a row v_r3,gamma Km 1.999
    vmax_gamma_secretase_c99 <- 4.947; label("Vm4, gamma-secretase C99 -> A-beta maximum rate (conc_unit/s)") # Table S2a row v_r4,gamma Vm 4.947
    km_gamma_secretase_c99 <- 3.68; label("Km4, gamma-secretase Michaelis constant for C99 (conc_unit)") # Table S2a row v_r4,gamma Km 3.68
    vmax_alpha_secretase_c99 <- 0.7025; label("Vm5, alpha-secretase C99 -> C83 maximum rate (conc_unit/s)") # Table S2a row v_r5,alpha Vm 0.7025
    km_alpha_secretase_c99 <- 0.002928; label("Km5, alpha-secretase Michaelis constant for C99 (conc_unit)") # Table S2a row v_r5,alpha Km 0.002928

    # Not printed in the paper; back-solved by the maintainers. vr0 = 1
    # reproduces the HEK curves of Figure 3, and with these Table S2
    # parameters it reproduces Supplemental Figure S2 and Figure 5.
    kin <- fixed(1); label("vr0, zero-order APP production rate (conc_unit/s)") # back-solved from Figures 3, 5 and S2; not printed in the paper

    # Supplemental Table S2b, LY450139 row. Kiu1 and Kiu2 are reported as
    # 'Large', i.e. no uncompetitive inhibition; they are omitted from the
    # rate laws below (their limit as Ki -> infinity).
    ki_gamma_secretase <- 0.1152; label("Kic (KX), dissociation constant of free gamma-secretase for semagacestat (nM)") # Table S2b row LY450139 Kic 0.1152
  })
  model({
    # Supplemental Table S2a gives rates per second; the model clock is hours.
    s_per_h <- 3600
    gsi <- CONC_SEMAGACESTAT_NM

    # Drug-free steady state of Equations 5-7 with the parameters above,
    # solved numerically by the maintainers. The paper starts every
    # simulation from this state (Methods, In Vitro Model).
    app(0) <- 2.11871066
    c99(0) <- 0.0074127259
    c83(0) <- 3.7917913

    # Table 1: alpha-secretase with APP and C99 competing (r1, r5).
    den_alpha <- 1 + app / km_alpha_secretase_app + c99 / km_alpha_secretase_c99
    v1 <- vmax_alpha_secretase_app * (app / km_alpha_secretase_app) / den_alpha
    v5 <- vmax_alpha_secretase_c99 * (c99 / km_alpha_secretase_c99) / den_alpha
    # Table 1: beta-secretase (r2).
    v2 <- vmax_beta_secretase * (app / km_beta_secretase) / (1 + app / km_beta_secretase)
    # Table 2 with Ki1 = Ki2 = infinity: competitive inhibition only.
    f_kx <- 1 + gsi / ki_gamma_secretase
    den_gamma <- 1 + (c83 / km_gamma_secretase_c83) / f_kx + (c99 / km_gamma_secretase_c99) / f_kx
    v3 <- (vmax_gamma_secretase_c83 / f_kx) * (c83 / km_gamma_secretase_c83) / den_gamma
    v4 <- (vmax_gamma_secretase_c99 / f_kx) * (c99 / km_gamma_secretase_c99) / den_gamma

    # Equations 5-9.
    d / dt(app) <- s_per_h * (kin - v1 - v2)
    d / dt(c99) <- s_per_h * (v2 - v5 - v4)
    d / dt(c83) <- s_per_h * (v1 + v5 - v3)
    d / dt(abeta) <- s_per_h * v4
    d / dt(p3) <- s_per_h * v3
  })
}
