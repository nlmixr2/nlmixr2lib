Ortega_2013_dph111122_hekappswe_invitro <- function() {
  description <- paste(
    "QSP. In vitro (HEK293 cells stably transfected with Swedish-mutant",
    "APP, HEK APPswe). Secretase-network model of amyloid precursor protein",
    "(APP) processing under the gamma-secretase inhibitor DPH-111122",
    "(Ortega 2013): zero-order APP production; alpha-secretase cleaves APP",
    "to C83 and C99 to C83 with APP and C99 competing for the enzyme;",
    "beta-secretase cleaves APP to C99; gamma-secretase cleaves C83 to p3",
    "and C99 to A-beta with C83 and C99 competing for the enzyme; all",
    "steps are Michaelis-Menten. DPH-111122 is a mixed inhibitor of",
    "gamma-secretase (competitive constant Kic, uncompetitive constants",
    "Kiu1 for the C83 complex and Kiu2 for the C99 complex). The faster",
    "beta-secretase cleavage of the Swedish-mutant APP keeps a large C99",
    "pool that saturates gamma-secretase, so A-beta falls monotonically",
    "with DPH-111122 concentration (no rise). Five ODE states; abeta and p3 accumulate the secreted",
    "products from time 0 so the paper's endpoint is abeta (or p3)",
    "relative to a drug-free control incubated for the same time. The",
    "applied DPH-111122 concentration is the covariate CONC_DPH111122_NM.",
    "Intermediates start at their drug-free steady state.",
    "Deterministic: no between-subject variability or residual error.",
    "Sibling files carry the HEK APPwt cell line and the second",
    "inhibitor DAPT of the same joint fit.",
    sep = " "
  )
  reference <- paste(
    "Ortega F, Stott J, Visser SAG, Bendtsen C. Interplay between alpha-,",
    "beta-, and gamma-secretases determines biphasic amyloid-beta protein",
    "level in the presence of a gamma-secretase inhibitor. J Biol Chem.",
    "2013;288(2):785-792. doi:10.1074/jbc.M112.419135.",
    "Rate laws in Tables 1 and 2, mass balances in Equations 5-9;",
    "parameter values in Supplemental Tables S1a and S1b; the C99 supply",
    "term k99 in Supplemental Section 3 (Model validation).",
    sep = " "
  )
  vignette <- "Ortega_2013_secretase_gsi"

  # APP, its C-terminal fragments and the secreted peptides have no canonical
  # compartment role; app and c99 follow Ramakrishnan_2023_amyloid_qsp.
  paper_specific_compartments <- c("app", "c99", "c83", "abeta", "p3")

  paper_specific_parameters <- c(
    "k99",
    "kiu_gamma_secretase_c83",
    "kiu_gamma_secretase_c99",
    "km_beta_secretase",
    "vmax_alpha_secretase_app",
    "vmax_gamma_secretase_c83",
    "vmax_gamma_secretase_c99",
    "vmax_alpha_secretase_c99",
    "ki_gamma_secretase"
  )
  units <- list(
    time = "h",
    dosing = "(no dosing; CONC_DPH111122_NM is the applied in-vitro DPH-111122 concentration in nM)",
    concentration = paste(
      "arbitrary concentration units (a.c.u.) for app, c99, c83, abeta and",
      "p3, as in Supplemental Table S1a; inhibitor constants in nM"
    )
  )

  covariateData <- list(
    CONC_DPH111122_NM = list(
      description = "Applied DPH-111122 concentration in the in-vitro culture medium",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Held constant during the incubation; enters the gamma-secretase",
        "rate laws of Table 2 as X. Set to 0 for the drug-free control",
        "incubation that defines the A-beta reference level (Figure 3",
        "y-axis A-beta / A-beta(X = 0))."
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
    species = "in vitro (HEK APPswe cell line)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "n/a (HEK293 cells stably transfected with Swedish-mutant human APP)",
    dose_range = "DPH-111122 0.05-1000 nM (static applied concentrations, Figure 3)",
    notes = paste(
      "Secreted A-beta dose-response data for HEK APPwt and HEK APPswe",
      "cells treated with DAPT or DPH-111122 were taken from the",
      "literature (Ortega 2013 reference 13) and fitted jointly",
      "(Figure 3). Wild-type and Swedish-mutant cells share every",
      "parameter except the beta-secretase Vm2 and Km2; each inhibitor",
      "has its own Kic, Kiu1 and Kiu2. Relative residual error 3.2%;",
      "F = 59, p < 1e-12 against the drug-free reduced model."
    )
  )

  ini({
    # Supplemental Table S1a: Km in arbitrary concentration units (a.c.u.),
    # Vm in a.c.u. per second; the bracketed numbers in S1a are confidence
    # factors, not standard errors.
    vmax_alpha_secretase_app <- 1.10; label("Vm1, alpha-secretase APP -> C83 maximum rate (conc_unit/s)") # Table S1a row v_r1,alpha Vm 1.10
    km_alpha_secretase_app <- 0.186; label("Km1, alpha-secretase Michaelis constant for APP (conc_unit)") # Table S1a row v_r1,alpha Km 0.186
    vmax_beta_secretase <- 6.95; label("Vm2, beta-secretase APP -> C99 maximum rate, HEK APPswe (conc_unit/s)") # Table S1a row 'v_r2,beta (sw)' Vm 6.95
    km_beta_secretase <- 0.266; label("Km2, beta-secretase Michaelis constant for APP, HEK APPswe (conc_unit)") # Table S1a row 'v_r2,beta (sw)' Km 0.266
    vmax_gamma_secretase_c83 <- 14.6; label("Vm3, gamma-secretase C83 -> p3 maximum rate (conc_unit/s)") # Table S1a row v_r3,gamma Vm 14.6
    km_gamma_secretase_c83 <- 28.8; label("Km3, gamma-secretase Michaelis constant for C83 (conc_unit)") # Table S1a row v_r3,gamma Km 28.8
    vmax_gamma_secretase_c99 <- 1.71; label("Vm4, gamma-secretase C99 -> A-beta maximum rate (conc_unit/s)") # Table S1a row v_r4,gamma Vm 1.71
    km_gamma_secretase_c99 <- 0.915; label("Km4, gamma-secretase Michaelis constant for C99 (conc_unit)") # Table S1a row v_r4,gamma Km 0.915
    vmax_alpha_secretase_c99 <- 0.0223; label("Vm5, alpha-secretase C99 -> C83 maximum rate (conc_unit/s)") # Table S1a row v_r5,alpha Vm 0.0223
    km_alpha_secretase_c99 <- 0.0672; label("Km5, alpha-secretase Michaelis constant for C99 (conc_unit)") # Table S1a row v_r5,alpha Km 0.0672

    # Not printed in the paper; back-solved by the maintainers from Figure 3
    # (the A-beta plateau of the HEK APPwt curves is ~196% only at vr0 = 1,
    # and the HEK APPswe curves are reproduced at the same value).
    kin <- fixed(1); label("vr0, zero-order APP production rate (conc_unit/s)") # back-solved from Figure 3; not printed in the paper

    # Supplemental Table S1b, DPH-111122 row (nM). Table 2 names them KX, Ki1, Ki2.
    ki_gamma_secretase <- 0.163; label("Kic (KX), dissociation constant of free gamma-secretase for DPH-111122 (nM)") # Table S1b row DPH-111122 Kic 0.163
    kiu_gamma_secretase_c83 <- 94.3; label("Kiu1 (Ki1), dissociation constant of the gamma-secretase-C83 complex for DPH-111122 (nM)") # Table S1b row DPH-111122 Kiu1 94.3
    kiu_gamma_secretase_c99 <- 2.54; label("Kiu2 (Ki2), dissociation constant of the gamma-secretase-C99 complex for DPH-111122 (nM)") # Table S1b row DPH-111122 Kiu2 2.54

    # Supplemental Section 3: the constant C99 supply added to simulate
    # C99-transfected cells (Figure 4A). 0 in the fitted core model.
    k99 <- fixed(0); label("k99, constant C99 supply rate, 0 in the core model (conc_unit/s)") # Supplemental Section 3 'Model validation' k99
  })
  model({
    # Supplemental Table S1a gives rates per second; the model clock is hours.
    s_per_h <- 3600
    gsi <- CONC_DPH111122_NM

    # Drug-free steady state of Equations 5-7 with the parameters above
    # (kin = 1, k99 = 0), solved numerically by the maintainers. The paper
    # starts every simulation from this state (Methods, In Vitro Model).
    app(0) <- 0.043992062
    c99(0) <- 1.19295712
    c83(0) <- 0.157378084

    # Table 1: alpha-secretase with APP and C99 competing (r1, r5).
    den_alpha <- 1 + app / km_alpha_secretase_app + c99 / km_alpha_secretase_c99
    v1 <- vmax_alpha_secretase_app * (app / km_alpha_secretase_app) / den_alpha
    v5 <- vmax_alpha_secretase_c99 * (c99 / km_alpha_secretase_c99) / den_alpha
    # Table 1: beta-secretase (r2).
    v2 <- vmax_beta_secretase * (app / km_beta_secretase) / (1 + app / km_beta_secretase)
    # Table 2: gamma-secretase with C83 and C99 competing, mixed inhibition.
    f_kx <- 1 + gsi / ki_gamma_secretase
    den_gamma <- 1 + (c83 / km_gamma_secretase_c83) * (1 + gsi / kiu_gamma_secretase_c83) / f_kx + (c99 / km_gamma_secretase_c99) * (1 + gsi / kiu_gamma_secretase_c99) / f_kx
    v3 <- (vmax_gamma_secretase_c83 / f_kx) * (c83 / km_gamma_secretase_c83) / den_gamma
    v4 <- (vmax_gamma_secretase_c99 / f_kx) * (c99 / km_gamma_secretase_c99) / den_gamma

    # Equations 5-9 (with the Supplemental Section 3 C99 supply).
    d / dt(app) <- s_per_h * (kin - v1 - v2)
    d / dt(c99) <- s_per_h * (v2 - v5 - v4 + k99)
    d / dt(c83) <- s_per_h * (v1 + v5 - v3)
    d / dt(abeta) <- s_per_h * v4
    d / dt(p3) <- s_per_h * v3
  })
}
