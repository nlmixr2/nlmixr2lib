Kaveh_2017_nilotinib_invitro_qsp <- function() {
  description <- paste(
    "QSP. In vitro (mouse Arf-/- BCR-ABL+ B-ALL cell line).",
    "Coupled two-population mutation-proliferation ODE model of nilotinib and",
    "low-dose ionizing radiation (LDR) combination therapy in Philadelphia",
    "chromosome-positive acute lymphoblastic leukemia (Kaveh 2017).",
    "Tracks drug-sensitive (sens_cells) and drug-resistant (res_cells)",
    "normalized cell abundances with shared logistic carrying capacity K,",
    "linear nilotinib-radiation dose-response functions on proliferation and",
    "apoptosis rates (Eq. 2), continuous-time linear-quadratic radiation cell",
    "kill driven by cumulative dose rad_dose_cum via fast pulse trigger",
    "rad_depot (Supplement Eq. 3), and regime-dependent sensitive-to-resistant",
    "transformation rate nu. Constant or step-titrated nilotinib concentration",
    "(nM) is set by dosing into nilo_conc (and updated via evid = 5 replacement",
    "events); acute or fractionated radiation doses (Gy) are delivered into",
    "rad_depot. Deterministic least-squares fit: no inter-replicate variability",
    "or residual error reported."
  )
  reference <- paste(
    "Kaveh K, Takahashi Y, Farrar MA, Storme G, Guido M, Piepenburg J,",
    "Penning J, Foo J, Leder KZ, Hui SK. Combination therapeutics of Nilotinib",
    "and radiation in acute lymphoblastic leukemia as an effective method",
    "against drug-resistance. PLoS Comput Biol. 2017;13(7):e1005482.",
    "doi:10.1371/journal.pcbi.1005482. PMID 28683103; PMCID PMC5500007.",
    "Model equations from Main Text Eqs. 1-3 and Supporting Information S1 Text",
    "Eqs. 1-10."
  )
  vignette <- "Kaveh_2017_nilotinib"

  # Paper-mechanistic in-vitro QSP states without canonical compartment names
  # in data-raw/registers/compartments/ (rad_depot and rad_dose_cum are
  # canonical). nilo_conc holds the constant or step-titrated culture medium
  # concentration so schedules can be supplied via rxode2 dosing / evid = 5
  # replacement events; sens_cells and res_cells hold normalized sensitive and
  # resistant leukemia cell abundances.
  paper_specific_compartments <- c("nilo_conc", "sens_cells", "res_cells")

  dosing <- c("nilo_conc", "rad_depot")

  paper_specific_parameters <- c("f_res0", "lk_sens_res_comb", "lk_sens_res_nilo", "viab0")
  units <- list(
    time = "day",
    dosing = "nM for nilo_conc; Gy for rad_depot",
    concentration = "unitless (normalized cell viability); nM for nilo_conc"
  )

  compartmentData <- list(
    nilo_conc = list(
      analyte = "nilotinib",
      units = "nM",
      specimen = "culture medium",
      verified = TRUE
    ),
    rad_depot = list(
      analyte = "ionizing radiation",
      units = "Gy",
      specimen = "administration site",
      verified = TRUE
    ),
    rad_dose_cum = list(
      analyte = "cumulative ionizing radiation dose",
      units = "Gy",
      specimen = "not applicable",
      verified = TRUE
    ),
    sens_cells = list(
      analyte = "nilotinib-sensitive BCR-ABL+ B-ALL cells",
      units = "(fraction)",
      specimen = "not applicable",
      verified = TRUE
    ),
    res_cells = list(
      analyte = "nilotinib-resistant BCR-ABL+ B-ALL cells",
      units = "(fraction)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (mouse Arf-/- BCR-ABL+ B-ALL cell line)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "Philadelphia chromosome-positive (BCR-ABL+) acute lymphoblastic leukemia (ALL) murine cell line derived from Arf-/- (p19-/-) mouse bone marrow",
    dose_range = "Nilotinib 0, 6, 12.5, or 18 nM (refreshed at days 0, 3, 6, 8); X-ray irradiation 0, 1, 2, 4, 6, 8, or 10 Gy acute at day 0 (225 kV X-RAD 320); fractionated optimization up to 2 Gy over 5 days",
    notes = "5 x 10^5 cells plated per well in 6-well plates in alpha-MEM supplemented with 10% FBS; cell viability measured in triplicate by Trypan blue exclusion at days 1, 3, 6, 8, and 10 (time-series fit, Figs. 3a and 5) and at 72 h (independent dose-response validation, Fig. 6). In combination arms, 18 nM nilotinib was added 4 h prior to irradiation."
  )

  ini({
    # Baseline growth, apoptosis, and logistic carrying capacity (Table 1,
    # Table 2 'control' row, and Results 'Fitting the model to experimental
    # data'). Sensitive and resistant populations share baseline rates in the
    # absence of therapy (rS,0 = rR,0 and dS,0 = dR,0).
    lkgrow <- log(2.5369); label("Baseline proliferation rate of sensitive and resistant cells rS0 = rR0 (1/day)") # Table 1 and Table 2 control row: rS,0 = rR,0 = 2.5369
    lkdeath <- log(2.0550); label("Baseline apoptosis rate of sensitive and resistant cells dS0 = dR0 (1/day)") # Table 1 and Table 2 control row: dS,0 = dR,0 = 2.0550
    lpopmax <- log(4.2); label("Normalized logistic carrying capacity K (unitless)") # Results 'Fitting the model to experimental data': K = 4.2 in all cases

    # Linear nilotinib and nilotinib-radiation interaction coefficients (Eq. 2
    # and Table 1). Kept untransformed because four fitted coefficients are 0.0.
    slope_kgrow_sensitive_nilotinib <- 0.0155; label("Nilotinib inhibition slope on sensitive-cell proliferation rS1 (1/day/nM)") # Table 1: rS,1 = 0.0155
    slope_kgrow_resistant_nilotinib <- 0.0; label("Nilotinib inhibition slope on resistant-cell proliferation rR1 (1/day/nM)") # Table 1: rR,1 = 0.0
    slope_kgrow_sensitive_nilotinib_radiation <- 0.0140; label("Nilotinib-radiation synergy slope on sensitive-cell proliferation rS2 (1/day/nM/Gy)") # Table 1: rS,2 = 0.0140
    slope_kgrow_resistant_nilotinib_radiation <- 0.0; label("Nilotinib-radiation synergy slope on resistant-cell proliferation rR2 (1/day/nM/Gy)") # Table 1: rR,2 = 0.0
    slope_kdeath_sensitive_nilotinib <- 0.0; label("Nilotinib stimulation slope on sensitive-cell apoptosis dS1 (1/day/nM)") # Table 1: dS,1 = 0.0
    slope_kdeath_resistant_nilotinib <- 0.0; label("Nilotinib stimulation slope on resistant-cell apoptosis dR1 (1/day/nM)") # Table 1: dR,1 = 0.0
    slope_kdeath_sensitive_nilotinib_radiation <- 0.0025; label("Nilotinib-radiation synergy slope on sensitive-cell apoptosis dS2 (1/day/nM/Gy)") # Table 1: dS,2 = 0.0025
    slope_kdeath_resistant_nilotinib_radiation <- 0.0114; label("Nilotinib-radiation synergy slope on resistant-cell apoptosis dR2 (1/day/nM/Gy)") # Table 1: dR,2 = 0.0114

    # Sensitive-to-resistant transformation rate nu (Table 2; zero in control
    # and radiation-only arms).
    lk_sens_res_nilo <- log(0.0409); label("Sensitive-to-resistant transformation rate under nilotinib alone nu (1/day)") # Table 2 row 'nilo-only': nu = 0.0409
    lk_sens_res_comb <- log(0.1768); label("Sensitive-to-resistant transformation rate under nilotinib plus radiation nu (1/day)") # Table 2 rows 'nilo+ 2Gy' and 'nilo+ 4Gy': nu = 0.1768

    # Linear-quadratic radiosensitivity parameters (Eq. 3, Supplement Eq. 3,
    # Fig. 5 caption).
    lradiosensitivity_linear <- log(0.6647); label("Linear-quadratic radiosensitivity linear coefficient alpha (1/Gy)") # Fig 5 caption: alpha = 0.6647 (Delta alpha = +/-0.10)
    lradiosensitivity_quadratic <- log(0.079); label("Linear-quadratic radiosensitivity quadratic coefficient beta (1/Gy^2)") # Fig 5 caption: beta = 0.079 (Delta beta = +/-0.012)

    # Initial conditions (Results text and Supplement Section 0.2).
    f_res0 <- fixed(0.001); label("Initial resistant-cell fraction of total population (fraction)") # Results 'Fitting the model to experimental data': 0.1% of total population
    viab0 <- fixed(1); label("Initial normalized total cell viability x(0) (unitless)") # Supplement Section 0.2: normalized to initial population size (x(0) = 1; Fig 7 starts at 1.0)
  })

  model({
    # 1. Back-transformed structural parameters
    kgrow <- exp(lkgrow)
    kdeath <- exp(lkdeath)
    popmax <- exp(lpopmax)
    k_sens_res_nilo <- exp(lk_sens_res_nilo)
    k_sens_res_comb <- exp(lk_sens_res_comb)
    radiosensitivity_linear <- exp(lradiosensitivity_linear)
    radiosensitivity_quadratic <- exp(lradiosensitivity_quadratic)

    # 2. Fast radiation-pulse delivery device (Supplement Eq. 3 and Eqs. 6-7).
    # Each radiation dose (Gy) is dosed into rad_depot and transferred at fast
    # rate krad (1/day, ~2.9 min time constant) into cumulative dose
    # rad_dose_cum, so rad_rate = dD/dt and integral(rad_rate * (alpha +
    # 2*beta*D) dt) = alpha*(D_new - D_old) + beta*(D_new^2 - D_old^2). krad is
    # a solver convenience, not a fitted parameter.
    krad <- 500
    rad_rate <- krad * rad_depot

    # 3. Linear nilotinib and radiation dose-response (Main Text Eq. 2)
    r_s <- kgrow - (slope_kgrow_sensitive_nilotinib + slope_kgrow_sensitive_nilotinib_radiation * rad_dose_cum) * nilo_conc
    r_r <- kgrow - (slope_kgrow_resistant_nilotinib + slope_kgrow_resistant_nilotinib_radiation * rad_dose_cum) * nilo_conc
    d_s <- kdeath + (slope_kdeath_sensitive_nilotinib + slope_kdeath_sensitive_nilotinib_radiation * rad_dose_cum) * nilo_conc
    d_r <- kdeath + (slope_kdeath_resistant_nilotinib + slope_kdeath_resistant_nilotinib_radiation * rad_dose_cum) * nilo_conc

    # Regime-dependent sensitive-to-resistant transformation rate (Table 2;
    # zero in absence of nilotinib per Methods and Supplement Section 0.2).
    nu <- 0
    if (nilo_conc > 0) {
      if (rad_dose_cum + rad_depot > 1e-6) {
        nu <- k_sens_res_comb
      } else {
        nu <- k_sens_res_nilo
      }
    }

    # 4. ODE system (Supplement Eq. 3)
    viab_total <- sens_cells + res_cells
    logi <- 1 - viab_total / popmax
    lq_haz <- rad_rate * (radiosensitivity_linear + 2 * radiosensitivity_quadratic * rad_dose_cum)

    d/dt(nilo_conc) <- 0
    d/dt(rad_depot) <- -rad_rate
    d/dt(rad_dose_cum) <- rad_rate
    d/dt(sens_cells) <- r_s * sens_cells * logi - d_s * sens_cells - lq_haz * sens_cells - nu * sens_cells
    d/dt(res_cells) <- r_r * res_cells * logi - d_r * res_cells - lq_haz * res_cells + nu * sens_cells

    # 5. Initial conditions (Results text and Supplement Section 0.2)
    sens_cells(0) <- viab0 * (1 - f_res0)
    res_cells(0) <- viab0 * f_res0

    # 6. Derived outputs
    viability <- sens_cells + res_cells
    res_frac <- res_cells / (viability + 1e-12)
  })
}
