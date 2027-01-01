Roychowdhury_2023_tobramycin <- function() {
  description <- "In vitro (Pseudomonas aeruginosa PA14 biofilm, flow cell). Pharmacodynamic model of tobramycin killing of mature P. aeruginosa biofilms (Roychowdhury and Roth 2023). Drug in the bulk medium at a constant concentration diffuses through a lumped boundary layer to the biofilm; the time course of the diffusive flux is the analytic solution of the one-dimensional diffusion equation (lumped normalised diffusivity beta), switched to a no-flux bulk boundary when a transient exposure ends. Viable biofilm cells grow logistically against a total-biovolume capacity of 1 and enter a five-compartment damage (transit) cascade at rate alpha * flux * C0^gamma; cells leaving the last transit state are dead, and the dead biovolume is the observed relative biovolume (propidium iodide fluorescence normalised to its maximum). Deterministic fit by a genetic algorithm to continuous exposures of 5, 20 and 50 ug/mL; no between-experiment variability or residual error is reported."
  reference <- "Roychowdhury S, Roth CM. Pharmacodynamic Model of the Dynamic Response of Pseudomonas aeruginosa Biofilms to Antibacterial Treatments. Biomedicines. 2023;11(8):2316. doi:10.3390/biomedicines11082316"
  vignette <- "Roychowdhury_2023_biofilm"
  units <- list(
    time = "h",
    dosing = "ug/mL (constant bulk concentration supplied as a covariate)",
    concentration = "relative biovolume (fraction of the maximum biovolume)"
  )

  paper_specific_compartments <- c("viable", "dead")
  paper_specific_parameters <- c("kdiff_biofilm")

  compartmentData <- list(
    viable = list(
      analyte = "viable Pseudomonas aeruginosa PA14 biofilm cells",
      units = "fraction of maximum biovolume",
      specimen = "not applicable",
      verified = TRUE
    ),
    damaged_cells1 = list(
      analyte = "tobramycin-affected, non-dividing, membrane-intact P. aeruginosa cells (transit state 1)",
      units = "fraction of maximum biovolume",
      specimen = "not applicable",
      verified = TRUE
    ),
    damaged_cells2 = list(
      analyte = "tobramycin-affected P. aeruginosa cells (transit state 2)",
      units = "fraction of maximum biovolume",
      specimen = "not applicable",
      verified = TRUE
    ),
    damaged_cells3 = list(
      analyte = "tobramycin-affected P. aeruginosa cells (transit state 3)",
      units = "fraction of maximum biovolume",
      specimen = "not applicable",
      verified = TRUE
    ),
    damaged_cells4 = list(
      analyte = "tobramycin-affected P. aeruginosa cells (transit state 4)",
      units = "fraction of maximum biovolume",
      specimen = "not applicable",
      verified = TRUE
    ),
    damaged_cells5 = list(
      analyte = "tobramycin-affected P. aeruginosa cells (transit state 5)",
      units = "fraction of maximum biovolume",
      specimen = "not applicable",
      verified = TRUE
    ),
    dead = list(
      analyte = "dead (propidium-iodide-staining) P. aeruginosa biovolume",
      units = "fraction of maximum biovolume",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONC_TOBRAMYCIN_MGL = list(
      description = "Constant tobramycin concentration in the bulk medium flowing over the biofilm while the supply is on (C0)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Paper units ug/mL (= mg/L). Studied at 5, 20 and 50 ug/mL. Enters the model as C0^gamma (Eq. 2); 0 gives the drug-free control.",
      source_name = "C0 (Eqs. 1-2)"
    ),
    T_EXPOSURE_TOBRAMYCIN = list(
      description = "Duration of the tobramycin supply to the flow cell, starting at model time 0 (t*)",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = "4 h in the transient-exposure experiments (Figure 4); for continuous exposure supply a value beyond the end of the simulation (e.g. 1000). Exposures with betadiff * T_EXPOSURE_TOBRAMYCIN < 0.2 (shorter than about 1 h) are outside the accuracy range of the truncated post-exposure series and the model returns NaN for them.",
      source_name = "t* (Appendix S1)"
    )
  )

  population <- list(
    species = "in vitro (Pseudomonas aeruginosa PA14, GFP-tagged, biofilm)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "Mature (48 h) P. aeruginosa biofilms grown in a flow cell at 30 degC in minimal medium with 0.5 mM citrate at 3.3 mL/h; dead biovolume tracked by propidium iodide fluorescence with automated microscopy for up to 24 h",
    dose_range = "Tobramycin 5, 20 and 50 ug/mL, continuous (fitted) or for the first 4 h (predicted)",
    notes = "Experimental data are those of Musken et al. 2018 (Antimicrob Agents Chemother 62:e01635-18), re-analysed by Roychowdhury and Roth 2023. The 1.5 h transit of drug through the tubing was subtracted from the raw times, so model time 0 is the arrival of drug at the biofilm. One parameter set was fitted to the ensemble of the three continuous exposures."
  )

  ini({
    kgrow <- 0.0321
    label("Specific growth rate of the viable biofilm population, mu_B (1/h)") # Table 1, row 'mu_B', TOB column
    kkill_biofilm <- 0.0002
    label("Rate constant for drug effect on biofilm, alpha, units (ug/mL)^-gamma/h with gamma = 3.533 ((mL/ug)^3.533/h)") # Table 1, row 'alpha', TOB column
    kdiff_biofilm <- 0.2088
    label("Normalised drug diffusivity, beta = pi^2 * D / H^2 (1/h)") # Table 1, row 'beta', TOB column
    hill <- 3.5330
    label("Cooperativity exponent on the bulk concentration, gamma (unitless)") # Table 1, row 'gamma', TOB column
    ktr <- 0.5424
    label("Intercompartmental transit rate through the damage cascade, k_t (1/h)") # Table 1, row 'k_t', TOB column
    bl_viable <- 0.81
    label("Initial relative biovolume of the viable biofilm state (fraction)") # Section 2.2: 'initial relative density of the biofilm state was set to 0.81 for the tobramycin treatment'

    addSd <- fixed(0)
    label("Additive residual error on the relative dead biovolume (fraction)") # not reported: least-squares genetic-algorithm fit, Section 2.2
  })
  model({
    # Normalised diffusive flux of drug into the biofilm, J / (D * C0 / H)
    # (Appendix S1). While the bulk supply is on (t < T_EXPOSURE_TOBRAMYCIN): Eq. S6,
    # 1 + 2 * sum((-1)^n * exp(-n^2 * beta * t)), the bracket of Eq. 8,
    # evaluated by its large-time series for beta * t >= 1 and by the
    # equivalent small-time (Jacobi-transformed) series below that.
    btd <- kdiff_biofilm * t
    fon <- 0
    if (btd >= 1) {
      fon <- 1 + 2 * (-exp(-btd) + exp(-4 * btd) - exp(-9 * btd) + exp(-16 * btd) - exp(-25 * btd) + exp(-36 * btd) - exp(-49 * btd) + exp(-64 * btd))
    } else if (btd > 0) {
      fon <- 2 / sqrt(btd / pi) * (exp(-1 * pi^2 / (4 * btd)) + exp(-9 * pi^2 / (4 * btd)) + exp(-25 * pi^2 / (4 * btd)) + exp(-49 * pi^2 / (4 * btd)) + exp(-81 * pi^2 / (4 * btd)) + exp(-121 * pi^2 / (4 * btd)))
    }
    # After the supply is switched off at t* = T_EXPOSURE_TOBRAMYCIN the bulk side of the
    # layer is no-flux and the layer drains into the biofilm (Eqs. S7-S11;
    # S10 evaluated at tau*, S8 with d(theta)/d(xi) = 0 at xi = 1). Eq. S11 is
    # rearranged as theta3(t*) * F(t') - (8/pi) * sum_m s_m/m exp(-m^2 beta t'/4) c_m
    # with c_m = sum_n e_n n^2 / (n^2 - m^2/4), e_n = exp(-n^2 beta t*), so the
    # slowly converging part is carried in closed form by F(t').
    bts <- kdiff_biofilm * T_EXPOSURE_TOBRAMYCIN
    btp <- kdiff_biofilm * max(t - T_EXPOSURE_TOBRAMYCIN, 0)
    e1 <- exp(-1 * bts)
    e2 <- exp(-4 * bts)
    e3 <- exp(-9 * bts)
    e4 <- exp(-16 * bts)
    e5 <- exp(-25 * bts)
    e6 <- exp(-36 * bts)
    e7 <- exp(-49 * bts)
    e8 <- exp(-64 * bts)
    s3 <- 1 + 2 * (e1 + e2 + e3 + e4 + e5 + e6 + e7 + e8)
    frel <- 1
    if (btp >= 1) {
      frel <- 4 / pi * (exp(-btp / 4) - exp(-9 * btp / 4) / 3 + exp(-25 * btp / 4) / 5 - exp(-49 * btp / 4) / 7 + exp(-81 * btp / 4) / 9)
    } else if (btp > 0) {
      frel <- 1 - 2 * (erfc(1 * pi / (2 * sqrt(btp))) - erfc(3 * pi / (2 * sqrt(btp))) + erfc(5 * pi / (2 * sqrt(btp))) - erfc(7 * pi / (2 * sqrt(btp))))
    }
    c1 <- e1 * 4 / 3 + e2 * 16 / 15 + e3 * 36 / 35 + e4 * 64 / 63 + e5 * 100 / 99 + e6 * 144 / 143 + e7 * 196 / 195 + e8 * 256 / 255
    c3 <- -e1 * 4 / 5 + e2 * 16 / 7 + e3 * 36 / 27 + e4 * 64 / 55 + e5 * 100 / 91 + e6 * 144 / 135 + e7 * 196 / 187 + e8 * 256 / 247
    c5 <- -e1 * 4 / 21 - e2 * 16 / 9 + e3 * 36 / 11 + e4 * 64 / 39 + e5 * 100 / 75 + e6 * 144 / 119 + e7 * 196 / 171 + e8 * 256 / 231
    c7 <- -e1 * 4 / 45 - e2 * 16 / 33 - e3 * 36 / 13 + e4 * 64 / 15 + e5 * 100 / 51 + e6 * 144 / 95 + e7 * 196 / 147 + e8 * 256 / 207
    c9 <- -e1 * 4 / 77 - e2 * 16 / 65 - e3 * 36 / 45 - e4 * 64 / 17 + e5 * 100 / 19 + e6 * 144 / 63 + e7 * 196 / 115 + e8 * 256 / 175
    c11 <- -e1 * 4 / 117 - e2 * 16 / 105 - e3 * 36 / 85 - e4 * 64 / 57 - e5 * 100 / 21 + e6 * 144 / 23 + e7 * 196 / 75 + e8 * 256 / 135
    c13 <- -e1 * 4 / 165 - e2 * 16 / 153 - e3 * 36 / 133 - e4 * 64 / 105 - e5 * 100 / 69 - e6 * 144 / 25 + e7 * 196 / 27 + e8 * 256 / 87
    c15 <- -e1 * 4 / 221 - e2 * 16 / 209 - e3 * 36 / 189 - e4 * 64 / 161 - e5 * 100 / 125 - e6 * 144 / 81 - e7 * 196 / 29 + e8 * 256 / 31
    c17 <- -e1 * 4 / 285 - e2 * 16 / 273 - e3 * 36 / 253 - e4 * 64 / 225 - e5 * 100 / 189 - e6 * 144 / 145 - e7 * 196 / 93 - e8 * 256 / 33
    c19 <- -e1 * 4 / 357 - e2 * 16 / 345 - e3 * 36 / 325 - e4 * 64 / 297 - e5 * 100 / 261 - e6 * 144 / 217 - e7 * 196 / 165 - e8 * 256 / 105
    c21 <- -e1 * 4 / 437 - e2 * 16 / 425 - e3 * 36 / 405 - e4 * 64 / 377 - e5 * 100 / 341 - e6 * 144 / 297 - e7 * 196 / 245 - e8 * 256 / 185
    foff <- s3 * frel - 8 / pi * (exp(-1 * btp / 4) * c1 / 1 - exp(-9 * btp / 4) * c3 / 3 + exp(-25 * btp / 4) * c5 / 5 - exp(-49 * btp / 4) * c7 / 7 + exp(-81 * btp / 4) * c9 / 9 - exp(-121 * btp / 4) * c11 / 11 + exp(-169 * btp / 4) * c13 / 13 - exp(-225 * btp / 4) * c15 / 15 + exp(-289 * btp / 4) * c17 / 17 - exp(-361 * btp / 4) * c19 / 19 + exp(-441 * btp / 4) * c21 / 21)
    flux <- fon
    if (t >= T_EXPOSURE_TOBRAMYCIN) {
      flux <- foff
    }
    # Exposures shorter than the series' accuracy range give NaN (see covariateData)
    if (bts < 0.2) {
      flux <- NaN
    }

    # Eq. 2 entry rate into the damage cascade, ks(alpha, beta) * C0^gamma (Eq. 8)
    kill <- kkill_biofilm * flux * CONC_TOBRAMYCIN_MGL^hill

    viable(0) <- bl_viable

    # Eqs. 1-7 (D2-D5 written kt * (D_{i-1} - D_i), the bracket lost in the HTML rendering)
    total <- viable + damaged_cells1 + damaged_cells2 + damaged_cells3 + damaged_cells4 + damaged_cells5 + dead
    d/dt(viable) <- viable * (kgrow * (1 - total) - kill)
    d/dt(damaged_cells1) <- kill * viable - ktr * damaged_cells1
    d/dt(damaged_cells2) <- ktr * (damaged_cells1 - damaged_cells2)
    d/dt(damaged_cells3) <- ktr * (damaged_cells2 - damaged_cells3)
    d/dt(damaged_cells4) <- ktr * (damaged_cells3 - damaged_cells4)
    d/dt(damaged_cells5) <- ktr * (damaged_cells4 - damaged_cells5)
    d/dt(dead) <- ktr * damaged_cells5

    dead ~ add(addSd)
  })
}
