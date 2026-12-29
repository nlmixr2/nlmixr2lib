Roychowdhury_2023_tobramycin_colistin <- function() {
  description <- "In vitro (Pseudomonas aeruginosa PA14 biofilm, flow cell). Pharmacodynamic model of combined tobramycin and colistin killing of mature P. aeruginosa biofilms (Roychowdhury and Roth 2023, Figure 8A). The single-drug models run in parallel with no new parameters: each drug diffuses through the lumped boundary layer (analytic flux of the one-dimensional diffusion equation, switched to a no-flux bulk boundary when an exposure ends) and moves viable cells into its own damage cascade (five tobramycin transit states, one colistin transit state) at rate alpha * flux * C0^gamma; cells already in the tobramycin cascade enter the colistin transit state at the same colistin rate as naive cells. Cells leaving either cascade are dead, and the dead biovolume is the observed relative biovolume. Tobramycin and colistin parameters are the single-drug fits of Table 1; the combination was predicted, not fitted."
  reference <- "Roychowdhury S, Roth CM. Pharmacodynamic Model of the Dynamic Response of Pseudomonas aeruginosa Biofilms to Antibacterial Treatments. Biomedicines. 2023;11(8):2316. doi:10.3390/biomedicines11082316"
  vignette <- "Roychowdhury_2023_biofilm"
  units <- list(
    time = "h",
    dosing = "ug/mL (constant bulk concentrations supplied as covariates)",
    concentration = "relative biovolume (fraction of the maximum biovolume)"
  )

  paper_specific_compartments <- c(
    "viable",
    "damaged_tob1",
    "damaged_tob2",
    "damaged_tob3",
    "damaged_tob4",
    "damaged_tob5",
    "damaged_col1",
    "dead"
  )
  paper_specific_parameters <- c(
    "alpha_col",
    "alpha_tob",
    "betadiff_col",
    "betadiff_tob",
    "bl_viable"
  )

  compartmentData <- list(
    viable = list(
      analyte = "viable Pseudomonas aeruginosa PA14 biofilm cells",
      units = "fraction of maximum biovolume",
      specimen = "not applicable",
      verified = TRUE
    ),
    damaged_tob1 = list(
      analyte = "tobramycin-affected, non-dividing, membrane-intact P. aeruginosa cells (tobramycin transit state 1)",
      units = "fraction of maximum biovolume",
      specimen = "not applicable",
      verified = TRUE
    ),
    damaged_tob2 = list(
      analyte = "tobramycin-affected P. aeruginosa cells (tobramycin transit state 2)",
      units = "fraction of maximum biovolume",
      specimen = "not applicable",
      verified = TRUE
    ),
    damaged_tob3 = list(
      analyte = "tobramycin-affected P. aeruginosa cells (tobramycin transit state 3)",
      units = "fraction of maximum biovolume",
      specimen = "not applicable",
      verified = TRUE
    ),
    damaged_tob4 = list(
      analyte = "tobramycin-affected P. aeruginosa cells (tobramycin transit state 4)",
      units = "fraction of maximum biovolume",
      specimen = "not applicable",
      verified = TRUE
    ),
    damaged_tob5 = list(
      analyte = "tobramycin-affected P. aeruginosa cells (tobramycin transit state 5)",
      units = "fraction of maximum biovolume",
      specimen = "not applicable",
      verified = TRUE
    ),
    damaged_col1 = list(
      analyte = "colistin-affected, non-dividing, membrane-intact P. aeruginosa cells (colistin transit state)",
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
      description = "Constant tobramycin concentration in the bulk medium flowing over the biofilm while the supply is on (C0t)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Paper units ug/mL (= mg/L). Combination experiments used 5 or 50 ug/mL (Figure 8B); 0 removes the tobramycin pathway.",
      source_name = "C0t (Figure 8A)"
    ),
    CONC_COLISTIN_MGL = list(
      description = "Constant colistin concentration in the bulk medium flowing over the biofilm while the supply is on (C0c)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Paper units ug/mL (= mg/L). Combination experiments used 2.5, 10 or 25 ug/mL (Figure 8B); 0 removes the colistin pathway.",
      source_name = "C0c (Figure 8A)"
    ),
    T_EXPOSURE_TOBRAMYCIN = list(
      description = "Duration of the tobramycin supply to the flow cell, starting at model time 0 (t*)",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = "The combination experiments were continuous: supply a value beyond the end of the simulation (e.g. 1000). Exposures with betadiff_tob * T_EXPOSURE_TOBRAMYCIN < 0.2 (shorter than about 1 h) are outside the accuracy range of the truncated post-exposure series and the model returns NaN for them.",
      source_name = "t* (Appendix S1)"
    ),
    T_EXPOSURE_COLISTIN = list(
      description = "Duration of the colistin supply to the flow cell, starting at model time 0 (t*)",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = "The combination experiments were continuous: supply a value beyond the end of the simulation (e.g. 1000). Exposures with betadiff_col * T_EXPOSURE_COLISTIN < 0.2 (shorter than about 0.5 h) are outside the accuracy range of the truncated post-exposure series and the model returns NaN for them.",
      source_name = "t* (Appendix S1)"
    )
  )

  population <- list(
    species = "in vitro (Pseudomonas aeruginosa PA14, GFP-tagged, biofilm)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "Mature (48 h) P. aeruginosa biofilms grown in a flow cell at 30 degC in minimal medium with 0.5 mM citrate at 3.3 mL/h; dead biovolume tracked by propidium iodide fluorescence with automated microscopy",
    dose_range = "Tobramycin + colistin, continuous: 5 + 10, 5 + 25, 50 + 2.5 and 50 + 10 ug/mL (Figure 8B)",
    notes = "Experimental data are those of Musken et al. 2018 (Antimicrob Agents Chemother 62:e01635-18), re-analysed by Roychowdhury and Roth 2023. Model time 0 is the arrival of drug at the biofilm (1.5 h tubing transit subtracted). The combination model is a prediction from the single-drug parameter sets."
  )

  ini({
    kgrow <- 0.0321
    label("Specific growth rate of the viable biofilm population, mu (1/h)") # Table 1, row 'mu_B', TOB column; which single-drug growth rate the combination used is not stated, the Figure 8B model plateaus (0.894-0.897 digitised) match the TOB value (0.892-0.895) better than the CST value (0.890)
    bl_viable <- 0.89
    label("Initial relative biovolume of the viable biofilm state (fraction)") # Section 2.2 colistin initial condition; Figure 8B model plateaus at 0.89 (0.81 cannot reach it)

    alpha_tob <- 0.0002
    label("Tobramycin rate constant for drug effect on biofilm, alpha, units (ug/mL)^-gamma/h with gamma = 3.533 ((mL/ug)^3.533/h)") # Table 1, row 'alpha', TOB column
    betadiff_tob <- 0.2088
    label("Tobramycin normalised drug diffusivity, beta = pi^2 * D / H^2 (1/h)") # Table 1, row 'beta', TOB column
    hill_tob <- 3.5330
    label("Tobramycin cooperativity exponent on the bulk concentration, gamma (unitless)") # Table 1, row 'gamma', TOB column
    ktr_tob <- 0.5424
    label("Tobramycin transit rate through the damage cascade, k_tt (1/h)") # Table 1, row 'k_t', TOB column

    alpha_col <- 0.0082
    label("Colistin rate constant for drug effect on biofilm, alpha, units (ug/mL)^-gamma/h with gamma = 4.4313 ((mL/ug)^4.4313/h)") # Table 1, row 'alpha', CST column
    betadiff_col <- 0.3986
    label("Colistin normalised drug diffusivity, beta = pi^2 * D / H^2 (1/h)") # Table 1, row 'beta', CST column
    hill_col <- 4.4313
    label("Colistin cooperativity exponent on the bulk concentration, gamma (unitless)") # Table 1, row 'gamma', CST column
    ktr_col <- 1.8924
    label("Colistin transit rate from the damaged to the dead state, k_tc (1/h)") # Table 1, row 'k_t', CST column

    addSd <- fixed(0)
    label("Additive residual error on the relative dead biovolume (fraction)") # not reported: prediction from the single-drug least-squares fits
  })
  model({
    # Normalised diffusive flux of drug into the biofilm, J / (D * C0 / H)
    # (Appendix S1). While the bulk supply is on (t < T_EXPOSURE_TOBRAMYCIN): Eq. S6,
    # 1 + 2 * sum((-1)^n * exp(-n^2 * beta * t)), the bracket of Eq. 8,
    # evaluated by its large-time series for beta * t >= 1 and by the
    # equivalent small-time (Jacobi-transformed) series below that.
    btd_tob <- betadiff_tob * t
    fon_tob <- 0
    if (btd_tob >= 1) {
      fon_tob <- 1 + 2 * (-exp(-btd_tob) + exp(-4 * btd_tob) - exp(-9 * btd_tob) + exp(-16 * btd_tob) - exp(-25 * btd_tob) + exp(-36 * btd_tob) - exp(-49 * btd_tob) + exp(-64 * btd_tob))
    } else if (btd_tob > 0) {
      fon_tob <- 2 / sqrt(btd_tob / pi) * (exp(-1 * pi^2 / (4 * btd_tob)) + exp(-9 * pi^2 / (4 * btd_tob)) + exp(-25 * pi^2 / (4 * btd_tob)) + exp(-49 * pi^2 / (4 * btd_tob)) + exp(-81 * pi^2 / (4 * btd_tob)) + exp(-121 * pi^2 / (4 * btd_tob)))
    }
    # After the supply is switched off at t* = T_EXPOSURE_TOBRAMYCIN the bulk side of the
    # layer is no-flux and the layer drains into the biofilm (Eqs. S7-S11;
    # S10 evaluated at tau*, S8 with d(theta)/d(xi) = 0 at xi = 1). Eq. S11 is
    # rearranged as theta3(t*) * F(t') - (8/pi) * sum_m s_m/m exp(-m^2 beta t'/4) c_m
    # with c_m = sum_n e_n n^2 / (n^2 - m^2/4), e_n = exp(-n^2 beta t*), so the
    # slowly converging part is carried in closed form by F(t').
    bts_tob <- betadiff_tob * T_EXPOSURE_TOBRAMYCIN
    btp_tob <- betadiff_tob * max(t - T_EXPOSURE_TOBRAMYCIN, 0)
    e1_tob <- exp(-1 * bts_tob)
    e2_tob <- exp(-4 * bts_tob)
    e3_tob <- exp(-9 * bts_tob)
    e4_tob <- exp(-16 * bts_tob)
    e5_tob <- exp(-25 * bts_tob)
    e6_tob <- exp(-36 * bts_tob)
    e7_tob <- exp(-49 * bts_tob)
    e8_tob <- exp(-64 * bts_tob)
    s3_tob <- 1 + 2 * (e1_tob + e2_tob + e3_tob + e4_tob + e5_tob + e6_tob + e7_tob + e8_tob)
    frel_tob <- 1
    if (btp_tob >= 1) {
      frel_tob <- 4 / pi * (exp(-btp_tob / 4) - exp(-9 * btp_tob / 4) / 3 + exp(-25 * btp_tob / 4) / 5 - exp(-49 * btp_tob / 4) / 7 + exp(-81 * btp_tob / 4) / 9)
    } else if (btp_tob > 0) {
      frel_tob <- 1 - 2 * (erfc(1 * pi / (2 * sqrt(btp_tob))) - erfc(3 * pi / (2 * sqrt(btp_tob))) + erfc(5 * pi / (2 * sqrt(btp_tob))) - erfc(7 * pi / (2 * sqrt(btp_tob))))
    }
    c1_tob <- e1_tob * 4 / 3 + e2_tob * 16 / 15 + e3_tob * 36 / 35 + e4_tob * 64 / 63 + e5_tob * 100 / 99 + e6_tob * 144 / 143 + e7_tob * 196 / 195 + e8_tob * 256 / 255
    c3_tob <- -e1_tob * 4 / 5 + e2_tob * 16 / 7 + e3_tob * 36 / 27 + e4_tob * 64 / 55 + e5_tob * 100 / 91 + e6_tob * 144 / 135 + e7_tob * 196 / 187 + e8_tob * 256 / 247
    c5_tob <- -e1_tob * 4 / 21 - e2_tob * 16 / 9 + e3_tob * 36 / 11 + e4_tob * 64 / 39 + e5_tob * 100 / 75 + e6_tob * 144 / 119 + e7_tob * 196 / 171 + e8_tob * 256 / 231
    c7_tob <- -e1_tob * 4 / 45 - e2_tob * 16 / 33 - e3_tob * 36 / 13 + e4_tob * 64 / 15 + e5_tob * 100 / 51 + e6_tob * 144 / 95 + e7_tob * 196 / 147 + e8_tob * 256 / 207
    c9_tob <- -e1_tob * 4 / 77 - e2_tob * 16 / 65 - e3_tob * 36 / 45 - e4_tob * 64 / 17 + e5_tob * 100 / 19 + e6_tob * 144 / 63 + e7_tob * 196 / 115 + e8_tob * 256 / 175
    c11_tob <- -e1_tob * 4 / 117 - e2_tob * 16 / 105 - e3_tob * 36 / 85 - e4_tob * 64 / 57 - e5_tob * 100 / 21 + e6_tob * 144 / 23 + e7_tob * 196 / 75 + e8_tob * 256 / 135
    c13_tob <- -e1_tob * 4 / 165 - e2_tob * 16 / 153 - e3_tob * 36 / 133 - e4_tob * 64 / 105 - e5_tob * 100 / 69 - e6_tob * 144 / 25 + e7_tob * 196 / 27 + e8_tob * 256 / 87
    c15_tob <- -e1_tob * 4 / 221 - e2_tob * 16 / 209 - e3_tob * 36 / 189 - e4_tob * 64 / 161 - e5_tob * 100 / 125 - e6_tob * 144 / 81 - e7_tob * 196 / 29 + e8_tob * 256 / 31
    c17_tob <- -e1_tob * 4 / 285 - e2_tob * 16 / 273 - e3_tob * 36 / 253 - e4_tob * 64 / 225 - e5_tob * 100 / 189 - e6_tob * 144 / 145 - e7_tob * 196 / 93 - e8_tob * 256 / 33
    c19_tob <- -e1_tob * 4 / 357 - e2_tob * 16 / 345 - e3_tob * 36 / 325 - e4_tob * 64 / 297 - e5_tob * 100 / 261 - e6_tob * 144 / 217 - e7_tob * 196 / 165 - e8_tob * 256 / 105
    c21_tob <- -e1_tob * 4 / 437 - e2_tob * 16 / 425 - e3_tob * 36 / 405 - e4_tob * 64 / 377 - e5_tob * 100 / 341 - e6_tob * 144 / 297 - e7_tob * 196 / 245 - e8_tob * 256 / 185
    foff_tob <- s3_tob * frel_tob - 8 / pi * (exp(-1 * btp_tob / 4) * c1_tob / 1 - exp(-9 * btp_tob / 4) * c3_tob / 3 + exp(-25 * btp_tob / 4) * c5_tob / 5 - exp(-49 * btp_tob / 4) * c7_tob / 7 + exp(-81 * btp_tob / 4) * c9_tob / 9 - exp(-121 * btp_tob / 4) * c11_tob / 11 + exp(-169 * btp_tob / 4) * c13_tob / 13 - exp(-225 * btp_tob / 4) * c15_tob / 15 + exp(-289 * btp_tob / 4) * c17_tob / 17 - exp(-361 * btp_tob / 4) * c19_tob / 19 + exp(-441 * btp_tob / 4) * c21_tob / 21)
    flux_tob <- fon_tob
    if (t >= T_EXPOSURE_TOBRAMYCIN) {
      flux_tob <- foff_tob
    }

    # Normalised diffusive flux of drug into the biofilm, J / (D * C0 / H)
    # (Appendix S1). While the bulk supply is on (t < T_EXPOSURE_COLISTIN): Eq. S6,
    # 1 + 2 * sum((-1)^n * exp(-n^2 * beta * t)), the bracket of Eq. 8,
    # evaluated by its large-time series for beta * t >= 1 and by the
    # equivalent small-time (Jacobi-transformed) series below that.
    btd_col <- betadiff_col * t
    fon_col <- 0
    if (btd_col >= 1) {
      fon_col <- 1 + 2 * (-exp(-btd_col) + exp(-4 * btd_col) - exp(-9 * btd_col) + exp(-16 * btd_col) - exp(-25 * btd_col) + exp(-36 * btd_col) - exp(-49 * btd_col) + exp(-64 * btd_col))
    } else if (btd_col > 0) {
      fon_col <- 2 / sqrt(btd_col / pi) * (exp(-1 * pi^2 / (4 * btd_col)) + exp(-9 * pi^2 / (4 * btd_col)) + exp(-25 * pi^2 / (4 * btd_col)) + exp(-49 * pi^2 / (4 * btd_col)) + exp(-81 * pi^2 / (4 * btd_col)) + exp(-121 * pi^2 / (4 * btd_col)))
    }
    # After the supply is switched off at t* = T_EXPOSURE_COLISTIN the bulk side of the
    # layer is no-flux and the layer drains into the biofilm (Eqs. S7-S11;
    # S10 evaluated at tau*, S8 with d(theta)/d(xi) = 0 at xi = 1). Eq. S11 is
    # rearranged as theta3(t*) * F(t') - (8/pi) * sum_m s_m/m exp(-m^2 beta t'/4) c_m
    # with c_m = sum_n e_n n^2 / (n^2 - m^2/4), e_n = exp(-n^2 beta t*), so the
    # slowly converging part is carried in closed form by F(t').
    bts_col <- betadiff_col * T_EXPOSURE_COLISTIN
    btp_col <- betadiff_col * max(t - T_EXPOSURE_COLISTIN, 0)
    e1_col <- exp(-1 * bts_col)
    e2_col <- exp(-4 * bts_col)
    e3_col <- exp(-9 * bts_col)
    e4_col <- exp(-16 * bts_col)
    e5_col <- exp(-25 * bts_col)
    e6_col <- exp(-36 * bts_col)
    e7_col <- exp(-49 * bts_col)
    e8_col <- exp(-64 * bts_col)
    s3_col <- 1 + 2 * (e1_col + e2_col + e3_col + e4_col + e5_col + e6_col + e7_col + e8_col)
    frel_col <- 1
    if (btp_col >= 1) {
      frel_col <- 4 / pi * (exp(-btp_col / 4) - exp(-9 * btp_col / 4) / 3 + exp(-25 * btp_col / 4) / 5 - exp(-49 * btp_col / 4) / 7 + exp(-81 * btp_col / 4) / 9)
    } else if (btp_col > 0) {
      frel_col <- 1 - 2 * (erfc(1 * pi / (2 * sqrt(btp_col))) - erfc(3 * pi / (2 * sqrt(btp_col))) + erfc(5 * pi / (2 * sqrt(btp_col))) - erfc(7 * pi / (2 * sqrt(btp_col))))
    }
    c1_col <- e1_col * 4 / 3 + e2_col * 16 / 15 + e3_col * 36 / 35 + e4_col * 64 / 63 + e5_col * 100 / 99 + e6_col * 144 / 143 + e7_col * 196 / 195 + e8_col * 256 / 255
    c3_col <- -e1_col * 4 / 5 + e2_col * 16 / 7 + e3_col * 36 / 27 + e4_col * 64 / 55 + e5_col * 100 / 91 + e6_col * 144 / 135 + e7_col * 196 / 187 + e8_col * 256 / 247
    c5_col <- -e1_col * 4 / 21 - e2_col * 16 / 9 + e3_col * 36 / 11 + e4_col * 64 / 39 + e5_col * 100 / 75 + e6_col * 144 / 119 + e7_col * 196 / 171 + e8_col * 256 / 231
    c7_col <- -e1_col * 4 / 45 - e2_col * 16 / 33 - e3_col * 36 / 13 + e4_col * 64 / 15 + e5_col * 100 / 51 + e6_col * 144 / 95 + e7_col * 196 / 147 + e8_col * 256 / 207
    c9_col <- -e1_col * 4 / 77 - e2_col * 16 / 65 - e3_col * 36 / 45 - e4_col * 64 / 17 + e5_col * 100 / 19 + e6_col * 144 / 63 + e7_col * 196 / 115 + e8_col * 256 / 175
    c11_col <- -e1_col * 4 / 117 - e2_col * 16 / 105 - e3_col * 36 / 85 - e4_col * 64 / 57 - e5_col * 100 / 21 + e6_col * 144 / 23 + e7_col * 196 / 75 + e8_col * 256 / 135
    c13_col <- -e1_col * 4 / 165 - e2_col * 16 / 153 - e3_col * 36 / 133 - e4_col * 64 / 105 - e5_col * 100 / 69 - e6_col * 144 / 25 + e7_col * 196 / 27 + e8_col * 256 / 87
    c15_col <- -e1_col * 4 / 221 - e2_col * 16 / 209 - e3_col * 36 / 189 - e4_col * 64 / 161 - e5_col * 100 / 125 - e6_col * 144 / 81 - e7_col * 196 / 29 + e8_col * 256 / 31
    c17_col <- -e1_col * 4 / 285 - e2_col * 16 / 273 - e3_col * 36 / 253 - e4_col * 64 / 225 - e5_col * 100 / 189 - e6_col * 144 / 145 - e7_col * 196 / 93 - e8_col * 256 / 33
    c19_col <- -e1_col * 4 / 357 - e2_col * 16 / 345 - e3_col * 36 / 325 - e4_col * 64 / 297 - e5_col * 100 / 261 - e6_col * 144 / 217 - e7_col * 196 / 165 - e8_col * 256 / 105
    c21_col <- -e1_col * 4 / 437 - e2_col * 16 / 425 - e3_col * 36 / 405 - e4_col * 64 / 377 - e5_col * 100 / 341 - e6_col * 144 / 297 - e7_col * 196 / 245 - e8_col * 256 / 185
    foff_col <- s3_col * frel_col - 8 / pi * (exp(-1 * btp_col / 4) * c1_col / 1 - exp(-9 * btp_col / 4) * c3_col / 3 + exp(-25 * btp_col / 4) * c5_col / 5 - exp(-49 * btp_col / 4) * c7_col / 7 + exp(-81 * btp_col / 4) * c9_col / 9 - exp(-121 * btp_col / 4) * c11_col / 11 + exp(-169 * btp_col / 4) * c13_col / 13 - exp(-225 * btp_col / 4) * c15_col / 15 + exp(-289 * btp_col / 4) * c17_col / 17 - exp(-361 * btp_col / 4) * c19_col / 19 + exp(-441 * btp_col / 4) * c21_col / 21)
    flux_col <- fon_col
    if (t >= T_EXPOSURE_COLISTIN) {
      flux_col <- foff_col
    }

    # Exposures shorter than the series' accuracy range give NaN (see covariateData)
    if (bts_tob < 0.2) {
      flux_tob <- NaN
    }
    if (bts_col < 0.2) {
      flux_col <- NaN
    }

    # Entry rates into each damage cascade, ks(alpha, beta) * C0^gamma (Eqs. 2 and 8)
    kill_tob <- alpha_tob * flux_tob * CONC_TOBRAMYCIN_MGL^hill_tob
    kill_col <- alpha_col * flux_col * CONC_COLISTIN_MGL^hill_col

    viable(0) <- bl_viable

    # Figure 8A: Eqs. 1-7 for each drug in parallel, plus the k_sc paths from every
    # tobramycin transit state into the colistin transit state
    total <- viable + damaged_tob1 + damaged_tob2 + damaged_tob3 + damaged_tob4 + damaged_tob5 + damaged_col1 + dead
    d/dt(viable) <- viable * (kgrow * (1 - total) - kill_tob - kill_col)
    d/dt(damaged_tob1) <- kill_tob * viable - ktr_tob * damaged_tob1 - kill_col * damaged_tob1
    d/dt(damaged_tob2) <- ktr_tob * (damaged_tob1 - damaged_tob2) - kill_col * damaged_tob2
    d/dt(damaged_tob3) <- ktr_tob * (damaged_tob2 - damaged_tob3) - kill_col * damaged_tob3
    d/dt(damaged_tob4) <- ktr_tob * (damaged_tob3 - damaged_tob4) - kill_col * damaged_tob4
    d/dt(damaged_tob5) <- ktr_tob * (damaged_tob4 - damaged_tob5) - kill_col * damaged_tob5
    d/dt(damaged_col1) <- kill_col * (viable + damaged_tob1 + damaged_tob2 + damaged_tob3 + damaged_tob4 + damaged_tob5) - ktr_col * damaged_col1
    d/dt(dead) <- ktr_tob * damaged_tob5 + ktr_col * damaged_col1

    dead ~ add(addSd)
  })
}
