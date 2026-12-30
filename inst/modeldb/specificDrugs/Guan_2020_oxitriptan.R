Guan_2020_oxitriptan <- function() {
  description <- paste(
    "Population PK/PD model of the oral 5-hydroxytryptophan (5-HTP, oxitriptan) challenge test",
    "in healthy adult men (Guan 2020). 5-HTP 200 mg given with carbidopa and granisetron follows",
    "a one-compartment model with a depot and one transit compartment (ktr = ka) and first-order",
    "elimination (CL/F 20.4 L/h, V/F 102 L). Total serum cortisol is a circadian baseline (a",
    "cosine of 8-h period around a linear daytime decline, driven by the wall-clock hour TCLOCK,",
    "with inter-occasion variability on the baseline level) plus a linear direct effect of the",
    "5-HTP concentration (slope 0.072 cortisol per 5-HTP, both ng/mL). Free serum cortisol is",
    "derived from total cortisol and corticosteroid-binding globulin by the Coolens equation, and",
    "salivary cortisol is a power function of free serum cortisol.",
    sep = " "
  )
  reference <- paste(
    "Guan Z, Jacobs G, van Pelt H, Van Gerven JMA, Burggraaf J, Zhao W.",
    "PK/PD modeling of 5-hydroxytryptophan (5-HTP) challenge test with cortisol measurement in",
    "serum and saliva. Pharmacol Res Perspect. 2020;8(2):e00574. doi:10.1002/prp2.574",
    sep = " "
  )
  vignette <- "Guan_2020_oxitriptan"

  # Dose in mg and V/F in L give mg/L; x 1000 gives the ng/mL of Figure 3.
  # Serum cortisol is in ng/mL (Table 2 'Baseline (ng/mL)', Figure 4) and
  # salivary cortisol in nmol/L (Table 2 saliva sigma, Figure 5).
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL",
    cortisol = "ng/mL",
    cortisol_unbound = "ng/mL",
    Csaliva = "nmol/L"
  )

  compartmentData <- list(
    depot = list(
      analyte = "oxitriptan",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "oxitriptan",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "oxitriptan",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    TCLOCK = list(
      description = "Wall-clock hour of day at each record, in decimal hours.",
      units = "hour",
      type = "continuous",
      no_reference = paste(
        "Clock time sets the phase of a circadian cosine, which is periodic rather than a shift",
        "away from a reference level, so no value of the clock leaves the effect at one."
      ),
      reference_category = NULL,
      notes = paste(
        "The 'Time' of Guan 2020 Equation 8: the day time of each cortisol sample, distinct from",
        "the time after the 5-HTP dose that drives the PK. Supply it on every observation row.",
        "The baseline is not periodic (it carries a linear trend), so a record after midnight must",
        "continue past 24 (01:00 the next day = 25) rather than wrap to 1. The sampling window",
        "was chiefly 11:00 to 20:00 (Discussion), and the trend term is not meant to be",
        "extrapolated into the night: later in the day an individual baseline with a steep",
        "trend can fall below zero, and the free and salivary cortisol outputs are then NaN."
      ),
      source_name = "day time (Equation 8 'Time')"
    ),
    OCC = list(
      description = "Study-day occasion index (1 or 2) of the two-period crossover.",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Each subject attended a placebo day and a 5-HTP day; inter-occasion variability is",
        "carried on the cortisol baseline level (Guan 2020 Table 2 IOV column, Results). The",
        "order of the two occasions is immaterial for simulation."
      ),
      source_name = "occasion (placebo / 5-HTP study day)"
    ),
    TRANSCORTIN = list(
      description = "Serum corticosteroid-binding globulin (CBG) concentration.",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Structural input to the Coolens free-cortisol equation (Guan 2020 Equations 1-2), which",
        "needs CBG in umol/L; converted in model() with the 52 kDa molecular weight from the",
        "register. Cohort mean (SD) 45.94 (5.94) mg/L (Results). Measured in two of the three",
        "studies; only the saliva output depends on it."
      ),
      source_name = "CBG"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 35,
    n_studies = 3,
    age_range = "mean 25.25 years (SD 7.24)",
    weight_range = "mean 78.02 kg (SD 9.49)",
    sex_female_pct = 0,
    disease_state = "Healthy male volunteers",
    dose_range = paste(
      "Single oral 200 mg 5-HTP with carbidopa (100 mg before and 50 mg after the 5-HTP dose)",
      "and granisetron 2 mg, against placebo, in a double-blind crossover"
    ),
    regions = "Netherlands (Centre for Human Drug Research, Leiden)",
    notes = paste(
      "Guan 2020 Methods and Table 1: studies CHDR0204 (n = 13), CHDR0612 (n = 11) and",
      "CHDR0712 (n = 11); 279 5-HTP, 808 serum-cortisol and 256 salivary-cortisol observations.",
      "Height 1.83 (0.056) m; CBG 45.94 (5.94) mg/L. Salivary cortisol was sampled in CHDR0612",
      "and CHDR0712 only. Sampling ran from before the 5-HTP dose to 5-9 h after it."
    )
  )

  paper_specific_parameters <- c("lrsaliva", "lpow_saliva")

  ini({
    # 5-HTP PK (Guan 2020 Table 2, '5-HTP PK model')
    lka <- log(1.89); label("Absorption and transit rate constant ka = ktr (1/h)") # Table 2 ka = 1.89 1/h; Figure 2 'ka = ktr'
    lcl <- log(20.4); label("Apparent clearance CL/F (L/h)") # Table 2 CL/F = 20.40 L/h
    lvc <- log(102); label("Apparent volume of distribution V/F (L)") # Table 2 V/F = 102.00 L

    etalcl ~ 0.16 # Table 2 CL/F omega2 = 0.16
    etalka ~ 0.38 # Table 2 ka omega2 = 0.38

    propSd <- 0.11; label("Proportional residual error, 5-HTP (fraction)") # Table 2 PK sigma = 0.11; Results 'Only proportional residual error'

    # Total serum cortisol: circadian baseline (Equation 8) + linear 5-HTP effect (Equation 9)
    le0 <- log(88.6); label("Cortisol baseline level BSL0 (ng/mL)") # Table 2 Baseline = 88.60 ng/mL
    e0_circ_famp <- -0.23; label("Fractional amplitude of the 8-h cosine on the cortisol baseline (unitless)") # Table 2 Amplitude = -0.23
    lslope_e0_time <- log(4.16); label("Linear daytime decline of the cortisol baseline, Trend (ng/mL/h)") # Table 2 Trend = 4.16 ng/mL.h
    ltacro <- fixed(log(11.5)); label("Reference clock time Tpeak of the cosine and the trend, as hour of day (h)") # Table 2 T peak = 11.50 h (no RSE reported: not estimated)
    lslope <- log(0.072); label("Linear 5-HTP effect slope S0, cortisol per 5-HTP concentration with both in ng/mL (unitless)") # Table 2 S0 = 0.072

    etale0 ~ 0.056 # Table 2 Baseline omega2 = 0.056
    etae0_circ_famp ~ 0.086 # Table 2 Amplitude omega2 = 0.086
    etalslope_e0_time ~ 0.17 # Table 2 Trend omega2 = 0.17
    etaltacro ~ 0.021 # Table 2 T peak omega2 = 0.021
    etalslope ~ 0.31 # Table 2 S0 omega2 = 0.31
    etaiov_le0_1 ~ 0.049 # Table 2 Baseline IOV = 0.049
    etaiov_le0_2 ~ fix(0.049) # same IOV variance on the second occasion

    propSd_cortisol <- 0.069; label("Proportional residual error, total serum cortisol (fraction)") # Table 2 PD sigma = 0.069; Results 'Only proportional residue error'

    # Salivary cortisol (Equation 7, Table 2 'Saliva cortisol model')
    lrsaliva <- log(1.01); label("Saliva power-link scale factor beta, salivary cortisol at a free serum cortisol of 1 ng/mL (nmol/L)") # Table 2 beta = 1.01
    lpow_saliva <- log(1.10); label("Saliva power-link exponent gamma (unitless)") # Table 2 gamma = 1.10

    etalrsaliva ~ 0.081 # Table 2 beta omega2 = 0.081

    propSd_Csaliva <- 0.23; label("Proportional residual error, salivary cortisol (fraction)") # Table 2 saliva sigma = 0.23
  })
  model({
    # Individual 5-HTP PK parameters (Equation 3: exponential IIV)
    ka <- exp(lka + etalka)
    ktr <- ka
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(transit1) <- ka * depot - ktr * transit1
    d/dt(central) <- ktr * transit1 - kel * central

    # mg/L -> ng/mL
    Cc <- 1000 * central / vc

    # Inter-occasion variability on the baseline level (Table 2 IOV column)
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_e0 <- oc1 * etaiov_le0_1 + oc2 * etaiov_le0_2

    e0 <- exp(le0 + etale0 + iov_e0)
    famp <- e0_circ_famp * exp(etae0_circ_famp)
    slope_e0_time <- exp(lslope_e0_time + etalslope_e0_time)
    tacro <- exp(ltacro + etaltacro)
    slope <- exp(lslope + etalslope)

    # Equation 8, n = 8 h. TCLOCK is the wall-clock hour of the record.
    bsl <- (e0 - slope_e0_time * (TCLOCK - tacro)) *
      (1 + famp * cos(2 * pi * (TCLOCK - tacro) / 8))

    # Equation 9: linear approximation of the Emax effect of 5-HTP
    cortisol <- bsl + slope * Cc

    # Equations 1-2 (Coolens): free cortisol U from total cortisol T and CBG G,
    # all in umol/L. Cortisol molar mass 362.46 g/mol; CBG 52 kDa.
    cort_um <- cortisol / 362.46
    cbg_um <- TRANSCORTIN / 52
    z_unbound <- 0.0167 + 0.182 * (cbg_um - cort_um)
    cortisol_unbound <- 362.46 * (sqrt(z_unbound^2 + 0.0122 * cort_um) - z_unbound)

    # Equation 7: salivary cortisol (nmol/L) as a power of free serum cortisol (ng/mL)
    rsaliva <- exp(lrsaliva + etalrsaliva)
    pow_saliva <- exp(lpow_saliva)
    Csaliva <- rsaliva * cortisol_unbound^pow_saliva

    Cc ~ prop(propSd)
    cortisol ~ prop(propSd_cortisol)
    Csaliva ~ prop(propSd_Csaliva)
  })
}
