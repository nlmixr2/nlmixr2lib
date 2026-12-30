Cao_2024_vivax_pvldh_exvivo <- function() {
  description <- paste(
    "Ex vivo (P. vivax clinical isolates, Indonesian; short-term culture). QSP",
    "age-structured model of parasite maturation and lactate-dehydrogenase",
    "(PvLDH) release in a closed ex vivo culture, fitted to parasite counts and",
    "in-house-ELISA PvLDH in culture media and red-cell pellet from two 54 h",
    "cultures (Cao 2024, the 'ex vivo model'). Unlike the within-host model",
    "there is no reinvasion/replication (no reticulocytes in culture): viable",
    "parasites P'(a,t) simply age at unit velocity over a prolonged 72 h ex vivo",
    "life cycle and rupture out at a = aL'. Dead non-ruptured pRBC Pd'(a,t) decay",
    "and rupture (rate r'), releasing intraerythrocytic PvLDH into the media;",
    "mature schizonts also release PvLDH on rupture. Intraerythrocytic PvLDH",
    "accumulates with parasite age as c'(a) = c1' a^2/(a^2 + c2'^2); media PvLDH",
    "decays first-order (ex vivo half-life about 65 h). Encoded with rxode2",
    "grid() age advection (the exact solution of the authors' one-hour age-shift",
    "difference equations). Typical (population-mean) values; no between-isolate",
    "variability is carried because only two isolates were cultured."
  )
  reference <- paste(
    "Cao P, Kho S, Grigg MJ, Barber BE, Piera KA, William T, Poespoprodjo JR,",
    "Jang IK, Simpson JA, McCaw JM, Anstey NM, McCarthy JS, Britton S.",
    "Characterisation of Plasmodium vivax lactate dehydrogenase dynamics in",
    "P. vivax infections. Commun Biol. 2024;7:355. doi:10.1038/s42003-024-05956-6.",
    "Ex vivo model Eqs. 2-11 and Table 1; final population-mean parameter values",
    "are posterior medians computed from the authors' deposited posterior samples",
    "(doi:10.26188/23256413.v1, Model_fitting_ex_vivo_data)."
  )
  vignette <- "Cao_2024_vivax_pvldh"

  units <- list(
    time = "h",
    dosing = "(none; parasites are seeded by the initial age distribution)",
    concentration = "parasite_count in parasites/culture; media_pvldh and pellet_pvldh in ng"
  )

  # Age-indexed states expand to parasite_1..parasite_<n_grid> and
  # deadcell_1..deadcell_<n_grid> (the paper's P'(a,t) and Pd'(a,t)).
  paper_specific_compartment_pattern <- "^(parasite|deadcell)_[0-9]+$"
  paper_specific_compartments <- c("media")

  n_grid_default <- 192L
  compartmentData <- c(
    stats::setNames(
      rep(
        list(list(
          analyte = "viable P. vivax-infected red blood cells (parasite number, by parasite age)",
          units = "parasites",
          specimen = "culture medium",
          verified = TRUE
        )),
        n_grid_default
      ),
      paste0("parasite_", seq_len(n_grid_default))
    ),
    stats::setNames(
      rep(
        list(list(
          analyte = "non-ruptured dead pRBC (by parasite age at death)",
          units = "parasites",
          specimen = "culture medium",
          verified = TRUE
        )),
        n_grid_default
      ),
      paste0("deadcell_", seq_len(n_grid_default))
    ),
    list(
      media = list(analyte = "PvLDH mass in culture media", units = "ng", specimen = "culture medium", verified = TRUE)
    )
  )

  covariateData <- list()

  paper_specific_parameters <- c(
    "age_mean",
    "age_sd",
    "preceding_frac",
    "pvldh_max",
    "pvldh_age50",
    "death",
    "deadcell_rupture",
    "pvldh_decay",
    "media0",
    "inoc",
    "n_grid",
    "expSd_parasite_count",
    "expSd_media_pvldh",
    "expSd_pellet_pvldh"
  )

  population <- list(
    species = "ex vivo (P. vivax clinical isolates, Indonesian)",
    n_subjects = 2L,
    n_studies = 1L,
    disease_state = paste(
      "Fresh P. vivax field isolates (Timika, Papua, Indonesia) from two patients",
      "with mono-infection and optimal cultures (starting parasitemia > 1%,",
      "> 90% young rings), cultured at 10% haematocrit over 54 h; parasite counts",
      "by microscopy and PvLDH in media and red-cell pellet by in-house ELISA."
    ),
    regions = "Timika, Papua, Indonesia",
    notes = paste(
      "Two isolates, initial parasite counts 7.084e6 (VLT02) and 8.372e6 (VLT03)",
      "per culture. The ex vivo asexual life cycle was fixed to 72 h (about 1.5x",
      "the 48 h in vivo cycle), reflecting the prolonged maturation seen in",
      "culture; the authors emphasise this is a modelling choice, not a measured",
      "P. vivax life-cycle length. Media PvLDH below the 1.755 ng limit of",
      "quantification was M3-censored in the fit."
    )
  )

  ini({
    # Estimated population means are posterior medians of the population-mean
    # parameters (thetaPop) from the authors' deposited ex vivo posterior
    # samples (doi:10.26188/23256413.v1). No between-isolate variability is
    # carried: only two isolates were cultured (see the vignette).
    age_mean <- 7.44621
    label("Mean of initial parasite age distribution mu' (h)") # thetaPop median
    age_sd <- 11.2815
    label("SD of initial parasite age distribution sigma' (h)") # thetaPop median
    preceding_frac <- 0.0927248
    label("Preceding-cycle fraction q, reciprocal of the multiplication factor (unitless)") # thetaPop median q
    pvldh_max <- 0.000709577
    label("Maximum intraerythrocytic PvLDH c1' (ng)") # thetaPop median c1'
    pvldh_age50 <- 44.2772
    label("Parasite age at half-maximal intraerythrocytic PvLDH c2' (h)") # thetaPop median c2'
    death <- 0.0149680
    label("Ex vivo parasite death rate delta' (1/h)") # thetaPop median delta'
    deadcell_rupture <- 0.0096430
    label("Ex vivo rupture rate of dead parasites r' (1/h)") # thetaPop median r'
    pvldh_decay <- 0.0105983
    label("Ex vivo media PvLDH decay rate lambda' (1/h)") # thetaPop median lambda' (t1/2 ~ 65 h)
    media0 <- 1.10617
    label("Initial PvLDH level in culture media Lm0 (ng)") # thetaPop median Lm0

    # Fixed structural constants (Table 1 and the experimental initial count).
    inoc <- fixed(7084000)
    label("Initial parasite count in culture Pc0' (parasites)") # VLT02 t = 0; VLT03 was 8.372e6
    n_grid <- fixed(192)
    label("Number of age-grid cells over the life cycle (unitless)") # raise for a sharper synchronous pulse

    # Residual error: log(obs) ~ N(log(pred), sd) (M3-censored media in the fit).
    # The fit used one shared PvLDH SD (epsilon_L) for media and pellet; it is
    # carried here as two equal endpoint SDs (nlmixr2 needs one per endpoint).
    expSd_parasite_count <- 0.2321
    label("Log-scale residual SD of parasite count (unitless)") # epsilon_Pc posterior median
    expSd_media_pvldh <- 0.2221
    label("Log-scale residual SD of media PvLDH (unitless)") # epsilon_L posterior median (shared)
    expSd_pellet_pvldh <- 0.2221
    label("Log-scale residual SD of pellet PvLDH (unitless)") # epsilon_L posterior median (shared)
  })

  model({
    # aL' = 72 h is the fixed ex vivo life-cycle length (Table 1); it is a
    # literal because grid point values require numeric grid boundaries.
    hcell <- 72 / n_grid
    grid(a, from = 0, to = 72, n = n_grid)
    cc[a] <- pvldh_max * a^2 / (a^2 + pvldh_age50^2)
    cc_aL <- pvldh_max * 72^2 / (72^2 + pvldh_age50^2)

    # Initial age distribution (Eq. 3): current-cycle N(mu', sigma') plus the
    # preceding cycle N(mu' + aL', sigma') scaled by q, normalised to inoc.
    parasite[a](0) <- inoc *
      (dnorm(a, age_mean, age_sd) + preceding_frac * dnorm(a, age_mean + 72, age_sd)) /
      ((pnorm(72, age_mean, age_sd) - pnorm(0, age_mean, age_sd)) +
        preceding_frac * (pnorm(72, age_mean + 72, age_sd) - pnorm(0, age_mean + 72, age_sd)))
    deadcell[a](0) <- 0
    media(0) <- media0

    # Age advection with death but no reinvasion (zero-inflow boundary: no new
    # rings are produced in culture). Dead cells accumulate from dying viable
    # parasites and rupture at rate r'.
    d/dt(parasite[a]) <- -da(parasite) - death * parasite[a]
    value(parasite, a = 0) <- 0
    d/dt(deadcell[a]) <- -deadcell_rupture * deadcell[a] + death * parasite[a]
    # Media PvLDH (Eq. 5): decay, release from ruptured dead cells (rate r'),
    # and release from rupturing schizonts (age-aL' outflow flux).
    d/dt(media) <- -pvldh_decay * media +
      deadcell_rupture * integrate(cc * deadcell, a) +
      cc_aL * parasite[a = 72]

    # Observations (Eqs. 7-8): total parasite count, media PvLDH (ng) and pellet
    # (intracellular) PvLDH in viable and dead pRBC (ng).
    parasite_count <- integrate(parasite, a)
    media_pvldh <- media
    pellet_pvldh <- integrate(cc * parasite, a) + integrate(cc * deadcell, a)
    parasite_count ~ lnorm(expSd_parasite_count)
    media_pvldh ~ lnorm(expSd_media_pvldh)
    pellet_pvldh ~ lnorm(expSd_pellet_pvldh)
  })
}
