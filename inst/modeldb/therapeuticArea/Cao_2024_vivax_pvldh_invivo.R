Cao_2024_vivax_pvldh_invivo <- function() {
  description <- paste(
    "Within-host (human). QSP age-structured within-host model of Plasmodium",
    "vivax asexual replication and lactate-dehydrogenase (PvLDH) biomarker",
    "turnover, fitted to parasitemia and whole-blood PvLDH from eight",
    "malaria-naive volunteers experimentally infected with blood-stage P. vivax",
    "(Indian isolate) and treated with chloroquine on day 9-10 (Cao 2024, the",
    "in vivo 'within-host model'). Viable parasites P(a,t) and non-ruptured dead",
    "pRBC Pd(a,t) are indexed by parasite age a over a 48 h asexual life cycle;",
    "age advances at unit velocity (the authors' one-hour age-shift difference",
    "equations are the exact solution of unit-velocity age advection, encoded",
    "here with rxode2 grid()), schizonts rupturing at a = aL seed rho new rings",
    "at a = 0 and release intraerythrocytic PvLDH into plasma. Intraerythrocytic",
    "PvLDH accumulates with parasite age as c(a) = c1 a^2/(a^2 + c2^2); plasma",
    "PvLDH decays first-order (median half-life 21.9 h). Chloroquine kills",
    "parasites with an Emax law kd = kmax C^gamma/(C^gamma + EC50^gamma) driven",
    "by an effect-site concentration C(t) from the Abd Rahman 2020 chloroquine",
    "population-PK model (included here as a fixed forcing function, exactly as",
    "the authors simulated it). Typical (population-mean) values with diagonal",
    "between-subject variability; the published full between-subject correlation",
    "was not recoverable (see the vignette)."
  )
  reference <- paste(
    "Cao P, Kho S, Grigg MJ, Barber BE, Piera KA, William T, Poespoprodjo JR,",
    "Jang IK, Simpson JA, McCaw JM, Anstey NM, McCarthy JS, Britton S.",
    "Characterisation of Plasmodium vivax lactate dehydrogenase dynamics in",
    "P. vivax infections. Commun Biol. 2024;7:355. doi:10.1038/s42003-024-05956-6.",
    "Within-host model Eqs. 12-20 and Table 2; final population-mean parameter",
    "values are posterior medians computed from the authors' deposited posterior",
    "samples (doi:10.26188/23256413.v1, Model_fitting_VIS_data). Chloroquine PK",
    "from Abd Rahman et al., Clin Pharmacol Ther 2020 (plasma-sample estimates),",
    "as coded in the deposit's CQ_PKmodel.m."
  )
  vignette <- "Cao_2024_vivax_pvldh"

  units <- list(
    time = "h",
    dosing = "mg (chloroquine base amount into cq_depot)",
    concentration = paste(
      "parasitemia in parasites/mL blood; pvldh in ng/mL blood;",
      "chloroquine concentrations in mg/L (cq_effect x 1000 = ng/mL)"
    )
  )

  # Age-indexed states expand to parasite_1..parasite_<n_grid> (youngest ring
  # at cell 1, mature schizont at cell n_grid) and deadcell_1..deadcell_<n_grid>.
  # They are the paper's P(a,t) and Pd(a,t), not PK compartments.
  paper_specific_compartment_pattern <- "^(parasite|deadcell)_[0-9]+$"

  # Scalar states: plasma PvLDH pool plus the borrowed chloroquine PK forcing
  # function (parent CQ and desethylchloroquine metabolite, concentrations).
  paper_specific_compartments <- c(
    "plasma_pvldh",
    "cq_depot",
    "cq_central",
    "cq_periph",
    "cq_effect"
  )

  n_grid_default <- 192L
  compartmentData <- c(
    stats::setNames(
      rep(
        list(list(
          analyte = "viable P. vivax-infected red blood cells (parasite number, by parasite age)",
          units = "parasites",
          specimen = "whole blood",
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
          specimen = "whole blood",
          verified = TRUE
        )),
        n_grid_default
      ),
      paste0("deadcell_", seq_len(n_grid_default))
    ),
    list(
      plasma_pvldh = list(analyte = "plasma PvLDH mass", units = "ng", specimen = "plasma", verified = TRUE),
      cq_depot = list(
        analyte = "chloroquine (gut/absorption amount)",
        units = "mg",
        specimen = "administration site",
        verified = TRUE
      ),
      cq_central = list(
        analyte = "chloroquine (central concentration)",
        units = "mg/L",
        specimen = "plasma",
        verified = TRUE
      ),
      cq_periph = list(
        analyte = "chloroquine (peripheral concentration)",
        units = "mg/L",
        specimen = "not applicable",
        verified = TRUE
      ),
      cq_effect = list(
        analyte = "chloroquine (effect-site concentration)",
        units = "mg/L",
        specimen = "not applicable",
        verified = TRUE
      )
    )
  )

  # Chloroquine is dosed into cq_depot (parasites are seeded by the initial
  # condition, not by a dose).
  dosing <- c("cq_depot")

  covariateData <- list(
    WT = list(
      description = "Body weight (used in blood/plasma/extracellular volumes and weight-banded chloroquine dose)",
      units = "kg",
      source_name = "body_weight_kg"
    ),
    HCT = list(
      description = paste(
        "Haematocrit on the day of admission; enters the plasma volume",
        "Vp = 80*WT*(1 - HCT/100). The paper reports the fraction H",
        "(0.34-0.44); stored here as a percentage, consistent with the HCT",
        "covariate register."
      ),
      units = "%",
      source_name = "H"
    )
  )

  # Names specific to this within-host / chloroquine-PK model; none is a
  # canonical nlmixr2lib parameter.
  paper_specific_parameters <- c(
    "lage_mean",
    "lage_sd",
    "lexpansion",
    "lpvldh_max",
    "lpvldh_age50",
    "ldeath",
    "lpvldh_decay",
    "ldeadcell_clear",
    "lkmax",
    "lec50",
    "hill",
    "inoc",
    "n_grid",
    "ka_cq",
    "cl_cq",
    "vc_cq",
    "q_cq",
    "vp_cq",
    "keo_cq",
    "expSd_parasitemia",
    "expSd_pvldh"
  )

  population <- list(
    species = "human",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "malaria-naive healthy adults",
    sex = "male and female (non-pregnant, non-lactating)",
    disease_state = paste(
      "Experimental blood-stage P. vivax infection (volunteer infection study,",
      "VIS): intravenous inoculation on day 0 with approximately 564 viable",
      "P. vivax-infected red blood cells (Indian isolate); chloroquine treatment",
      "(standard 3-day oral course) on day 9 (n = 1) or day 10 (n = 7)."
    ),
    weight_range = "57.2-78.4 kg (the eight volunteers)",
    regions = "Brisbane, Australia (QIMR Berghofer / Q-Pharm)",
    notes = paste(
      "Phase 1b induced blood-stage malaria trial (McCarthy group). Parasitemia",
      "by 18S qPCR; whole-blood PvLDH by Quansys 5-plex ELISA, calibrated to the",
      "in-house ELISA scale used for the ex vivo priors via",
      "log(ELISA) = 0.96*log(Quansys) + 2.04. Haematocrit per volunteer:",
      "0.44, 0.34, 0.34, 0.39, 0.44, 0.42, 0.36, 0.39."
    )
  )

  ini({
    # Estimated population means are posterior medians of the population-mean
    # parameters (thetaPop) from the authors' deposited within-host posterior
    # samples (doi:10.26188/23256413.v1). Between-subject SDs (etas) are the
    # medians of the per-draw between-volunteer SD of log individual parameters
    # (thetaInd); the published hierarchical model used a full 10x10 correlation
    # (Cholesky L) that was not saved in the deposit, so only diagonal variances
    # are carried here (see the vignette 'Assumptions and deviations').
    lage_mean <- log(38.0065)
    label("Mean of initial parasite age distribution mu (h)") # thetaPop median mu = 38.01 h
    lage_sd <- log(9.25492)
    label("SD of initial parasite age distribution sigma (h)") # thetaPop median sigma = 9.255 h
    lexpansion <- log(10.2253)
    label("Schizont-to-ring expansion factor rho (unitless)") # thetaPop median rho = 10.23
    lpvldh_max <- log(0.0147546)
    label("Maximum intraerythrocytic PvLDH c1 (ng)") # thetaPop median c1 = 0.01475 ng
    lpvldh_age50 <- log(38.1986)
    label("Parasite age at half-maximal intraerythrocytic PvLDH c2 (h)") # thetaPop median c2 = 38.20 h
    ldeath <- log(0.00253524)
    label("In vivo parasite death rate delta (1/h)") # thetaPop median delta = 0.002535 /h
    lpvldh_decay <- log(0.0316113)
    label("In vivo plasma PvLDH decay rate lambda (1/h)") # thetaPop median lambda = 0.03161 /h (t1/2 = 21.9 h)
    ldeadcell_clear <- log(0.765633)
    label("Clearance rate of dead pRBC from circulation r (1/h)") # thetaPop median r = 0.7656 /h
    lkmax <- log(0.208845)
    label("Maximum chloroquine parasite killing rate kmax (1/h)") # thetaPop median kmax = 0.2088 /h
    lec50 <- log(14.67)
    label("Chloroquine half-maximal effective concentration EC50 (ng/mL)") # thetaPop median EC50 = 14.67 ng/mL

    # Diagonal between-subject variances (log-scale); see note above.
    etalage_mean ~ 0.0431^2 # 'mu' between-volunteer log-SD 0.0431
    etalage_sd ~ 0.2338^2 # 'sigma' between-volunteer log-SD 0.2338
    etalexpansion ~ 0.1341^2 # 'rho' between-volunteer log-SD 0.1341
    etalpvldh_max ~ 0.1974^2 # 'c1' between-volunteer log-SD 0.1974
    etalpvldh_age50 ~ 0.1041^2 # 'c2' between-volunteer log-SD 0.1041
    etaldeath ~ 0.4007^2 # 'delta' between-volunteer log-SD 0.4007
    etalpvldh_decay ~ 0.2012^2 # 'lambda' between-volunteer log-SD 0.2012
    etaldeadcell_clear ~ 1.1111^2 # 'r' between-volunteer log-SD 1.1111
    etalkmax ~ 0.2712^2 # 'kmax' between-volunteer log-SD 0.2712
    etalec50 ~ 0.3970^2 # 'EC50' between-volunteer log-SD 0.3970

    # Fixed structural constants (Table 2, 'Fixed' rows, and inoculum size).
    hill <- fixed(2.5)
    label("Hill coefficient of the chloroquine dose-response gamma (unitless)") # Table 2, fixed at 2.5
    inoc <- fixed(564)
    label("Inoculated viable pRBC at t = 0 Pc0 (parasites)") # Methods, fixed at 564
    n_grid <- fixed(192)
    label("Number of age-grid cells over the life cycle (unitless)") # raise for a sharper synchronous pulse

    # Chloroquine population-PK (Abd Rahman 2020, plasma estimates), fixed; used
    # exactly as the authors simulated the effect-site forcing function. Central
    # and peripheral states are concentrations (mg/L); cq_depot is an amount (mg).
    # The desethylchloroquine metabolite in the authors' CQ_PKmodel.m is a
    # downstream sink that does not feed cq_central or the effect site, so it is
    # omitted here; the effect-site forcing function C(t) is unchanged.
    ka_cq <- fixed(0.943)
    label("Chloroquine absorption rate ka (1/h)") # Abd Rahman 2020 plasma estimate
    cl_cq <- fixed(54.6)
    label("Chloroquine clearance CL (L/h)") # Abd Rahman 2020 plasma estimate
    vc_cq <- fixed(2930)
    label("Chloroquine central volume Vc (L)") # Abd Rahman 2020 plasma estimate
    q_cq <- fixed(47.2)
    label("Chloroquine intercompartmental clearance Q (L/h)") # Abd Rahman 2020 plasma estimate
    vp_cq <- fixed(4700)
    label("Chloroquine peripheral volume Vp (L)") # Abd Rahman 2020 plasma estimate
    keo_cq <- fixed(0.0212)
    label("Chloroquine effect-site equilibration rate keo (1/h)") # Abd Rahman 2020 plasma estimate

    # Residual error: log(obs) ~ N(log(pred), sd) (M3-censored in the fit).
    expSd_parasitemia <- 1.3975
    label("Log-scale residual SD of parasitemia (unitless)") # epsilon_Pc posterior median
    expSd_pvldh <- 0.8345
    label("Log-scale residual SD of whole-blood PvLDH (unitless)") # epsilon_L posterior median
  })

  model({
    # Blood/plasma/extracellular volumes (mL), Eqs. 16-17 and Pc definition.
    Vb <- 80 * WT
    Ve <- 200 * WT
    Vp <- 80 * WT * (1 - HCT / 100)

    # Individual parameters (log-normal between-subject variability).
    age_mean <- exp(lage_mean + etalage_mean)
    age_sd <- exp(lage_sd + etalage_sd)
    expansion <- exp(lexpansion + etalexpansion)
    pvldh_max <- exp(lpvldh_max + etalpvldh_max)
    pvldh_age50 <- exp(lpvldh_age50 + etalpvldh_age50)
    death <- exp(ldeath + etaldeath)
    pvldh_decay <- exp(lpvldh_decay + etalpvldh_decay)
    deadcell_clear <- exp(ldeadcell_clear + etaldeadcell_clear)
    kmax <- exp(lkmax + etalkmax)
    ec50 <- exp(lec50 + etalec50)

    # Chloroquine PK (Abd Rahman 2020), the effect-site forcing function.
    d/dt(cq_depot) <- -ka_cq * cq_depot
    d/dt(cq_central) <- (ka_cq * cq_depot + q_cq * cq_periph - (q_cq + cl_cq) * cq_central) / vc_cq
    d/dt(cq_periph) <- (q_cq * cq_central - q_cq * cq_periph) / vp_cq
    d/dt(cq_effect) <- keo_cq * cq_central - keo_cq * cq_effect

    # Effect-site concentration in ng/mL (1 mg/L = 1000 ng/mL) and the Emax
    # killing rate kd (Eq. 13). kd(t) replaces the paper's hour-averaged kd-bar;
    # the continuous instantaneous rate is its exact continuous-time counterpart.
    cq_eff_ngml <- cq_effect * 1000
    kd <- kmax * cq_eff_ngml^hill / (ec50^hill + cq_eff_ngml^hill)

    # Age-structured parasite dynamics on [0, aL]. da() is unit-velocity age
    # advection; the mature-schizont rupture flux at a = aL seeds expansion*flux
    # new rings into the first age cell (zero-inflow boundary + a cell-1 source,
    # the finite-volume form of the renewal boundary P(1,t) = rho P(aL,t-1)...).
    # aL = 48 h is the fixed in vivo life-cycle length (Table 2); it is a literal
    # here because grid point values require numeric grid boundaries.
    hcell <- 48 / n_grid
    grid(a, from = 0, to = 48, n = n_grid)
    cc[a] <- pvldh_max * a^2 / (a^2 + pvldh_age50^2)
    cc_aL <- pvldh_max * 48^2 / (48^2 + pvldh_age50^2)
    parasite[a](0) <- inoc * dnorm(a, age_mean, age_sd) /
      (pnorm(48, age_mean, age_sd) - pnorm(0, age_mean, age_sd))
    deadcell[a](0) <- 0
    plasma_pvldh(0) <- 0
    d/dt(parasite[a]) <- -da(parasite) - (death + kd) * parasite[a] +
      (a < hcell) * expansion * parasite[a = 48] / hcell
    value(parasite, a = 0) <- 0
    d/dt(deadcell[a]) <- -deadcell_clear * deadcell[a] + (death + kd) * parasite[a]
    # Plasma PvLDH (Eq. 15): first-order decay plus release from rupturing
    # schizonts (the age-aL outflow flux carries c(aL) per parasite, scaled by
    # the plasma/extracellular volume ratio). Dead cells do not contribute.
    d/dt(plasma_pvldh) <- -pvldh_decay * plasma_pvldh + cc_aL * parasite[a = 48] * Vp / Ve

    # Observations (Eqs. 19-20): parasites per mL and whole-blood PvLDH (ng/mL),
    # the latter including intracellular PvLDH in viable and dead pRBC.
    parasitemia <- integrate(parasite, a) / Vb
    pvldh <- (plasma_pvldh + integrate(cc * parasite, a) + integrate(cc * deadcell, a)) / Vb
    parasitemia ~ lnorm(expSd_parasitemia)
    pvldh ~ lnorm(expSd_pvldh)
  })
}
