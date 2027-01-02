Guo_2021_hiv_activation_latent <- function() {
  description <- paste(
    "QSP (within-host HIV viral dynamics). Models (13) and (14) of Guo et al.",
    "(2021): the activation-status-structured HIV model with infected cells of",
    "status x < 1/2 treated as latent (no virus production, no cell-to-cell",
    "transmission) and x > 1/2 as productive. Latent cells can be activated",
    "by their antigen at rate kact, moving from status x to x + 1/2, and",
    "proliferate homeostatically with logistic rate p I (1 - I / Imax)",
    "(Eq. 14; p = 0 recovers model (13)). Uninfected CD4+ T cells ('target'),",
    "free virus ('virus') and 20 status bins ('infected1' ... 'infected20';",
    "bins 1-10 latent, 11-20 productive) are solved by the method of lines.",
    "Cell-free infection is blocked by ART with efficacy xi; cell-to-cell",
    "transmission is blocked with efficacy exp(-a y), declining with the",
    "activation status y of the transmitting cell. Theoretical model: every",
    "value is fixed from the literature or chosen by the authors as an",
    "example; no data were fitted. Defaults are the Figure 3 setting (a = 0.2,",
    "p = 1/day, Imax = 64 cells/mL) with no antigenic activation (kact = 0).",
    "Deterministic, no IIV or residual error.",
    sep = " "
  )
  reference <- paste(
    "Guo T, Qiu Z, Shen M, Rong L. (2021). Dynamics of a new HIV model with",
    "the activation status of infected cells. J Math Biol 82(6):51.",
    "doi:10.1007/s00285-021-01604-3.",
    sep = " "
  )
  vignette <- "Guo_2021_hiv_activation"

  paper_specific_compartments <- paste0("infected", 1:20)

  paper_specific_parameters <- c(
    "lk_cellfree",
    "lkcell",
    "scale_density_infected",
    "scale_kernel_switch",
    "a_eps",
    "llatmax",
    "loc_density_infected"
  )

  units <- list(
    time = "day",
    dosing = "none (deterministic disease model; antiretroviral therapy enters as the fixed efficacies eps_free and eps(y))",
    concentration = "virus copies/mL; target and infected cells cells/mL"
  )

  compartmentData <- list(
    target = list(analyte = "uninfected CD4+ T cells", units = "cells/mL", specimen = "blood cell", verified = TRUE),
    infected1 = list(
      analyte = "infected CD4+ T cells, activation status 0-0.05",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected2 = list(
      analyte = "infected CD4+ T cells, activation status 0.05-0.1",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected3 = list(
      analyte = "infected CD4+ T cells, activation status 0.1-0.15",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected4 = list(
      analyte = "infected CD4+ T cells, activation status 0.15-0.2",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected5 = list(
      analyte = "infected CD4+ T cells, activation status 0.2-0.25",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected6 = list(
      analyte = "infected CD4+ T cells, activation status 0.25-0.3",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected7 = list(
      analyte = "infected CD4+ T cells, activation status 0.3-0.35",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected8 = list(
      analyte = "infected CD4+ T cells, activation status 0.35-0.4",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected9 = list(
      analyte = "infected CD4+ T cells, activation status 0.4-0.45",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected10 = list(
      analyte = "infected CD4+ T cells, activation status 0.45-0.5",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected11 = list(
      analyte = "infected CD4+ T cells, activation status 0.5-0.55",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected12 = list(
      analyte = "infected CD4+ T cells, activation status 0.55-0.6",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected13 = list(
      analyte = "infected CD4+ T cells, activation status 0.6-0.65",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected14 = list(
      analyte = "infected CD4+ T cells, activation status 0.65-0.7",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected15 = list(
      analyte = "infected CD4+ T cells, activation status 0.7-0.75",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected16 = list(
      analyte = "infected CD4+ T cells, activation status 0.75-0.8",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected17 = list(
      analyte = "infected CD4+ T cells, activation status 0.8-0.85",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected18 = list(
      analyte = "infected CD4+ T cells, activation status 0.85-0.9",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected19 = list(
      analyte = "infected CD4+ T cells, activation status 0.9-0.95",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected20 = list(
      analyte = "infected CD4+ T cells, activation status 0.95-1",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    virus = list(analyte = "free HIV virions", units = "copies/mL", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human (theoretical model; no subjects)",
    n_subjects = NA_integer_,
    disease_state = "HIV-1 infection under suppressive antiretroviral therapy (theoretical; parameter values taken from the HIV viral-dynamics literature)",
    dose_range = "No dosing; antiretroviral therapy is represented by constant drug efficacies.",
    notes = paste(
      "A mathematical-biology paper. It fits no dataset: lambda, c, d, k1, k2,",
      "the activation rate r and the proliferation parameters p and Imax are",
      "literature values (Table 1, Sections 5.3-5.4) and the status functions",
      "beta(x), gamma(y, x), alpha(x), eta(y) and eps(y) are the example forms",
      "chosen in Section 5.1. The paper simulates an antigen-activation episode",
      "(r = 0.3/day for days 50-55 in model (13), Figure 2; r = 0.2/day for days",
      "50-53 in model (14), Figure 3) starting from the infected equilibrium."
    )
  )

  ini({
    lkprod_target <- fixed(log(1e4)); label("Generation rate of uninfected CD4+ T cells lambda (cells/mL/day)") # Table 1 and Section 5.1: lambda = 10^6 x 0.01 = 10^4 ml-1 day-1
    lkdeath <- fixed(log(0.01)); label("Death rate of uninfected CD4+ T cells c (1/day)") # Table 1: c = 0.01 day-1 (Perelson et al. 1993)
    lkel_virus <- fixed(log(23)); label("Viral clearance rate d (1/day)") # Table 1: d = 23 day-1 (Rong and Perelson 2009b)
    lk_cellfree <- fixed(log(2.4e-8)); label("Infection rate by cell-free virus k2 (mL/copies/day)") # Table 1: k2 = 2.4 x 10^-8 ml/day (Rong and Perelson 2009b)
    lkcell <- fixed(log(2e-6)); label("Rate of cell-to-cell viral transmission k1 (mL/cells/day)") # Table 1: k1 = 2 x 10^-6 ml/day (Wang et al. 2017b)
    lprod_virus <- fixed(log(2000)); label("Viral production rate of a fully productive infected cell eta(1) (copies/cell/day)") # Section 5.1: eta(y) = 200 x (11^y - 1), eta(1) = 2000 virus/cell
    kdeath_infected_latent <- fixed(0.001); label("Death rate of completely latent infected cells alpha(0) (1/day)") # Section 5.1: alpha(0) = 0.001 day-1, alpha(x) = 1.001 - 0.001^x
    loc_density_infected <- fixed(0.8); label("Location of the status density of newly infected cells beta(x) (unitless)") # Section 5.1, Eq. 11: beta1 = 0.8
    scale_density_infected <- fixed(0.2); label("Scale of the status density of newly infected cells beta(x) (unitless)") # Section 5.1, Eq. 11: r1 = 0.2
    scale_kernel_switch <- fixed(0.1); label("Scale of the status-switch kernel gamma(y, x) (unitless)") # Section 5.1, Eq. 12 and Table 1: r2 = 0.1
    efficacy_cellfree <- fixed(1); label("Overall drug efficacy blocking cell-free virus infection xi (fraction)") # Section 5.3: 'we assume xi = 1 in the simulation'
    a_eps <- fixed(0.2); label("Decay constant of the cell-to-cell efficacy eps(y) = exp(-a y) (unitless)") # Section 5.4 and Figure 3: a = 0.2 (a = 0.1 also shown); Figure 2 uses a = 1.05687 and 1.05686 with p = 0
    kgrow_latent <- fixed(1); label("Maximum homeostatic proliferation rate of latent cells p (1/day)") # Section 5.4, Eq. 14: p = 1 day-1 (Rong and Perelson 2009c); 0 gives model (13)
    llatmax <- fixed(log(64)); label("Carrying capacity of the latent-cell density Imax (cells/mL)") # Section 5.4, Eq. 14: Imax = 64 cells/ml (Rong and Perelson 2009c)
    kact <- fixed(0); label("Antigen-driven activation rate of latent cells r (1/day)") # Section 5.3: r = 0 outside activation; 0.3 day-1 during it (Figure 2), 0.2 day-1 (Figure 3)
  })

  model({
    lambda <- exp(lkprod_target)
    kdeath <- exp(lkdeath)
    kel_virus <- exp(lkel_virus)
    kcell <- exp(lkcell)
    k_cellfree <- exp(lk_cellfree)
    prod_virus <- exp(lprod_virus)
    latmax <- exp(llatmax)

    # Activation-status grid: N = 20 equal bins on x in [0, 1], midpoints
    # x_i = (i - 0.5) / 20, bin width h = 0.05. State infected<i> is the
    # cell concentration in bin i, i.e. the integral of I(t, x) over the bin
    # (cells/mL), so every integral of model (1) becomes a sum over bins.
    h <- 0.05

    # Switch kernel gamma(y, x) = exp(-(y - x)^2 / (2 r2^2)) / (sqrt(2 pi) r2)
    # (Eq. 12) depends only on |y - x| = k h. g<k> is the bin-to-bin switch
    # rate (1/day) between bins k apart (kernel value times the bin width).
    g1 <- h * exp(-(1 * h)^2 / (2 * scale_kernel_switch^2)) / (sqrt(2 * pi) * scale_kernel_switch)
    g2 <- h * exp(-(2 * h)^2 / (2 * scale_kernel_switch^2)) / (sqrt(2 * pi) * scale_kernel_switch)
    g3 <- h * exp(-(3 * h)^2 / (2 * scale_kernel_switch^2)) / (sqrt(2 * pi) * scale_kernel_switch)
    g4 <- h * exp(-(4 * h)^2 / (2 * scale_kernel_switch^2)) / (sqrt(2 * pi) * scale_kernel_switch)
    g5 <- h * exp(-(5 * h)^2 / (2 * scale_kernel_switch^2)) / (sqrt(2 * pi) * scale_kernel_switch)
    g6 <- h * exp(-(6 * h)^2 / (2 * scale_kernel_switch^2)) / (sqrt(2 * pi) * scale_kernel_switch)
    g7 <- h * exp(-(7 * h)^2 / (2 * scale_kernel_switch^2)) / (sqrt(2 * pi) * scale_kernel_switch)
    g8 <- h * exp(-(8 * h)^2 / (2 * scale_kernel_switch^2)) / (sqrt(2 * pi) * scale_kernel_switch)
    g9 <- h * exp(-(9 * h)^2 / (2 * scale_kernel_switch^2)) / (sqrt(2 * pi) * scale_kernel_switch)
    g10 <- h * exp(-(10 * h)^2 / (2 * scale_kernel_switch^2)) / (sqrt(2 * pi) * scale_kernel_switch)
    g11 <- h * exp(-(11 * h)^2 / (2 * scale_kernel_switch^2)) / (sqrt(2 * pi) * scale_kernel_switch)
    g12 <- h * exp(-(12 * h)^2 / (2 * scale_kernel_switch^2)) / (sqrt(2 * pi) * scale_kernel_switch)
    g13 <- h * exp(-(13 * h)^2 / (2 * scale_kernel_switch^2)) / (sqrt(2 * pi) * scale_kernel_switch)
    g14 <- h * exp(-(14 * h)^2 / (2 * scale_kernel_switch^2)) / (sqrt(2 * pi) * scale_kernel_switch)
    g15 <- h * exp(-(15 * h)^2 / (2 * scale_kernel_switch^2)) / (sqrt(2 * pi) * scale_kernel_switch)
    g16 <- h * exp(-(16 * h)^2 / (2 * scale_kernel_switch^2)) / (sqrt(2 * pi) * scale_kernel_switch)
    g17 <- h * exp(-(17 * h)^2 / (2 * scale_kernel_switch^2)) / (sqrt(2 * pi) * scale_kernel_switch)
    g18 <- h * exp(-(18 * h)^2 / (2 * scale_kernel_switch^2)) / (sqrt(2 * pi) * scale_kernel_switch)
    g19 <- h * exp(-(19 * h)^2 / (2 * scale_kernel_switch^2)) / (sqrt(2 * pi) * scale_kernel_switch)

    # beta(x) = B(x) / int_0^1 B(x) dx with B the normal density of location
    # beta1 and scale r1 (Eq. 11). bw<i> = beta(x_i) * h is the fraction of new
    # infections born into bin i; the discrete normalisation makes them sum to 1
    # exactly, so no infection is lost to the quadrature.
    bn1 <- exp(-(0.025 - loc_density_infected)^2 / (2 * scale_density_infected^2))
    bn2 <- exp(-(0.075 - loc_density_infected)^2 / (2 * scale_density_infected^2))
    bn3 <- exp(-(0.125 - loc_density_infected)^2 / (2 * scale_density_infected^2))
    bn4 <- exp(-(0.175 - loc_density_infected)^2 / (2 * scale_density_infected^2))
    bn5 <- exp(-(0.225 - loc_density_infected)^2 / (2 * scale_density_infected^2))
    bn6 <- exp(-(0.275 - loc_density_infected)^2 / (2 * scale_density_infected^2))
    bn7 <- exp(-(0.325 - loc_density_infected)^2 / (2 * scale_density_infected^2))
    bn8 <- exp(-(0.375 - loc_density_infected)^2 / (2 * scale_density_infected^2))
    bn9 <- exp(-(0.425 - loc_density_infected)^2 / (2 * scale_density_infected^2))
    bn10 <- exp(-(0.475 - loc_density_infected)^2 / (2 * scale_density_infected^2))
    bn11 <- exp(-(0.525 - loc_density_infected)^2 / (2 * scale_density_infected^2))
    bn12 <- exp(-(0.575 - loc_density_infected)^2 / (2 * scale_density_infected^2))
    bn13 <- exp(-(0.625 - loc_density_infected)^2 / (2 * scale_density_infected^2))
    bn14 <- exp(-(0.675 - loc_density_infected)^2 / (2 * scale_density_infected^2))
    bn15 <- exp(-(0.725 - loc_density_infected)^2 / (2 * scale_density_infected^2))
    bn16 <- exp(-(0.775 - loc_density_infected)^2 / (2 * scale_density_infected^2))
    bn17 <- exp(-(0.825 - loc_density_infected)^2 / (2 * scale_density_infected^2))
    bn18 <- exp(-(0.875 - loc_density_infected)^2 / (2 * scale_density_infected^2))
    bn19 <- exp(-(0.925 - loc_density_infected)^2 / (2 * scale_density_infected^2))
    bn20 <- exp(-(0.975 - loc_density_infected)^2 / (2 * scale_density_infected^2))
    bnsum <- bn1 + bn2 + bn3 + bn4 + bn5 + bn6 + bn7 + bn8 + bn9 + bn10 + bn11 + bn12 +
      bn13 + bn14 + bn15 + bn16 + bn17 + bn18 + bn19 + bn20
    bw1 <- bn1 / bnsum
    bw2 <- bn2 / bnsum
    bw3 <- bn3 / bnsum
    bw4 <- bn4 / bnsum
    bw5 <- bn5 / bnsum
    bw6 <- bn6 / bnsum
    bw7 <- bn7 / bnsum
    bw8 <- bn8 / bnsum
    bw9 <- bn9 / bnsum
    bw10 <- bn10 / bnsum
    bw11 <- bn11 / bnsum
    bw12 <- bn12 / bnsum
    bw13 <- bn13 / bnsum
    bw14 <- bn14 / bnsum
    bw15 <- bn15 / bnsum
    bw16 <- bn16 / bnsum
    bw17 <- bn17 / bnsum
    bw18 <- bn18 / bnsum
    bw19 <- bn19 / bnsum
    bw20 <- bn20 / bnsum

    # Death rate alpha(x) = 1.001 - 0.001^x (Section 5.1), written as
    # (1 + alpha_lat) - alpha_lat^x so that alpha(0) = alpha_lat and alpha(1) = 1.
    alpha1 <- (1 + kdeath_infected_latent) - kdeath_infected_latent^0.025
    alpha2 <- (1 + kdeath_infected_latent) - kdeath_infected_latent^0.075
    alpha3 <- (1 + kdeath_infected_latent) - kdeath_infected_latent^0.125
    alpha4 <- (1 + kdeath_infected_latent) - kdeath_infected_latent^0.175
    alpha5 <- (1 + kdeath_infected_latent) - kdeath_infected_latent^0.225
    alpha6 <- (1 + kdeath_infected_latent) - kdeath_infected_latent^0.275
    alpha7 <- (1 + kdeath_infected_latent) - kdeath_infected_latent^0.325
    alpha8 <- (1 + kdeath_infected_latent) - kdeath_infected_latent^0.375
    alpha9 <- (1 + kdeath_infected_latent) - kdeath_infected_latent^0.425
    alpha10 <- (1 + kdeath_infected_latent) - kdeath_infected_latent^0.475
    alpha11 <- (1 + kdeath_infected_latent) - kdeath_infected_latent^0.525
    alpha12 <- (1 + kdeath_infected_latent) - kdeath_infected_latent^0.575
    alpha13 <- (1 + kdeath_infected_latent) - kdeath_infected_latent^0.625
    alpha14 <- (1 + kdeath_infected_latent) - kdeath_infected_latent^0.675
    alpha15 <- (1 + kdeath_infected_latent) - kdeath_infected_latent^0.725
    alpha16 <- (1 + kdeath_infected_latent) - kdeath_infected_latent^0.775
    alpha17 <- (1 + kdeath_infected_latent) - kdeath_infected_latent^0.825
    alpha18 <- (1 + kdeath_infected_latent) - kdeath_infected_latent^0.875
    alpha19 <- (1 + kdeath_infected_latent) - kdeath_infected_latent^0.925
    alpha20 <- (1 + kdeath_infected_latent) - kdeath_infected_latent^0.975

    # Viral production eta(y) = 200 (11^y - 1) virions/cell/day (Section 5.1),
    # written as pvir / 10 * (11^y - 1) so that eta(0) = 0 and eta(1) = pvir.
    prod1 <- prod_virus / 10 * (11^0.025 - 1)
    prod2 <- prod_virus / 10 * (11^0.075 - 1)
    prod3 <- prod_virus / 10 * (11^0.125 - 1)
    prod4 <- prod_virus / 10 * (11^0.175 - 1)
    prod5 <- prod_virus / 10 * (11^0.225 - 1)
    prod6 <- prod_virus / 10 * (11^0.275 - 1)
    prod7 <- prod_virus / 10 * (11^0.325 - 1)
    prod8 <- prod_virus / 10 * (11^0.375 - 1)
    prod9 <- prod_virus / 10 * (11^0.425 - 1)
    prod10 <- prod_virus / 10 * (11^0.475 - 1)
    prod11 <- prod_virus / 10 * (11^0.525 - 1)
    prod12 <- prod_virus / 10 * (11^0.575 - 1)
    prod13 <- prod_virus / 10 * (11^0.625 - 1)
    prod14 <- prod_virus / 10 * (11^0.675 - 1)
    prod15 <- prod_virus / 10 * (11^0.725 - 1)
    prod16 <- prod_virus / 10 * (11^0.775 - 1)
    prod17 <- prod_virus / 10 * (11^0.825 - 1)
    prod18 <- prod_virus / 10 * (11^0.875 - 1)
    prod19 <- prod_virus / 10 * (11^0.925 - 1)
    prod20 <- prod_virus / 10 * (11^0.975 - 1)

    # Efficacy of ART against cell-to-cell transmission, eps(y) = exp(-a y)
    # (Section 5.3). Only productive bins (x > 1/2) transmit, so only those
    # efficacies are needed.
    eps11 <- exp(-a_eps * 0.525)
    eps12 <- exp(-a_eps * 0.575)
    eps13 <- exp(-a_eps * 0.625)
    eps14 <- exp(-a_eps * 0.675)
    eps15 <- exp(-a_eps * 0.725)
    eps16 <- exp(-a_eps * 0.775)
    eps17 <- exp(-a_eps * 0.825)
    eps18 <- exp(-a_eps * 0.875)
    eps19 <- exp(-a_eps * 0.925)
    eps20 <- exp(-a_eps * 0.975)

    # Infection pressure per target cell (1/day). Latent cells (x < 1/2) neither
    # produce virus nor transfer it, so the transmission integral runs over
    # [1/2, 1] only (model (13)).
    cellrate <- kcell * ((1 - eps11) * infected11 + (1 - eps12) * infected12 +
      (1 - eps13) * infected13 + (1 - eps14) * infected14 + (1 - eps15) * infected15 +
      (1 - eps16) * infected16 + (1 - eps17) * infected17 + (1 - eps18) * infected18 +
      (1 - eps19) * infected19 + (1 - eps20) * infected20)
    infrate <- cellrate + (1 - efficacy_cellfree) * k_cellfree * virus

    target(0) <- lambda / kdeath
    d/dt(target) <- lambda - kdeath * target - infrate * target

    # Latent bins (x < 1/2): new infections, status switching, death,
    # antigen-driven activation at rate kact (cells move from x to x + 1/2,
    # i.e. from bin i to bin i + 10) and logistic homeostatic proliferation
    # p I (1 - I / Imax) of Eq. (14). Imax is a carrying capacity of the cell
    # density I(t, x), so the bin capacity is latmax * h. Setting p = 0 gives
    # model (13).
    d/dt(infected1) <- bw1 * infrate * target + g1 * (infected2 - infected1) +
      g2 * (infected3 - infected1) + g3 * (infected4 - infected1) +
      g4 * (infected5 - infected1) + g5 * (infected6 - infected1) +
      g6 * (infected7 - infected1) + g7 * (infected8 - infected1) +
      g8 * (infected9 - infected1) + g9 * (infected10 - infected1) +
      g10 * (infected11 - infected1) + g11 * (infected12 - infected1) +
      g12 * (infected13 - infected1) + g13 * (infected14 - infected1) +
      g14 * (infected15 - infected1) + g15 * (infected16 - infected1) +
      g16 * (infected17 - infected1) + g17 * (infected18 - infected1) +
      g18 * (infected19 - infected1) + g19 * (infected20 - infected1) +
      (-alpha1) * infected1 + (-kact) * infected1 +
      kgrow_latent * infected1 * (1 - infected1 / (latmax * h))
    d/dt(infected2) <- bw2 * infrate * target + g1 * (infected1 - infected2) +
      g1 * (infected3 - infected2) + g2 * (infected4 - infected2) +
      g3 * (infected5 - infected2) + g4 * (infected6 - infected2) +
      g5 * (infected7 - infected2) + g6 * (infected8 - infected2) +
      g7 * (infected9 - infected2) + g8 * (infected10 - infected2) +
      g9 * (infected11 - infected2) + g10 * (infected12 - infected2) +
      g11 * (infected13 - infected2) + g12 * (infected14 - infected2) +
      g13 * (infected15 - infected2) + g14 * (infected16 - infected2) +
      g15 * (infected17 - infected2) + g16 * (infected18 - infected2) +
      g17 * (infected19 - infected2) + g18 * (infected20 - infected2) +
      (-alpha2) * infected2 + (-kact) * infected2 +
      kgrow_latent * infected2 * (1 - infected2 / (latmax * h))
    d/dt(infected3) <- bw3 * infrate * target + g2 * (infected1 - infected3) +
      g1 * (infected2 - infected3) + g1 * (infected4 - infected3) +
      g2 * (infected5 - infected3) + g3 * (infected6 - infected3) +
      g4 * (infected7 - infected3) + g5 * (infected8 - infected3) +
      g6 * (infected9 - infected3) + g7 * (infected10 - infected3) +
      g8 * (infected11 - infected3) + g9 * (infected12 - infected3) +
      g10 * (infected13 - infected3) + g11 * (infected14 - infected3) +
      g12 * (infected15 - infected3) + g13 * (infected16 - infected3) +
      g14 * (infected17 - infected3) + g15 * (infected18 - infected3) +
      g16 * (infected19 - infected3) + g17 * (infected20 - infected3) +
      (-alpha3) * infected3 + (-kact) * infected3 +
      kgrow_latent * infected3 * (1 - infected3 / (latmax * h))
    d/dt(infected4) <- bw4 * infrate * target + g3 * (infected1 - infected4) +
      g2 * (infected2 - infected4) + g1 * (infected3 - infected4) +
      g1 * (infected5 - infected4) + g2 * (infected6 - infected4) +
      g3 * (infected7 - infected4) + g4 * (infected8 - infected4) +
      g5 * (infected9 - infected4) + g6 * (infected10 - infected4) +
      g7 * (infected11 - infected4) + g8 * (infected12 - infected4) +
      g9 * (infected13 - infected4) + g10 * (infected14 - infected4) +
      g11 * (infected15 - infected4) + g12 * (infected16 - infected4) +
      g13 * (infected17 - infected4) + g14 * (infected18 - infected4) +
      g15 * (infected19 - infected4) + g16 * (infected20 - infected4) +
      (-alpha4) * infected4 + (-kact) * infected4 +
      kgrow_latent * infected4 * (1 - infected4 / (latmax * h))
    d/dt(infected5) <- bw5 * infrate * target + g4 * (infected1 - infected5) +
      g3 * (infected2 - infected5) + g2 * (infected3 - infected5) +
      g1 * (infected4 - infected5) + g1 * (infected6 - infected5) +
      g2 * (infected7 - infected5) + g3 * (infected8 - infected5) +
      g4 * (infected9 - infected5) + g5 * (infected10 - infected5) +
      g6 * (infected11 - infected5) + g7 * (infected12 - infected5) +
      g8 * (infected13 - infected5) + g9 * (infected14 - infected5) +
      g10 * (infected15 - infected5) + g11 * (infected16 - infected5) +
      g12 * (infected17 - infected5) + g13 * (infected18 - infected5) +
      g14 * (infected19 - infected5) + g15 * (infected20 - infected5) +
      (-alpha5) * infected5 + (-kact) * infected5 +
      kgrow_latent * infected5 * (1 - infected5 / (latmax * h))
    d/dt(infected6) <- bw6 * infrate * target + g5 * (infected1 - infected6) +
      g4 * (infected2 - infected6) + g3 * (infected3 - infected6) +
      g2 * (infected4 - infected6) + g1 * (infected5 - infected6) +
      g1 * (infected7 - infected6) + g2 * (infected8 - infected6) +
      g3 * (infected9 - infected6) + g4 * (infected10 - infected6) +
      g5 * (infected11 - infected6) + g6 * (infected12 - infected6) +
      g7 * (infected13 - infected6) + g8 * (infected14 - infected6) +
      g9 * (infected15 - infected6) + g10 * (infected16 - infected6) +
      g11 * (infected17 - infected6) + g12 * (infected18 - infected6) +
      g13 * (infected19 - infected6) + g14 * (infected20 - infected6) +
      (-alpha6) * infected6 + (-kact) * infected6 +
      kgrow_latent * infected6 * (1 - infected6 / (latmax * h))
    d/dt(infected7) <- bw7 * infrate * target + g6 * (infected1 - infected7) +
      g5 * (infected2 - infected7) + g4 * (infected3 - infected7) +
      g3 * (infected4 - infected7) + g2 * (infected5 - infected7) +
      g1 * (infected6 - infected7) + g1 * (infected8 - infected7) +
      g2 * (infected9 - infected7) + g3 * (infected10 - infected7) +
      g4 * (infected11 - infected7) + g5 * (infected12 - infected7) +
      g6 * (infected13 - infected7) + g7 * (infected14 - infected7) +
      g8 * (infected15 - infected7) + g9 * (infected16 - infected7) +
      g10 * (infected17 - infected7) + g11 * (infected18 - infected7) +
      g12 * (infected19 - infected7) + g13 * (infected20 - infected7) +
      (-alpha7) * infected7 + (-kact) * infected7 +
      kgrow_latent * infected7 * (1 - infected7 / (latmax * h))
    d/dt(infected8) <- bw8 * infrate * target + g7 * (infected1 - infected8) +
      g6 * (infected2 - infected8) + g5 * (infected3 - infected8) +
      g4 * (infected4 - infected8) + g3 * (infected5 - infected8) +
      g2 * (infected6 - infected8) + g1 * (infected7 - infected8) +
      g1 * (infected9 - infected8) + g2 * (infected10 - infected8) +
      g3 * (infected11 - infected8) + g4 * (infected12 - infected8) +
      g5 * (infected13 - infected8) + g6 * (infected14 - infected8) +
      g7 * (infected15 - infected8) + g8 * (infected16 - infected8) +
      g9 * (infected17 - infected8) + g10 * (infected18 - infected8) +
      g11 * (infected19 - infected8) + g12 * (infected20 - infected8) +
      (-alpha8) * infected8 + (-kact) * infected8 +
      kgrow_latent * infected8 * (1 - infected8 / (latmax * h))
    d/dt(infected9) <- bw9 * infrate * target + g8 * (infected1 - infected9) +
      g7 * (infected2 - infected9) + g6 * (infected3 - infected9) +
      g5 * (infected4 - infected9) + g4 * (infected5 - infected9) +
      g3 * (infected6 - infected9) + g2 * (infected7 - infected9) +
      g1 * (infected8 - infected9) + g1 * (infected10 - infected9) +
      g2 * (infected11 - infected9) + g3 * (infected12 - infected9) +
      g4 * (infected13 - infected9) + g5 * (infected14 - infected9) +
      g6 * (infected15 - infected9) + g7 * (infected16 - infected9) +
      g8 * (infected17 - infected9) + g9 * (infected18 - infected9) +
      g10 * (infected19 - infected9) + g11 * (infected20 - infected9) +
      (-alpha9) * infected9 + (-kact) * infected9 +
      kgrow_latent * infected9 * (1 - infected9 / (latmax * h))
    d/dt(infected10) <- bw10 * infrate * target + g9 * (infected1 - infected10) +
      g8 * (infected2 - infected10) + g7 * (infected3 - infected10) +
      g6 * (infected4 - infected10) + g5 * (infected5 - infected10) +
      g4 * (infected6 - infected10) + g3 * (infected7 - infected10) +
      g2 * (infected8 - infected10) + g1 * (infected9 - infected10) +
      g1 * (infected11 - infected10) + g2 * (infected12 - infected10) +
      g3 * (infected13 - infected10) + g4 * (infected14 - infected10) +
      g5 * (infected15 - infected10) + g6 * (infected16 - infected10) +
      g7 * (infected17 - infected10) + g8 * (infected18 - infected10) +
      g9 * (infected19 - infected10) + g10 * (infected20 - infected10) +
      (-alpha10) * infected10 + (-kact) * infected10 +
      kgrow_latent * infected10 * (1 - infected10 / (latmax * h))

    # Productive bins (x > 1/2): as model (1), plus the inflow of activated
    # latent cells from status x - 1/2.
    d/dt(infected11) <- bw11 * infrate * target + g10 * (infected1 - infected11) +
      g9 * (infected2 - infected11) + g8 * (infected3 - infected11) +
      g7 * (infected4 - infected11) + g6 * (infected5 - infected11) +
      g5 * (infected6 - infected11) + g4 * (infected7 - infected11) +
      g3 * (infected8 - infected11) + g2 * (infected9 - infected11) +
      g1 * (infected10 - infected11) + g1 * (infected12 - infected11) +
      g2 * (infected13 - infected11) + g3 * (infected14 - infected11) +
      g4 * (infected15 - infected11) + g5 * (infected16 - infected11) +
      g6 * (infected17 - infected11) + g7 * (infected18 - infected11) +
      g8 * (infected19 - infected11) + g9 * (infected20 - infected11) +
      (-alpha11) * infected11 + kact * infected1
    d/dt(infected12) <- bw12 * infrate * target + g11 * (infected1 - infected12) +
      g10 * (infected2 - infected12) + g9 * (infected3 - infected12) +
      g8 * (infected4 - infected12) + g7 * (infected5 - infected12) +
      g6 * (infected6 - infected12) + g5 * (infected7 - infected12) +
      g4 * (infected8 - infected12) + g3 * (infected9 - infected12) +
      g2 * (infected10 - infected12) + g1 * (infected11 - infected12) +
      g1 * (infected13 - infected12) + g2 * (infected14 - infected12) +
      g3 * (infected15 - infected12) + g4 * (infected16 - infected12) +
      g5 * (infected17 - infected12) + g6 * (infected18 - infected12) +
      g7 * (infected19 - infected12) + g8 * (infected20 - infected12) +
      (-alpha12) * infected12 + kact * infected2
    d/dt(infected13) <- bw13 * infrate * target + g12 * (infected1 - infected13) +
      g11 * (infected2 - infected13) + g10 * (infected3 - infected13) +
      g9 * (infected4 - infected13) + g8 * (infected5 - infected13) +
      g7 * (infected6 - infected13) + g6 * (infected7 - infected13) +
      g5 * (infected8 - infected13) + g4 * (infected9 - infected13) +
      g3 * (infected10 - infected13) + g2 * (infected11 - infected13) +
      g1 * (infected12 - infected13) + g1 * (infected14 - infected13) +
      g2 * (infected15 - infected13) + g3 * (infected16 - infected13) +
      g4 * (infected17 - infected13) + g5 * (infected18 - infected13) +
      g6 * (infected19 - infected13) + g7 * (infected20 - infected13) +
      (-alpha13) * infected13 + kact * infected3
    d/dt(infected14) <- bw14 * infrate * target + g13 * (infected1 - infected14) +
      g12 * (infected2 - infected14) + g11 * (infected3 - infected14) +
      g10 * (infected4 - infected14) + g9 * (infected5 - infected14) +
      g8 * (infected6 - infected14) + g7 * (infected7 - infected14) +
      g6 * (infected8 - infected14) + g5 * (infected9 - infected14) +
      g4 * (infected10 - infected14) + g3 * (infected11 - infected14) +
      g2 * (infected12 - infected14) + g1 * (infected13 - infected14) +
      g1 * (infected15 - infected14) + g2 * (infected16 - infected14) +
      g3 * (infected17 - infected14) + g4 * (infected18 - infected14) +
      g5 * (infected19 - infected14) + g6 * (infected20 - infected14) +
      (-alpha14) * infected14 + kact * infected4
    d/dt(infected15) <- bw15 * infrate * target + g14 * (infected1 - infected15) +
      g13 * (infected2 - infected15) + g12 * (infected3 - infected15) +
      g11 * (infected4 - infected15) + g10 * (infected5 - infected15) +
      g9 * (infected6 - infected15) + g8 * (infected7 - infected15) +
      g7 * (infected8 - infected15) + g6 * (infected9 - infected15) +
      g5 * (infected10 - infected15) + g4 * (infected11 - infected15) +
      g3 * (infected12 - infected15) + g2 * (infected13 - infected15) +
      g1 * (infected14 - infected15) + g1 * (infected16 - infected15) +
      g2 * (infected17 - infected15) + g3 * (infected18 - infected15) +
      g4 * (infected19 - infected15) + g5 * (infected20 - infected15) +
      (-alpha15) * infected15 + kact * infected5
    d/dt(infected16) <- bw16 * infrate * target + g15 * (infected1 - infected16) +
      g14 * (infected2 - infected16) + g13 * (infected3 - infected16) +
      g12 * (infected4 - infected16) + g11 * (infected5 - infected16) +
      g10 * (infected6 - infected16) + g9 * (infected7 - infected16) +
      g8 * (infected8 - infected16) + g7 * (infected9 - infected16) +
      g6 * (infected10 - infected16) + g5 * (infected11 - infected16) +
      g4 * (infected12 - infected16) + g3 * (infected13 - infected16) +
      g2 * (infected14 - infected16) + g1 * (infected15 - infected16) +
      g1 * (infected17 - infected16) + g2 * (infected18 - infected16) +
      g3 * (infected19 - infected16) + g4 * (infected20 - infected16) +
      (-alpha16) * infected16 + kact * infected6
    d/dt(infected17) <- bw17 * infrate * target + g16 * (infected1 - infected17) +
      g15 * (infected2 - infected17) + g14 * (infected3 - infected17) +
      g13 * (infected4 - infected17) + g12 * (infected5 - infected17) +
      g11 * (infected6 - infected17) + g10 * (infected7 - infected17) +
      g9 * (infected8 - infected17) + g8 * (infected9 - infected17) +
      g7 * (infected10 - infected17) + g6 * (infected11 - infected17) +
      g5 * (infected12 - infected17) + g4 * (infected13 - infected17) +
      g3 * (infected14 - infected17) + g2 * (infected15 - infected17) +
      g1 * (infected16 - infected17) + g1 * (infected18 - infected17) +
      g2 * (infected19 - infected17) + g3 * (infected20 - infected17) +
      (-alpha17) * infected17 + kact * infected7
    d/dt(infected18) <- bw18 * infrate * target + g17 * (infected1 - infected18) +
      g16 * (infected2 - infected18) + g15 * (infected3 - infected18) +
      g14 * (infected4 - infected18) + g13 * (infected5 - infected18) +
      g12 * (infected6 - infected18) + g11 * (infected7 - infected18) +
      g10 * (infected8 - infected18) + g9 * (infected9 - infected18) +
      g8 * (infected10 - infected18) + g7 * (infected11 - infected18) +
      g6 * (infected12 - infected18) + g5 * (infected13 - infected18) +
      g4 * (infected14 - infected18) + g3 * (infected15 - infected18) +
      g2 * (infected16 - infected18) + g1 * (infected17 - infected18) +
      g1 * (infected19 - infected18) + g2 * (infected20 - infected18) +
      (-alpha18) * infected18 + kact * infected8
    d/dt(infected19) <- bw19 * infrate * target + g18 * (infected1 - infected19) +
      g17 * (infected2 - infected19) + g16 * (infected3 - infected19) +
      g15 * (infected4 - infected19) + g14 * (infected5 - infected19) +
      g13 * (infected6 - infected19) + g12 * (infected7 - infected19) +
      g11 * (infected8 - infected19) + g10 * (infected9 - infected19) +
      g9 * (infected10 - infected19) + g8 * (infected11 - infected19) +
      g7 * (infected12 - infected19) + g6 * (infected13 - infected19) +
      g5 * (infected14 - infected19) + g4 * (infected15 - infected19) +
      g3 * (infected16 - infected19) + g2 * (infected17 - infected19) +
      g1 * (infected18 - infected19) + g1 * (infected20 - infected19) +
      (-alpha19) * infected19 + kact * infected9
    d/dt(infected20) <- bw20 * infrate * target + g19 * (infected1 - infected20) +
      g18 * (infected2 - infected20) + g17 * (infected3 - infected20) +
      g16 * (infected4 - infected20) + g15 * (infected5 - infected20) +
      g14 * (infected6 - infected20) + g13 * (infected7 - infected20) +
      g12 * (infected8 - infected20) + g11 * (infected9 - infected20) +
      g10 * (infected10 - infected20) + g9 * (infected11 - infected20) +
      g8 * (infected12 - infected20) + g7 * (infected13 - infected20) +
      g6 * (infected14 - infected20) + g5 * (infected15 - infected20) +
      g4 * (infected16 - infected20) + g3 * (infected17 - infected20) +
      g2 * (infected18 - infected20) + g1 * (infected19 - infected20) +
      (-alpha20) * infected20 + kact * infected10

    d/dt(virus) <- prod11 * infected11 + prod12 * infected12 + prod13 * infected13 +
      prod14 * infected14 + prod15 * infected15 + prod16 * infected16 +
      prod17 * infected17 + prod18 * infected18 + prod19 * infected19 +
      prod20 * infected20 + (-kel_virus) * virus

    # Latent (x < 1/2) and productively infected (x > 1/2) cells (cells/mL),
    # as plotted in Figures 2b-c and 3b-c.
    latent_cells <- infected1 + infected2 + infected3 + infected4 + infected5 +
      infected6 + infected7 + infected8 + infected9 + infected10
    productive_cells <- infected11 + infected12 + infected13 + infected14 + infected15 +
      infected16 + infected17 + infected18 + infected19 + infected20
  })
}
