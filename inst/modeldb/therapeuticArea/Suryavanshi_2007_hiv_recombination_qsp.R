Suryavanshi_2007_hiv_recombination_qsp <- function() {
  description <- paste(
    "In vitro (human CD4+ T cells). QSP. Age-structured PDE/ODE viral-dynamics",
    "model of HIV-1 multiple infection and recombination (Suryavanshi & Dixit",
    "2007). Tracks uninfected CD4+ target cells (target), four singly infected",
    "proviral lineages (infected_1..infected_4) paired with 1D age-structured",
    "cell-birth densities u1[y]..u4[y] on the transformed CD4 down-modulation",
    "coordinate y = 1 - exp(-a / t_cd4) in [0, 1] via rxode2 method-of-lines",
    "grid(), ten doubly infected cell subpopulations (infected_11..infected_34),",
    "and ten homozygous and heterozygous free virion subpopulations",
    "(virus_11..virus_34). Exactly reproduces the paper's integral-equation",
    "formalism (Equations 1-6) with exponential CD4 down-modulation (Equation 3),",
    "Poisson crossover recombination (Equations 5a-5f), and optional CFP/YFP/GFP",
    "reporter probabilities (Equations 9a-9b via cfp_yfp_reporter = 1).",
    "Deterministic: viral-dynamics parameters are drawn from in vitro HIV",
    "studies (Dixit & Perelson), and the recombination rate f_recombination_site = 8.3e-4",
    "crossovers/bp (~8 crossovers per 9700-nt genome, 95% CI 6-10) was estimated",
    "from single-round infection data (Rhodes 2005); no IIV and no residual",
    "error. Time in days; states in cell counts, cell-entry densities",
    "(cells/day), and virion counts.",
    sep = " "
  )
  reference <- paste(
    "Suryavanshi GW, Dixit NM (2007). Emergence of recombinant forms of HIV:",
    "dynamics and scaling. PLoS Comput Biol 3(10):e205.",
    "doi:10.1371/journal.pcbi.0030205. PMID: 17967052. PMCID: PMC2041978.",
    sep = " "
  )
  vignette <- "Suryavanshi_2007_hiv_recombination_qsp"

  # Gridded age-density states u1_1..u4_50, singly/doubly infected proviral
  # lineages infected_1..infected_34, and 10 virion genotypes virus_11..virus_34
  # are specific to this two-locus HIV-1 recombination mechanism.
  paper_specific_compartment_pattern <- "^(u[1-4]_[0-9]+|infected_[1-4]{1,2}|virus_[1-4]{2})$"

  paper_specific_parameters <- c(
    "n_age",
    "kprol_target",
    "t_cd4",
    "f_recombination_site",
    "l_sep",
    "l_sep_a",
    "l_sep_b",
    "cfp_yfp_reporter"
  )

  units <- list(
    time = "day",
    dosing = "none (in vitro simultaneous co-exposure to homozygous virion populations virus_11 and virus_22 at t = 0)",
    concentration = "cells (target and infected cell populations); virions (free viral populations)"
  )

  covariateData <- list()

  # Helper entries for the 50 finite-volume cells of each age-structured density
  # u1..u4 on y = 1 - exp(-a / t_cd4) in [0, 1], plus the 25 scalar ODE states.
  compartmentData <- c(
    setNames(
      rep(
        list(list(
          analyte = "singly infected CD4+ T-cell age density carrying provirus 1",
          units = "cells/day",
          specimen = "not applicable",
          verified = TRUE
        )),
        50L
      ),
      paste0("u1_", seq_len(50L))
    ),
    setNames(
      rep(
        list(list(
          analyte = "singly infected CD4+ T-cell age density carrying provirus 2",
          units = "cells/day",
          specimen = "not applicable",
          verified = TRUE
        )),
        50L
      ),
      paste0("u2_", seq_len(50L))
    ),
    setNames(
      rep(
        list(list(
          analyte = "singly infected CD4+ T-cell age density carrying provirus 3",
          units = "cells/day",
          specimen = "not applicable",
          verified = TRUE
        )),
        50L
      ),
      paste0("u3_", seq_len(50L))
    ),
    setNames(
      rep(
        list(list(
          analyte = "singly infected CD4+ T-cell age density carrying provirus 4",
          units = "cells/day",
          specimen = "not applicable",
          verified = TRUE
        )),
        50L
      ),
      paste0("u4_", seq_len(50L))
    ),
    list(
      target = list(
        analyte = "uninfected CD4+ T cells",
        units = "cells",
        specimen = "blood cell",
        verified = TRUE
      ),
      infected_1 = list(
        analyte = "CD4+ T cells singly infected with provirus 1",
        units = "cells",
        specimen = "blood cell",
        verified = TRUE
      ),
      infected_2 = list(
        analyte = "CD4+ T cells singly infected with provirus 2",
        units = "cells",
        specimen = "blood cell",
        verified = TRUE
      ),
      infected_3 = list(
        analyte = "CD4+ T cells singly infected with recombinant provirus 3",
        units = "cells",
        specimen = "blood cell",
        verified = TRUE
      ),
      infected_4 = list(
        analyte = "CD4+ T cells singly infected with recombinant provirus 4",
        units = "cells",
        specimen = "blood cell",
        verified = TRUE
      ),
      infected_11 = list(
        analyte = "CD4+ T cells doubly infected with proviruses 1 and 1",
        units = "cells",
        specimen = "blood cell",
        verified = TRUE
      ),
      infected_22 = list(
        analyte = "CD4+ T cells doubly infected with proviruses 2 and 2",
        units = "cells",
        specimen = "blood cell",
        verified = TRUE
      ),
      infected_33 = list(
        analyte = "CD4+ T cells doubly infected with proviruses 3 and 3",
        units = "cells",
        specimen = "blood cell",
        verified = TRUE
      ),
      infected_44 = list(
        analyte = "CD4+ T cells doubly infected with proviruses 4 and 4",
        units = "cells",
        specimen = "blood cell",
        verified = TRUE
      ),
      infected_12 = list(
        analyte = "CD4+ T cells coinfected with proviruses 1 and 2",
        units = "cells",
        specimen = "blood cell",
        verified = TRUE
      ),
      infected_13 = list(
        analyte = "CD4+ T cells coinfected with proviruses 1 and 3",
        units = "cells",
        specimen = "blood cell",
        verified = TRUE
      ),
      infected_14 = list(
        analyte = "CD4+ T cells coinfected with proviruses 1 and 4",
        units = "cells",
        specimen = "blood cell",
        verified = TRUE
      ),
      infected_23 = list(
        analyte = "CD4+ T cells coinfected with proviruses 2 and 3",
        units = "cells",
        specimen = "blood cell",
        verified = TRUE
      ),
      infected_24 = list(
        analyte = "CD4+ T cells coinfected with proviruses 2 and 4",
        units = "cells",
        specimen = "blood cell",
        verified = TRUE
      ),
      infected_34 = list(
        analyte = "CD4+ T cells coinfected with proviruses 3 and 4",
        units = "cells",
        specimen = "blood cell",
        verified = TRUE
      ),
      virus_11 = list(
        analyte = "HIV-1 homozygous virions carrying two copies of genome 1",
        units = "virions",
        specimen = "culture medium",
        verified = TRUE
      ),
      virus_22 = list(
        analyte = "HIV-1 homozygous virions carrying two copies of genome 2",
        units = "virions",
        specimen = "culture medium",
        verified = TRUE
      ),
      virus_33 = list(
        analyte = "HIV-1 homozygous virions carrying two copies of recombinant genome 3",
        units = "virions",
        specimen = "culture medium",
        verified = TRUE
      ),
      virus_44 = list(
        analyte = "HIV-1 homozygous virions carrying two copies of recombinant genome 4",
        units = "virions",
        specimen = "culture medium",
        verified = TRUE
      ),
      virus_12 = list(
        analyte = "HIV-1 heterozygous virions carrying genomes 1 and 2",
        units = "virions",
        specimen = "culture medium",
        verified = TRUE
      ),
      virus_13 = list(
        analyte = "HIV-1 heterozygous virions carrying genomes 1 and 3",
        units = "virions",
        specimen = "culture medium",
        verified = TRUE
      ),
      virus_14 = list(
        analyte = "HIV-1 heterozygous virions carrying genomes 1 and 4",
        units = "virions",
        specimen = "culture medium",
        verified = TRUE
      ),
      virus_23 = list(
        analyte = "HIV-1 heterozygous virions carrying genomes 2 and 3",
        units = "virions",
        specimen = "culture medium",
        verified = TRUE
      ),
      virus_24 = list(
        analyte = "HIV-1 heterozygous virions carrying genomes 2 and 4",
        units = "virions",
        specimen = "culture medium",
        verified = TRUE
      ),
      virus_34 = list(
        analyte = "HIV-1 heterozygous virions carrying genomes 3 and 4",
        units = "virions",
        specimen = "culture medium",
        verified = TRUE
      )
    )
  )

  population <- list(
    species = "in vitro (human CD4+ T cells)",
    n_subjects = NA_integer_,
    disease_state = "HIV-1 infection; in vitro dual-strain coinfection and recombination dynamics",
    notes = paste(
      "In vitro HIV-1 infection system mimicking the dual-reporter virus",
      "experiments of Levy et al. (PNAS 2004;101:4204-4209; ~1e6 CD4+ T cells",
      "exposed to equal homozygous CFP and YFP viral loads 2*V0 = 1e6 to 1e10",
      "virions) and single-round recombination assays of Rhodes et al. (J Virol",
      "2005;79:1666-1677; Jurkat T cells, HeLa CD4 cells, primary CD4+ T cells).",
      "Baseline viral-dynamics parameters (lambda, mu, delta, N, c) are drawn",
      "from in vitro studies (Dixit & Perelson 2004/2005); the recombination rate",
      "rho = 8.3e-4 crossovers/bp (~8 crossovers per 9700-nt genome, 95% CI",
      "6-10) is fitted to Rhodes et al. single-round data (Figure 5A).",
      sep = " "
    )
  )

  ini({
    # Numerical age-grid resolution for the method-of-lines PDE expansion
    # on y = 1 - exp(-a / t_cd4) in [0, 1]; refine via ini(n_age = 100).
    n_age <- fixed(50)
    label("Number of finite-volume cells on the transformed infection-age grid (unitless)") # Numerical discretisation of Methods integral equations

    # Target-cell and viral-dynamics parameters (Model Predictions p. 2005 & Fig. 2 caption)
    kprol_target <- fixed(0.624)
    label("Uninfected CD4+ T-cell proliferation rate lambda (1/day)") # Model Predictions p. 2005 & Fig. 2 caption: lambda = 0.624 d^-1 (refs 29, 31)
    kdeath_target <- fixed(0.018)
    label("Uninfected CD4+ T-cell death rate mu (1/day)") # Model Predictions p. 2005 & Fig. 2 caption: mu = 0.018 d^-1 (refs 29, 31)
    lkdeath_infected <- fixed(log(1.44))
    label("Infected CD4+ T-cell death rate delta (1/day)") # Model Predictions p. 2005 & Fig. 2 caption: delta = 1.44 d^-1 (refs 29, 31)
    n_burst <- fixed(1000)
    label("Viral burst size per dying infected cell N (virions/cell)") # Model Predictions p. 2005 & Fig. 2 caption: N = 1,000 (refs 29, 31)
    lkel_virus <- fixed(log(0.35))
    label("Free virion clearance rate c (1/day)") # Model Predictions p. 2005 & Fig. 2 caption: c = 0.35 d^-1 (refs 29, 31)
    kinfect <- fixed(2e-10)
    label("Second-order infection rate constant of uninfected cells k0 (1/(virion*day))") # Results p. 2005 & Fig. 2 caption: k0 = 2 x 10^-10 d^-1
    t_cd4 <- fixed(0.28)
    label("CD4 down-modulation timescale td (day)") # Results p. 2005 & Fig. 2 caption: td = 0.28 d (varied to 2.8 d in Figs. 3C-D and 6A)

    # Recombination parameter fitted to Rhodes et al. single-round data (Eq. 8, Fig. 5A)
    f_recombination_site <- 8.3e-4
    label("Recombination crossover rate rho, crossovers per nucleotide position (events/site)") # Results p. 2009 & Fig. 5A: best-fit rho = 8.3 x 10^-4 crossovers/position (~8 per 9700-nt genome, 95% CI 6-10)

    # Genomic separation and CFP/YFP/GFP reporter geometry (Results p. 2005, 2009)
    l_sep <- fixed(408)
    label("Genomic separation between mutations l = l2 - l1, base pairs (sites)") # Results p. 2005, 2009 & Fig. 2 caption: l = 609 - 201 = 408 bp
    l_sep_a <- fixed(239)
    label("CFP reporter upstream span la = 440 - l1 for Eq. 9a, base pairs (sites)") # Results p. 2009 (Eq. 9a): la = 440 - 201 = 239 bp
    l_sep_b <- fixed(109)
    label("CFP reporter downstream span lb = l2 - 500 for Eq. 9a, base pairs (sites)") # Results p. 2009 (Eq. 9a): lb = 609 - 500 = 109 bp
    cfp_yfp_reporter <- fixed(0)
    label("Switch for Levy CFP/YFP/GFP reporter recombination probabilities Eqs. 9a-9b (unitless)") # 0 = general two-locus Eqs. 5a-5f (Figs. 2-4); 1 = Eqs. 9a-9b (Fig. 6)

    # Initial conditions at t = 0 (Model Predictions p. 2005 & Fig. 2 caption)
    target0 <- fixed(1e6)
    label("Initial uninfected CD4+ T-cell count T0 (cells)") # Model Predictions p. 2005 & Fig. 2 caption: T0 = 10^6
    virus0 <- fixed(1e8)
    label("Initial total viral load 2*V0 split equally between virus_11 and virus_22 (virions)") # Model Predictions p. 2005 & Fig. 2 caption: 2*V0 = 10^8 (varied 10^6-10^10 in Fig. 4)
  })

  model({
    kdeath_infected <- exp(lkdeath_infected)
    kel_virus <- exp(lkel_virus)

    # 1. Recombination probabilities R_i(jh) (Equations 5a-5f; optional Eqs. 9a-9b)
    rl <- f_recombination_site * l_sep
    p_even <- 0.5 * exp(-rl) * cosh(rl)
    p_odd <- 0.5 * exp(-rl) * sinh(rl)
    delta_r_cfp <- cfp_yfp_reporter * 0.5 * exp(-rl) * cosh(f_recombination_site * l_sep_a) * sinh(f_recombination_site * l_sep_b)
    r3_12 <- p_odd - delta_r_cfp
    r4_12 <- p_odd + delta_r_cfp

    # 2. Total free viral load and per-provirus effective viral pressure
    #    Psi_i = sum_{j <= h} R_i(jh) * V_jh
    Vtot <- virus_11 + virus_22 + virus_33 + virus_44 +
      virus_12 + virus_13 + virus_14 + virus_23 + virus_24 + virus_34

    psi1 <- virus_11 + p_even * virus_12 + 0.5 * virus_13 + 0.5 * virus_14 + p_odd * virus_34
    psi2 <- virus_22 + p_even * virus_12 + 0.5 * virus_23 + 0.5 * virus_24 + p_odd * virus_34
    psi3 <- virus_33 + r3_12 * virus_12 + 0.5 * virus_13 + 0.5 * virus_23 + p_even * virus_34
    psi4 <- virus_44 + r4_12 * virus_12 + 0.5 * virus_14 + 0.5 * virus_24 + p_even * virus_34

    # First-infection fluxes entering age a = 0 (y = 0) (cells/day)
    phi1 <- kinfect * target * psi1
    phi2 <- kinfect * target * psi2
    phi3 <- kinfect * target * psi3
    phi4 <- kinfect * target * psi4

    # 3. Age-structured singly infected cell densities on the transformed age
    #    coordinate y = 1 - exp(-a / t_cd4) in [0, 1] (a in [0, Inf)).
    #    Along characteristics of Eqs. 2a, 3, and 4a:
    #      du_i/dt + ((1 - y)/t_cd4) * du_i/dy = -(kdeath_infected + kinfect*(1 - y)*Vtot) * u_i
    #      u_i(t, y = 0) = phi_i(t),  u_i(0, y) = 0
    #    The superinfection kernel integral reduces without singularity to:
    #      sec_i(t) = int_0^Inf kinfect * exp(-a/t_cd4) * u_i(t, a) da
    #               = kinfect * t_cd4 * int_0^1 u_i(t, y) dy
    grid(y, from = 0, to = 1, n = n_age)
    d/dt(u1[y]) <- -((1 - y) / t_cd4) * dy(u1) - (kdeath_infected + kinfect * (1 - y) * Vtot) * u1[y]
    d/dt(u2[y]) <- -((1 - y) / t_cd4) * dy(u2) - (kdeath_infected + kinfect * (1 - y) * Vtot) * u2[y]
    d/dt(u3[y]) <- -((1 - y) / t_cd4) * dy(u3) - (kdeath_infected + kinfect * (1 - y) * Vtot) * u3[y]
    d/dt(u4[y]) <- -((1 - y) / t_cd4) * dy(u4) - (kdeath_infected + kinfect * (1 - y) * Vtot) * u4[y]
    value(u1, y = 0) <- phi1
    value(u2, y = 0) <- phi2
    value(u3, y = 0) <- phi3
    value(u4, y = 0) <- phi4

    sec1 <- kinfect * t_cd4 * integrate(u1, y)
    sec2 <- kinfect * t_cd4 * integrate(u2, y)
    sec3 <- kinfect * t_cd4 * integrate(u3, y)
    sec4 <- kinfect * t_cd4 * integrate(u4, y)

    # 4. Uninfected CD4+ target cells (Equation 1)
    d/dt(target) <- (kprol_target - kdeath_target) * target - kinfect * target * Vtot
    target(0) <- target0

    # 5. Singly infected cell totals (exact differentiation of Eq. 2a with Eq. 4a)
    d/dt(infected_1) <- phi1 - kdeath_infected * infected_1 - Vtot * sec1
    d/dt(infected_2) <- phi2 - kdeath_infected * infected_2 - Vtot * sec2
    d/dt(infected_3) <- phi3 - kdeath_infected * infected_3 - Vtot * sec3
    d/dt(infected_4) <- phi4 - kdeath_infected * infected_4 - Vtot * sec4

    # 6. Doubly infected cell totals (exact differentiation of Eqs. 2b-2c with Eq. 4b)
    d/dt(infected_11) <- sec1 * psi1 - kdeath_infected * infected_11
    d/dt(infected_22) <- sec2 * psi2 - kdeath_infected * infected_22
    d/dt(infected_33) <- sec3 * psi3 - kdeath_infected * infected_33
    d/dt(infected_44) <- sec4 * psi4 - kdeath_infected * infected_44
    d/dt(infected_12) <- sec1 * psi2 + sec2 * psi1 - kdeath_infected * infected_12
    d/dt(infected_13) <- sec1 * psi3 + sec3 * psi1 - kdeath_infected * infected_13
    d/dt(infected_14) <- sec1 * psi4 + sec4 * psi1 - kdeath_infected * infected_14
    d/dt(infected_23) <- sec2 * psi3 + sec3 * psi2 - kdeath_infected * infected_23
    d/dt(infected_24) <- sec2 * psi4 + sec4 * psi2 - kdeath_infected * infected_24
    d/dt(infected_34) <- sec3 * psi4 + sec4 * psi3 - kdeath_infected * infected_34

    # 7. Free virion populations (Equations 6a-6b)
    d/dt(virus_11) <- n_burst * kdeath_infected * (
      infected_1 + infected_11 + 0.25 * (infected_12 + infected_13 + infected_14)
    ) - kel_virus * virus_11
    d/dt(virus_22) <- n_burst * kdeath_infected * (
      infected_2 + infected_22 + 0.25 * (infected_12 + infected_23 + infected_24)
    ) - kel_virus * virus_22
    d/dt(virus_33) <- n_burst * kdeath_infected * (
      infected_3 + infected_33 + 0.25 * (infected_13 + infected_23 + infected_34)
    ) - kel_virus * virus_33
    d/dt(virus_44) <- n_burst * kdeath_infected * (
      infected_4 + infected_44 + 0.25 * (infected_14 + infected_24 + infected_34)
    ) - kel_virus * virus_44
    d/dt(virus_12) <- 0.5 * n_burst * kdeath_infected * infected_12 - kel_virus * virus_12
    d/dt(virus_13) <- 0.5 * n_burst * kdeath_infected * infected_13 - kel_virus * virus_13
    d/dt(virus_14) <- 0.5 * n_burst * kdeath_infected * infected_14 - kel_virus * virus_14
    d/dt(virus_23) <- 0.5 * n_burst * kdeath_infected * infected_23 - kel_virus * virus_23
    d/dt(virus_24) <- 0.5 * n_burst * kdeath_infected * infected_24 - kel_virus * virus_24
    d/dt(virus_34) <- 0.5 * n_burst * kdeath_infected * infected_34 - kel_virus * virus_34
    virus_11(0) <- 0.5 * virus0
    virus_22(0) <- 0.5 * virus0

    # 8. Derived aggregate outputs for scaling analyses (Figures 2, 4, and 6)
    Tstar <- infected_1 + infected_2 + infected_3 + infected_4 +
      infected_11 + infected_22 + infected_33 + infected_44 +
      infected_12 + infected_13 + infected_14 + infected_23 + infected_24 + infected_34
    total_cells <- target + Tstar
    pct_infected <- 100 * Tstar / total_cells
    pct_coinfected_12 <- 100 * infected_12 / total_cells
    pct_recombinant_4 <- 100 * (infected_4 + infected_14 + infected_24 + infected_34 + infected_44) / total_cells
  })
}
