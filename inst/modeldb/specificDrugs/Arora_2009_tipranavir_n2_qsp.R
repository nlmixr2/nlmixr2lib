Arora_2009_tipranavir_n2_qsp <- function() {
  description <- "QSP. Deterministic HIV-1 viral-dynamics and resistance-evolution model for a protease inhibitor with a genetic barrier of n = 2 resistance mutations (Arora 2009), applied to tipranavir in-vitro serial-passage experiments. All 2^2 = 4 viral genomes (each a binary string over 2 resistance loci), their singly- and doubly-infected host cells and homozygous/heterozygous virions are enumerated explicitly (Eqs 1-9), with mutation and recombination between loci setting the reverse-transcription probabilities. The paper's defining mechanism is the expected waiting time for the first stochastic appearance of each genome: a Heaviside gate turns on production of an infected-cell state only once the running waiting-time estimate (continuous ODE form of Text S1; emergence when exp(-R_i) <= r_i*(tau - I_i)) drops below the within-passage elapsed time, and the estimate is reset for unemerged genomes at each 3.5-day passage. W, the waiting time for the fully-resistant genome, is output as emerged_full. Simulation only (no residual error, no between-subject variability). Solve with rxSolve(..., method = 'dop853') over a dense time grid (dt_check day) so the emergence and passage-reset checkpoints fire; the n = 2 model has 55 ODE states."
  reference <- paste(
    "Arora P, Dixit NM. (2009). Timing the emergence of resistance to",
    "anti-HIV drugs with large genetic barriers. PLoS Comput Biol",
    "5(3):e1000305. doi:10.1371/journal.pcbi.1000305.",
    sep = " "
  )
  vignette <- "Arora_2009_hiv_resistance"
  # Every host-cell, virion and waiting-time state is a generated, per-genome
  # mechanistic compartment with no canonical analogue; kpass is the passage counter.
  paper_specific_compartment_pattern <- "^(target|ti_[0-9]+|tij_[0-9]+_[0-9]+|v_[0-9]+_[0-9]+|v_noninf|rw_[0-9]+(_[0-9]+)?|iw_[0-9]+(_[0-9]+)?|kpass)$"
  paper_specific_parameters <- c(
    "kprolif_target",
    "f_recombination_site",
    "l_locus",
    "epistasis_e",
    "t_passage",
    "dt_check",
    "ic_emerge"
  )
  units <- list(
    time = "day",
    dosing = "virions",
    concentration = "cells for target/ti_*/tij_* states; virions for v_* states; dimensionless for rw_*/iw_* waiting-time integrals"
  )
  compartmentData <- list(
    target = list(
      analyte = "uninfected CD4+ target cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_0 = list(
      analyte = "cells singly infected by provirus genome 00",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_1 = list(
      analyte = "cells singly infected by provirus genome 01",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_2 = list(
      analyte = "cells singly infected by provirus genome 10",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_3 = list(
      analyte = "cells singly infected by provirus genome 11",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_0 = list(
      analyte = "cells doubly infected by proviruses 00 and 00",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_1 = list(
      analyte = "cells doubly infected by proviruses 00 and 01",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_2 = list(
      analyte = "cells doubly infected by proviruses 00 and 10",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_3 = list(
      analyte = "cells doubly infected by proviruses 00 and 11",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_1 = list(
      analyte = "cells doubly infected by proviruses 01 and 01",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_2 = list(
      analyte = "cells doubly infected by proviruses 01 and 10",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_3 = list(
      analyte = "cells doubly infected by proviruses 01 and 11",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_2 = list(
      analyte = "cells doubly infected by proviruses 10 and 10",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_3 = list(
      analyte = "cells doubly infected by proviruses 10 and 11",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_3 = list(
      analyte = "cells doubly infected by proviruses 11 and 11",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_0 = list(
      analyte = "infectious homozygous virions, genome 00",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_1 = list(
      analyte = "infectious heterozygous virions carrying genomes 00 and 01",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_2 = list(
      analyte = "infectious heterozygous virions carrying genomes 00 and 10",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_3 = list(
      analyte = "infectious heterozygous virions carrying genomes 00 and 11",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_1 = list(
      analyte = "infectious homozygous virions, genome 01",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_2 = list(
      analyte = "infectious heterozygous virions carrying genomes 01 and 10",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_3 = list(
      analyte = "infectious heterozygous virions carrying genomes 01 and 11",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_2 = list(
      analyte = "infectious homozygous virions, genome 10",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_3 = list(
      analyte = "infectious heterozygous virions carrying genomes 10 and 11",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_3 = list(
      analyte = "infectious homozygous virions, genome 11",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_noninf = list(
      analyte = "non-infectious virions (all genotypes, lumped)",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0 = list(
      analyte = "cumulative formation-rate integral R for genome 00 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0 = list(
      analyte = "survival-weighted integral I for genome 00 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1 = list(
      analyte = "cumulative formation-rate integral R for genome 01 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1 = list(
      analyte = "survival-weighted integral I for genome 01 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2 = list(
      analyte = "cumulative formation-rate integral R for genome 10 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2 = list(
      analyte = "survival-weighted integral I for genome 10 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3 = list(
      analyte = "cumulative formation-rate integral R for genome 11 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3 = list(
      analyte = "survival-weighted integral I for genome 11 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_0 = list(
      analyte = "waiting-time integral R for the 00/00 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_0 = list(
      analyte = "waiting-time integral I for the 00/00 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_1 = list(
      analyte = "waiting-time integral R for the 00/01 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_1 = list(
      analyte = "waiting-time integral I for the 00/01 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_2 = list(
      analyte = "waiting-time integral R for the 00/10 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_2 = list(
      analyte = "waiting-time integral I for the 00/10 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_3 = list(
      analyte = "waiting-time integral R for the 00/11 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_3 = list(
      analyte = "waiting-time integral I for the 00/11 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_1 = list(
      analyte = "waiting-time integral R for the 01/01 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_1 = list(
      analyte = "waiting-time integral I for the 01/01 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_2 = list(
      analyte = "waiting-time integral R for the 01/10 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_2 = list(
      analyte = "waiting-time integral I for the 01/10 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_3 = list(
      analyte = "waiting-time integral R for the 01/11 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_3 = list(
      analyte = "waiting-time integral I for the 01/11 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_2 = list(
      analyte = "waiting-time integral R for the 10/10 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_2 = list(
      analyte = "waiting-time integral I for the 10/10 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_3 = list(
      analyte = "waiting-time integral R for the 10/11 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_3 = list(
      analyte = "waiting-time integral I for the 10/11 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_3 = list(
      analyte = "waiting-time integral R for the 11/11 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_3 = list(
      analyte = "waiting-time integral I for the 11/11 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    kpass = list(
      analyte = "serial-passage counter (moved only by replace())",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )
  population <- list(
    species = "in vitro (HIV-1 serial passage)",
    disease_state = "In-vitro serial-passage selection of HIV-1 under a protease inhibitor; parameters from the tipranavir experiments of Doyon 2005 and standard HIV viral-dynamics studies.",
    dose_range = "Not applicable (virions carried forward between passages; no exogenous drug dosing event -- efficacy enters through the fixed eps0/epsn/E profile).",
    regions = "Not applicable (in-vitro model; no fitted subject-level data).",
    notes = "Genetic barrier n = 2. No parameters were estimated here: every value is a fixed literature constant (Arora 2009 Methods). The packaged barriers n = 2..5 use the number-of-mutations efficacy profile of Fig 3; the n = 6 tipranavir parameterization (Tables S1-S2, per-genome IC50 and escalating drug concentrations) reproduces Fig 6 but is not packaged for ODE-compile cost."
  )

  ini({
    kprolif_target <- fixed(0.624); label("Uninfected-cell proliferation rate lambda (1/day)")  # Methods 'Model Parameters': lambda = 0.624 day^-1
    kdeath_target <- fixed(0.018); label("Uninfected-cell death rate dT (1/day)")  # Methods: dT = 0.018 day^-1
    kdeath_infected <- fixed(1.44); label("Infected-cell death rate delta (1/day)")  # Methods: delta = 1.44 day^-1
    n_burst <- fixed(1000); label("Viral burst size N (virions/cell)")  # Methods: burst size = 10^3
    kel_virus <- fixed(0.35); label("Free-virion clearance rate c (1/day)")  # Methods: c = 0.35 day^-1
    kinfect <- fixed(1e-8); label("Infection rate constant of uninfected cells k0 (1/day)")  # Methods: k0 = 10^-8 day^-1
    kinfect_super <- fixed(0.7e-8); label("Superinfection rate constant of singly infected cells k1 (1/day)")  # Methods: k1 = 0.7*k0
    f_mutation_site <- fixed(3e-5); label("Point-mutation rate per site per replication mu (fraction)")  # Methods: mu = 3e-5 per site per replication
    f_recombination_site <- fixed(8.3e-4); label("Recombination (crossover) rate per nucleotide per replication rho (fraction)")  # Methods: rho = 8.3e-4 crossovers per site per replication
    l_locus <- fixed(100); label("Separation between adjacent resistance loci l, in nucleotides (unitless)")  # Figs 3-5: l = 100 nucleotides
    efficacy_wildtype <- fixed(0.85); label("Drug efficacy against wild type eps0 (fraction)")  # Fig 3: eps0 = 0.85 (400 nM tipranavir)
    efficacy_resistant <- fixed(0.25); label("Drug efficacy against the n-mutation strain epsn (fraction)")  # Fig 3: epsn = 0.25
    epistasis_e <- fixed(0); label("Epistasis E between resistance loci, in log-fitness units (unitless)")  # Figs 4-5A: E = 0
    t_passage <- fixed(3.5); label("Serial-passage duration tp (day)")  # Model Predictions: tp ~ 3.5 days
    dt_check <- fixed(0.1); label("Emergence-check / passage-boundary grid step (day)")  # Text S1 integration step dt (figures insensitive, <0.2% from 0.0005 to 0.1 day)
    ic_emerge <- fixed(0); label("Seed count for an infected-cell state at its emergence time (cells)")  # Methods p.8 writes Ti(wi)=1; all published figures match 0 (see vignette Errata)
    target0 <- fixed(1e6); label("Uninfected cells seeded at the start of every passage T0 (cells)")  # Fig 4: T0 = 10^6 cells
    virus0 <- fixed(5e5); label("Wild-type virions at the start of passage 1 V00 (virions)")  # Fig 4: V00 = 5e5 virions
  })

  model({
    # Time in days. Genomes indexed 0..3 (binary over n=2 resistance loci; bit=1 is a resistance mutation).

    # ---- recombination / mutation probability building blocks ----
    rl <- f_recombination_site * l_locus              # per-adjacent-locus crossover parameter (rho*l)
    pe_1 <- exp(-1 * rl) * cosh(1 * rl)   # even-crossover prob over 1 loci
    po_1 <- exp(-1 * rl) * sinh(1 * rl)   # odd-crossover prob over 1 loci
    pm_0 <- f_mutation_site^0 * (1 - f_mutation_site)^2        # mutation prob, 0 differing site(s)
    pm_1 <- f_mutation_site^1 * (1 - f_mutation_site)^1        # mutation prob, 1 differing site(s)
    pm_2 <- f_mutation_site^2 * (1 - f_mutation_site)^0        # mutation prob, 2 differing site(s)

    # ---- drug efficacy by mutation count (Fig 3 epistasis form) ----
    lf0 <- log(1 - efficacy_wildtype)
    lfn <- log(1 - efficacy_resistant)
    aepi <- (lfn - lf0 - 1 * epistasis_e) / 2   # per-mutation log-fitness increment
    eps_m0 <- 1 - exp(lf0 + 0 * aepi + 0 * epistasis_e)
    eps_m1 <- 1 - exp(lf0 + 1 * aepi + 0 * epistasis_e)
    eps_m2 <- 1 - exp(lf0 + 2 * aepi + 1 * epistasis_e)

    # ---- total infectious virions ----
    Vtot <- v_0_0 + v_0_1 + v_0_2 + v_0_3 + v_1_1 + v_1_2 + v_1_3 + v_2_2 + v_2_3 + v_3_3

    # ---- recombination fluxes into each genome k ----
    recflux_0 <- 1*v_0_0 + 0.5*v_0_1 + 0.5*v_0_2 + 0.5*pe_1*v_0_3 + 0.5*po_1*v_1_2
    recflux_1 <- 0.5*v_0_1 + 0.5*po_1*v_0_3 + 1*v_1_1 + 0.5*pe_1*v_1_2 + 0.5*v_1_3
    recflux_2 <- 0.5*v_0_2 + 0.5*po_1*v_0_3 + 0.5*pe_1*v_1_2 + 1*v_2_2 + 0.5*v_2_3
    recflux_3 <- 0.5*pe_1*v_0_3 + 0.5*po_1*v_1_2 + 0.5*v_1_3 + 0.5*v_2_3 + 1*v_3_3

    # ---- provirus formation weights g_i = sum_k P_ik * recflux_k ----
    g_0 <- pm_0*recflux_0 + pm_1*recflux_1 + pm_1*recflux_2 + pm_2*recflux_3
    g_1 <- pm_1*recflux_0 + pm_0*recflux_1 + pm_2*recflux_2 + pm_1*recflux_3
    g_2 <- pm_1*recflux_0 + pm_2*recflux_1 + pm_0*recflux_2 + pm_1*recflux_3
    g_3 <- pm_2*recflux_0 + pm_1*recflux_1 + pm_1*recflux_2 + pm_0*recflux_3

    # ---- within-passage clock (kpass = passage counter, moved only by replace()) ----
    tau <- t - (kpass - 1) * t_passage

    # ---- uninfected target cells (proliferate; infected by all virions) ----
    d/dt(target) <- (kprolif_target - kdeath_target) * target - kinfect * target * Vtot

    # ---- singly infected cells T_i (production gated by emergence latch rw_i<-0.5) ----
    d/dt(ti_0) <- (rw_0 < -0.5) * kinfect * target * g_0 - kdeath_infected * ti_0 - kinfect_super * ti_0 * Vtot
    d/dt(ti_1) <- (rw_1 < -0.5) * kinfect * target * g_1 - kdeath_infected * ti_1 - kinfect_super * ti_1 * Vtot
    d/dt(ti_2) <- (rw_2 < -0.5) * kinfect * target * g_2 - kdeath_infected * ti_2 - kinfect_super * ti_2 * Vtot
    d/dt(ti_3) <- (rw_3 < -0.5) * kinfect * target * g_3 - kdeath_infected * ti_3 - kinfect_super * ti_3 * Vtot

    # ---- doubly infected cells T_ij (i<=j; homozygous when i==j) ----
    d/dt(tij_0_0) <- (rw_0_0 < -0.5) * (kinfect_super * ti_0 * g_0) - kdeath_infected * tij_0_0
    d/dt(tij_0_1) <- (rw_0_1 < -0.5) * (kinfect_super * (ti_0 * g_1 + ti_1 * g_0)) - kdeath_infected * tij_0_1
    d/dt(tij_0_2) <- (rw_0_2 < -0.5) * (kinfect_super * (ti_0 * g_2 + ti_2 * g_0)) - kdeath_infected * tij_0_2
    d/dt(tij_0_3) <- (rw_0_3 < -0.5) * (kinfect_super * (ti_0 * g_3 + ti_3 * g_0)) - kdeath_infected * tij_0_3
    d/dt(tij_1_1) <- (rw_1_1 < -0.5) * (kinfect_super * ti_1 * g_1) - kdeath_infected * tij_1_1
    d/dt(tij_1_2) <- (rw_1_2 < -0.5) * (kinfect_super * (ti_1 * g_2 + ti_2 * g_1)) - kdeath_infected * tij_1_2
    d/dt(tij_1_3) <- (rw_1_3 < -0.5) * (kinfect_super * (ti_1 * g_3 + ti_3 * g_1)) - kdeath_infected * tij_1_3
    d/dt(tij_2_2) <- (rw_2_2 < -0.5) * (kinfect_super * ti_2 * g_2) - kdeath_infected * tij_2_2
    d/dt(tij_2_3) <- (rw_2_3 < -0.5) * (kinfect_super * (ti_2 * g_3 + ti_3 * g_2)) - kdeath_infected * tij_2_3
    d/dt(tij_3_3) <- (rw_3_3 < -0.5) * (kinfect_super * ti_3 * g_3) - kdeath_infected * tij_3_3

    # ---- infectious virions (homozygous v_ii and heterozygous v_ij) ----
    d/dt(v_0_0) <- (1 - eps_m0) * n_burst * kdeath_infected * (ti_0 + tij_0_0 + 0.25*(tij_0_1 + tij_0_2 + tij_0_3)) - kel_virus * v_0_0
    d/dt(v_0_1) <- (1 - 0.5*(eps_m0 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_0_1 - kel_virus * v_0_1
    d/dt(v_0_2) <- (1 - 0.5*(eps_m0 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_0_2 - kel_virus * v_0_2
    d/dt(v_0_3) <- (1 - 0.5*(eps_m0 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_0_3 - kel_virus * v_0_3
    d/dt(v_1_1) <- (1 - eps_m1) * n_burst * kdeath_infected * (ti_1 + tij_1_1 + 0.25*(tij_0_1 + tij_1_2 + tij_1_3)) - kel_virus * v_1_1
    d/dt(v_1_2) <- (1 - 0.5*(eps_m1 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_1_2 - kel_virus * v_1_2
    d/dt(v_1_3) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_1_3 - kel_virus * v_1_3
    d/dt(v_2_2) <- (1 - eps_m1) * n_burst * kdeath_infected * (ti_2 + tij_2_2 + 0.25*(tij_0_2 + tij_1_2 + tij_2_3)) - kel_virus * v_2_2
    d/dt(v_2_3) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_2_3 - kel_virus * v_2_3
    d/dt(v_3_3) <- (1 - eps_m2) * n_burst * kdeath_infected * (ti_3 + tij_3_3 + 0.25*(tij_0_3 + tij_1_3 + tij_2_3)) - kel_virus * v_3_3

    # ---- lumped non-infectious virions ----
    d/dt(v_noninf) <- n_burst * kdeath_infected * (eps_m0*(ti_0 + tij_0_0 + 0.25*(tij_0_1 + tij_0_2 + tij_0_3)) + 0.5*(eps_m0 + eps_m1)*0.5*tij_0_1 + 0.5*(eps_m0 + eps_m1)*0.5*tij_0_2 + 0.5*(eps_m0 + eps_m2)*0.5*tij_0_3 + eps_m1*(ti_1 + tij_1_1 + 0.25*(tij_0_1 + tij_1_2 + tij_1_3)) + 0.5*(eps_m1 + eps_m1)*0.5*tij_1_2 + 0.5*(eps_m1 + eps_m2)*0.5*tij_1_3 + eps_m1*(ti_2 + tij_2_2 + 0.25*(tij_0_2 + tij_1_2 + tij_2_3)) + 0.5*(eps_m1 + eps_m2)*0.5*tij_2_3 + eps_m2*(ti_3 + tij_3_3 + 0.25*(tij_0_3 + tij_1_3 + tij_2_3))) - kel_virus * v_noninf

    # ---- waiting-time integrals: singly infected (R_i, I_i), gated off once emerged ----
    d/dt(rw_0) <- (rw_0 > -0.5) * kinfect * target * g_0
    d/dt(iw_0) <- (rw_0 > -0.5) * exp(-rw_0)
    d/dt(rw_1) <- (rw_1 > -0.5) * kinfect * target * g_1
    d/dt(iw_1) <- (rw_1 > -0.5) * exp(-rw_1)
    d/dt(rw_2) <- (rw_2 > -0.5) * kinfect * target * g_2
    d/dt(iw_2) <- (rw_2 > -0.5) * exp(-rw_2)
    d/dt(rw_3) <- (rw_3 > -0.5) * kinfect * target * g_3
    d/dt(iw_3) <- (rw_3 > -0.5) * exp(-rw_3)

    # ---- waiting-time integrals: doubly infected ----
    d/dt(rw_0_0) <- (rw_0_0 > -0.5) * (kinfect_super * ti_0 * g_0)
    d/dt(iw_0_0) <- (rw_0_0 > -0.5) * exp(-rw_0_0)
    d/dt(rw_0_1) <- (rw_0_1 > -0.5) * (kinfect_super * (ti_0 * g_1 + ti_1 * g_0))
    d/dt(iw_0_1) <- (rw_0_1 > -0.5) * exp(-rw_0_1)
    d/dt(rw_0_2) <- (rw_0_2 > -0.5) * (kinfect_super * (ti_0 * g_2 + ti_2 * g_0))
    d/dt(iw_0_2) <- (rw_0_2 > -0.5) * exp(-rw_0_2)
    d/dt(rw_0_3) <- (rw_0_3 > -0.5) * (kinfect_super * (ti_0 * g_3 + ti_3 * g_0))
    d/dt(iw_0_3) <- (rw_0_3 > -0.5) * exp(-rw_0_3)
    d/dt(rw_1_1) <- (rw_1_1 > -0.5) * (kinfect_super * ti_1 * g_1)
    d/dt(iw_1_1) <- (rw_1_1 > -0.5) * exp(-rw_1_1)
    d/dt(rw_1_2) <- (rw_1_2 > -0.5) * (kinfect_super * (ti_1 * g_2 + ti_2 * g_1))
    d/dt(iw_1_2) <- (rw_1_2 > -0.5) * exp(-rw_1_2)
    d/dt(rw_1_3) <- (rw_1_3 > -0.5) * (kinfect_super * (ti_1 * g_3 + ti_3 * g_1))
    d/dt(iw_1_3) <- (rw_1_3 > -0.5) * exp(-rw_1_3)
    d/dt(rw_2_2) <- (rw_2_2 > -0.5) * (kinfect_super * ti_2 * g_2)
    d/dt(iw_2_2) <- (rw_2_2 > -0.5) * exp(-rw_2_2)
    d/dt(rw_2_3) <- (rw_2_3 > -0.5) * (kinfect_super * (ti_2 * g_3 + ti_3 * g_2))
    d/dt(iw_2_3) <- (rw_2_3 > -0.5) * exp(-rw_2_3)
    d/dt(rw_3_3) <- (rw_3_3 > -0.5) * (kinfect_super * ti_3 * g_3)
    d/dt(iw_3_3) <- (rw_3_3 > -0.5) * exp(-rw_3_3)

    # ---- passage boundary: reset target, cells, and unemerged waiting integrals ----
    if (t + 0.5 * dt_check >= kpass * t_passage) {
      replace(kpass + 1, kpass)
      replace(target0, target)
      if (ti_0 > 1e-6) { replace(0, ti_0) }
      if (ti_1 > 1e-6) { replace(0, ti_1) }
      if (ti_2 > 1e-6) { replace(0, ti_2) }
      if (ti_3 > 1e-6) { replace(0, ti_3) }
      if (tij_0_0 > 1e-6) { replace(0, tij_0_0) }
      if (tij_0_1 > 1e-6) { replace(0, tij_0_1) }
      if (tij_0_2 > 1e-6) { replace(0, tij_0_2) }
      if (tij_0_3 > 1e-6) { replace(0, tij_0_3) }
      if (tij_1_1 > 1e-6) { replace(0, tij_1_1) }
      if (tij_1_2 > 1e-6) { replace(0, tij_1_2) }
      if (tij_1_3 > 1e-6) { replace(0, tij_1_3) }
      if (tij_2_2 > 1e-6) { replace(0, tij_2_2) }
      if (tij_2_3 > 1e-6) { replace(0, tij_2_3) }
      if (tij_3_3 > 1e-6) { replace(0, tij_3_3) }
      if (rw_0 > 1e-9) { replace(0, rw_0); replace(0, iw_0) }
      if (rw_1 > 1e-9) { replace(0, rw_1); replace(0, iw_1) }
      if (rw_2 > 1e-9) { replace(0, rw_2); replace(0, iw_2) }
      if (rw_3 > 1e-9) { replace(0, rw_3); replace(0, iw_3) }
      if (rw_0_0 > 1e-9) { replace(0, rw_0_0); replace(0, iw_0_0) }
      if (rw_0_1 > 1e-9) { replace(0, rw_0_1); replace(0, iw_0_1) }
      if (rw_0_2 > 1e-9) { replace(0, rw_0_2); replace(0, iw_0_2) }
      if (rw_0_3 > 1e-9) { replace(0, rw_0_3); replace(0, iw_0_3) }
      if (rw_1_1 > 1e-9) { replace(0, rw_1_1); replace(0, iw_1_1) }
      if (rw_1_2 > 1e-9) { replace(0, rw_1_2); replace(0, iw_1_2) }
      if (rw_1_3 > 1e-9) { replace(0, rw_1_3); replace(0, iw_1_3) }
      if (rw_2_2 > 1e-9) { replace(0, rw_2_2); replace(0, iw_2_2) }
      if (rw_2_3 > 1e-9) { replace(0, rw_2_3); replace(0, iw_2_3) }
      if (rw_3_3 > 1e-9) { replace(0, rw_3_3); replace(0, iw_3_3) }
    }

    # ---- emergence latches (singly): emerge when exp(-R_i) <= r_i*(tau - I_i) ----
    if (rw_0 > -0.5 && exp(-rw_0) <= (kinfect * target * g_0) * (tau - iw_0)) { replace(-1, rw_0); replace(ic_emerge, ti_0) }
    if (rw_1 > -0.5 && exp(-rw_1) <= (kinfect * target * g_1) * (tau - iw_1)) { replace(-1, rw_1); replace(ic_emerge, ti_1) }
    if (rw_2 > -0.5 && exp(-rw_2) <= (kinfect * target * g_2) * (tau - iw_2)) { replace(-1, rw_2); replace(ic_emerge, ti_2) }
    if (rw_3 > -0.5 && exp(-rw_3) <= (kinfect * target * g_3) * (tau - iw_3)) { replace(-1, rw_3); replace(ic_emerge, ti_3) }

    # ---- emergence latches (doubly) ----
    if (rw_0_0 > -0.5 && exp(-rw_0_0) <= (kinfect_super * ti_0 * g_0) * (tau - iw_0_0)) { replace(-1, rw_0_0); replace(ic_emerge, tij_0_0) }
    if (rw_0_1 > -0.5 && exp(-rw_0_1) <= (kinfect_super * (ti_0 * g_1 + ti_1 * g_0)) * (tau - iw_0_1)) { replace(-1, rw_0_1); replace(ic_emerge, tij_0_1) }
    if (rw_0_2 > -0.5 && exp(-rw_0_2) <= (kinfect_super * (ti_0 * g_2 + ti_2 * g_0)) * (tau - iw_0_2)) { replace(-1, rw_0_2); replace(ic_emerge, tij_0_2) }
    if (rw_0_3 > -0.5 && exp(-rw_0_3) <= (kinfect_super * (ti_0 * g_3 + ti_3 * g_0)) * (tau - iw_0_3)) { replace(-1, rw_0_3); replace(ic_emerge, tij_0_3) }
    if (rw_1_1 > -0.5 && exp(-rw_1_1) <= (kinfect_super * ti_1 * g_1) * (tau - iw_1_1)) { replace(-1, rw_1_1); replace(ic_emerge, tij_1_1) }
    if (rw_1_2 > -0.5 && exp(-rw_1_2) <= (kinfect_super * (ti_1 * g_2 + ti_2 * g_1)) * (tau - iw_1_2)) { replace(-1, rw_1_2); replace(ic_emerge, tij_1_2) }
    if (rw_1_3 > -0.5 && exp(-rw_1_3) <= (kinfect_super * (ti_1 * g_3 + ti_3 * g_1)) * (tau - iw_1_3)) { replace(-1, rw_1_3); replace(ic_emerge, tij_1_3) }
    if (rw_2_2 > -0.5 && exp(-rw_2_2) <= (kinfect_super * ti_2 * g_2) * (tau - iw_2_2)) { replace(-1, rw_2_2); replace(ic_emerge, tij_2_2) }
    if (rw_2_3 > -0.5 && exp(-rw_2_3) <= (kinfect_super * (ti_2 * g_3 + ti_3 * g_2)) * (tau - iw_2_3)) { replace(-1, rw_2_3); replace(ic_emerge, tij_2_3) }
    if (rw_3_3 > -0.5 && exp(-rw_3_3) <= (kinfect_super * ti_3 * g_3) * (tau - iw_3_3)) { replace(-1, rw_3_3); replace(ic_emerge, tij_3_3) }

    # ---- counter state and initial conditions ----
    d/dt(kpass) <- 0
    kpass(0) <- 1  # 1-based passage counter (non-zero init keeps the dead-state check happy; moved only by replace())
    target(0) <- target0
    v_0_0(0) <- virus0

    # ---- outputs ----
    Vhom_m0 <- v_0_0
    Vhom_m1 <- v_1_1 + v_2_2
    Vhom_m2 <- v_3_3
    Tinf <- ti_0 + ti_1 + ti_2 + ti_3
    Vinf <- Vtot
    Tuninf <- target
    emerged_full <- (rw_3 < -0.5)   # 1 once the fully-resistant genome has emerged (time = W)
    emerged_m1 <- ((rw_1 < -0.5) + (rw_2 < -0.5)) > 0.5
    emerged_m2 <- ((rw_3 < -0.5)) > 0.5
  })
}
