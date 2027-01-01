# Generator for Arora 2009 HIV large-genetic-barrier resistance-emergence QSP models.
# Emits an explicit nlmixr2lib model .R file for a given genetic barrier n.
# States enumerated over 2^n genomes; faithful to Eqs (1)-(9) + Text S1 waiting-time.

## ---------------- genome combinatorics ----------------
.bits <- function(i, n) as.integer(intToBits(i))[seq_len(n)] # bit p (p=1..n), 1=mutation
popc <- function(i, n) sum(.bits(i, n))
hamm <- function(a, b, n) sum(.bits(a, n) != .bits(b, n))
diffsites <- function(j, h, n) which(.bits(j, n) != .bits(h, n)) # sorted ascending loci 1..n

# Recombinants of pair (j,h): list of list(k=<genome>, factors=<char vec of pe_/po_ symbols>).
# R_k(jh) = (0.5 if d>=1 else 1) * prod(factors).  factors picks pe_<gap>/po_<gap> by whether
# k agrees with the same parent as at the previous differing site.
recombinants <- function(j, h, n) {
  ds <- diffsites(j, h, n)
  d <- length(ds)
  bj <- .bits(j, n)
  bh <- .bits(h, n)
  if (d == 0) {
    return(list(list(k = j, half = FALSE, factors = character(0))))
  }
  out <- vector("list", 2^d)
  # choice vector over differing sites: 0 -> take j's allele, 1 -> take h's allele
  for (ci in 0:(2^d - 1)) {
    choice <- as.integer(intToBits(ci))[seq_len(d)] # parent per differing site: 0=j,1=h
    kbits <- bj
    for (m in seq_len(d)) {
      s <- ds[m]
      kbits[s] <- if (choice[m] == 0L) bj[s] else bh[s]
    }
    k <- sum(kbits * 2^(seq_len(n) - 1))
    factors <- character(0)
    if (d >= 2) {
      for (m in 2:d) {
        gap <- ds[m] - ds[m - 1]
        same <- choice[m] == choice[m - 1]
        factors <- c(factors, sprintf("%s_%d", if (same) "pe" else "po", gap))
      }
    }
    out[[ci + 1]] <- list(k = as.integer(k), half = TRUE, factors = factors)
  }
  out
}

# pretty number for emitted R code
numf <- function(x) format(x, scientific = FALSE, trim = TRUE)

## ---------------- compartmentData for every generated state ----------------
buildAroraCompartmentData <- function(n) {
  S <- 2^n - 1
  genomes <- 0:S
  gbits <- function(i) paste(rev(.bits(i, n)), collapse = "") # MSB-left binary label
  pairs <- do.call(rbind, lapply(genomes, function(i) cbind(i, genomes[genomes >= i])))
  L <- c("  compartmentData <- list(")
  entry <- function(name, analyte, units, specimen) {
    sprintf(
      "    %s = list(analyte = \"%s\", units = \"%s\", specimen = \"%s\", verified = TRUE)",
      name,
      analyte,
      units,
      specimen
    )
  }
  rows <- c(
    entry("target", "uninfected CD4+ target cells", "cells", "not applicable")
  )
  for (i in genomes) {
    rows <- c(
      rows,
      entry(
        sprintf("ti_%d", i),
        sprintf("cells singly infected by provirus genome %s", gbits(i)),
        "cells",
        "not applicable"
      )
    )
  }
  for (r in seq_len(nrow(pairs))) {
    a <- pairs[r, 1]
    b <- pairs[r, 2]
    rows <- c(
      rows,
      entry(
        sprintf("tij_%d_%d", a, b),
        sprintf("cells doubly infected by proviruses %s and %s", gbits(a), gbits(b)),
        "cells",
        "not applicable"
      )
    )
  }
  for (r in seq_len(nrow(pairs))) {
    a <- pairs[r, 1]
    b <- pairs[r, 2]
    lab <- if (a == b) {
      sprintf("infectious homozygous virions, genome %s", gbits(a))
    } else {
      sprintf("infectious heterozygous virions carrying genomes %s and %s", gbits(a), gbits(b))
    }
    rows <- c(rows, entry(sprintf("v_%d_%d", a, b), lab, "virions", "not applicable"))
  }
  rows <- c(rows, entry("v_noninf", "non-infectious virions (all genotypes, lumped)", "virions", "not applicable"))
  for (i in genomes) {
    rows <- c(
      rows,
      entry(
        sprintf("rw_%d", i),
        sprintf("cumulative formation-rate integral R for genome %s (waiting time)", gbits(i)),
        "unitless",
        "not applicable"
      ),
      entry(
        sprintf("iw_%d", i),
        sprintf("survival-weighted integral I for genome %s (waiting time)", gbits(i)),
        "unitless",
        "not applicable"
      )
    )
  }
  for (r in seq_len(nrow(pairs))) {
    a <- pairs[r, 1]
    b <- pairs[r, 2]
    rows <- c(
      rows,
      entry(
        sprintf("rw_%d_%d", a, b),
        sprintf("waiting-time integral R for the %s/%s doubly infected cell", gbits(a), gbits(b)),
        "unitless",
        "not applicable"
      ),
      entry(
        sprintf("iw_%d_%d", a, b),
        sprintf("waiting-time integral I for the %s/%s doubly infected cell", gbits(a), gbits(b)),
        "unitless",
        "not applicable"
      )
    )
  }
  rows <- c(rows, entry("kpass", "serial-passage counter (moved only by replace())", "unitless", "not applicable"))
  c(L, paste0(rows, c(rep(",", length(rows) - 1L), "")), "  )")
}

## ---------------- build model text for barrier n ----------------
buildArora <- function(n) {
  S <- 2^n - 1
  genomes <- 0:S
  pairs <- do.call(
    rbind,
    lapply(genomes, function(i) {
      j <- genomes[genomes >= i]
      cbind(i, j)
    })
  ) # i<=j unordered pairs (incl homozygous i==j)
  colnames(pairs) <- c("i", "j")
  npair <- nrow(pairs)
  mcount <- vapply(genomes, popc, integer(1), n = n)

  gi <- function(i) sprintf("g_%d", i)
  ti <- function(i) sprintf("ti_%d", i)
  rwi <- function(i) sprintf("rw_%d", i)
  iwi <- function(i) sprintf("iw_%d", i)
  tij <- function(i, j) sprintf("tij_%d_%d", i, j)
  vij <- function(i, j) sprintf("v_%d_%d", i, j)
  rwd <- function(i, j) sprintf("rw_%d_%d", i, j)
  iwd <- function(i, j) sprintf("iw_%d_%d", i, j)

  L <- character(0)
  add <- function(...) L[[length(L) + 1L]] <<- paste0(...)

  ## ---- precompute recombination fluxes recflux_k -------------------------
  # recflux_k = sum_{i<=j} R_k(ij) * v_i_j
  recflux_terms <- setNames(vector("list", length(genomes)), as.character(genomes))
  for (r in seq_len(npair)) {
    a <- pairs[r, "i"]
    b <- pairs[r, "j"]
    vsym <- vij(a, b)
    for (rc in recombinants(a, b, n)) {
      coef <- if (rc$half) "0.5" else "1"
      fac <- paste(c(coef, rc$factors), collapse = "*")
      term <- paste0(fac, "*", vsym)
      kk <- as.character(rc$k)
      recflux_terms[[kk]] <- c(recflux_terms[[kk]], term)
    }
  }

  ## ---- model() body ------------------------------------------------------
  add("  model({")
  add(
    "    # Time in days. Genomes indexed 0..",
    S,
    " (binary over n=",
    n,
    " resistance loci; bit=1 is a resistance mutation)."
  )
  add("")
  add("    # ---- recombination / mutation probability building blocks ----")
  add("    rl <- rho_recomb * l_locus              # per-adjacent-locus crossover parameter (rho*l)")
  for (g in 1:(n - 1)) {
    add(sprintf("    pe_%d <- exp(-%d * rl) * cosh(%d * rl)   # even-crossover prob over %d loci", g, g, g, g))
    add(sprintf("    po_%d <- exp(-%d * rl) * sinh(%d * rl)   # odd-crossover prob over %d loci", g, g, g, g))
  }
  for (u in 0:n) {
    add(sprintf(
      "    pm_%d <- mu_mut^%d * (1 - mu_mut)^%d        # mutation prob, %d differing site(s)",
      u,
      u,
      n - u,
      u
    ))
  }
  add("")
  add("    # ---- drug efficacy by mutation count (Fig 3 epistasis form) ----")
  add("    lf0 <- log(1 - efficacy_wildtype)")
  add("    lfn <- log(1 - efficacy_resistant)")
  add(sprintf(
    "    aepi <- (lfn - lf0 - %s * epistasis_e) / %d   # per-mutation log-fitness increment",
    numf(n * (n - 1) / 2),
    n
  ))
  for (m in 0:n) {
    add(sprintf("    eps_m%d <- 1 - exp(lf0 + %d * aepi + %s * epistasis_e)", m, m, numf(m * (m - 1) / 2)))
  }
  add("")
  add("    # ---- total infectious virions ----")
  vall <- vapply(seq_len(npair), function(r) vij(pairs[r, "i"], pairs[r, "j"]), character(1))
  add("    Vtot <- ", paste(vall, collapse = " + "))
  add("")
  add("    # ---- recombination fluxes into each genome k ----")
  for (k in genomes) {
    tt <- recflux_terms[[as.character(k)]]
    if (is.null(tt)) {
      tt <- "0"
    }
    add(sprintf("    recflux_%d <- %s", k, paste(tt, collapse = " + ")))
  }
  add("")
  add("    # ---- provirus formation weights g_i = sum_k P_ik * recflux_k ----")
  for (i in genomes) {
    terms <- vapply(genomes, function(k) sprintf("pm_%d*recflux_%d", hamm(i, k, n), k), character(1))
    add(sprintf("    %s <- %s", gi(i), paste(terms, collapse = " + ")))
  }
  add("")
  add("    # ---- within-passage clock (kpass = passage counter, moved only by replace()) ----")
  add("    tau <- t - (kpass - 1) * t_passage")
  add("")
  add("    # ---- uninfected target cells (proliferate; infected by all virions) ----")
  add("    d/dt(target) <- (kprolif_target - kdeath_target) * target - kinfect * target * Vtot")
  add("")
  add("    # ---- singly infected cells T_i (production gated by emergence latch rw_i<-0.5) ----")
  for (i in genomes) {
    em <- sprintf("(%s < -0.5)", rwi(i))
    add(sprintf(
      "    d/dt(%s) <- %s * kinfect * target * %s - kdeath_infected * %s - kinfect_super * %s * Vtot",
      ti(i),
      em,
      gi(i),
      ti(i),
      ti(i)
    ))
  }
  add("")
  add("    # ---- doubly infected cells T_ij (i<=j; homozygous when i==j) ----")
  for (r in seq_len(npair)) {
    a <- pairs[r, "i"]
    b <- pairs[r, "j"]
    em <- sprintf("(%s < -0.5)", rwd(a, b))
    if (a == b) {
      form <- sprintf("kinfect_super * %s * %s", ti(a), gi(a))
    } else {
      form <- sprintf("kinfect_super * (%s * %s + %s * %s)", ti(a), gi(b), ti(b), gi(a))
    }
    add(sprintf("    d/dt(%s) <- %s * (%s) - kdeath_infected * %s", tij(a, b), em, form, tij(a, b)))
  }
  add("")
  add("    # ---- infectious virions (homozygous v_ii and heterozygous v_ij) ----")
  # for each genome i, which doubly-infected cells contain i (for the 1/4 homozygous contribution)
  containing <- setNames(vector("list", length(genomes)), as.character(genomes))
  for (r in seq_len(npair)) {
    a <- pairs[r, "i"]
    b <- pairs[r, "j"]
    if (a != b) {
      containing[[as.character(a)]] <- c(containing[[as.character(a)]], tij(a, b))
      containing[[as.character(b)]] <- c(containing[[as.character(b)]], tij(a, b))
    }
  }
  for (r in seq_len(npair)) {
    a <- pairs[r, "i"]
    b <- pairs[r, "j"]
    if (a == b) {
      het <- containing[[as.character(a)]]
      hetstr <- if (length(het)) paste0(" + 0.25*(", paste(het, collapse = " + "), ")") else ""
      prod <- sprintf("n_burst * kdeath_infected * (%s + %s%s)", ti(a), tij(a, a), hetstr)
      add(sprintf("    d/dt(%s) <- (1 - eps_m%d) * %s - kel_virus * %s", vij(a, b), mcount[a + 1], prod, vij(a, b)))
    } else {
      prod <- sprintf("0.5 * n_burst * kdeath_infected * %s", tij(a, b))
      add(sprintf(
        "    d/dt(%s) <- (1 - 0.5*(eps_m%d + eps_m%d)) * %s - kel_virus * %s",
        vij(a, b),
        mcount[a + 1],
        mcount[b + 1],
        prod,
        vij(a, b)
      ))
    }
  }
  add("")
  add("    # ---- lumped non-infectious virions ----")
  noninf <- character(0)
  for (r in seq_len(npair)) {
    a <- pairs[r, "i"]
    b <- pairs[r, "j"]
    if (a == b) {
      het <- containing[[as.character(a)]]
      hetstr <- if (length(het)) paste0(" + 0.25*(", paste(het, collapse = " + "), ")") else ""
      noninf <- c(noninf, sprintf("eps_m%d*(%s + %s%s)", mcount[a + 1], ti(a), tij(a, a), hetstr))
    } else {
      noninf <- c(noninf, sprintf("0.5*(eps_m%d + eps_m%d)*0.5*%s", mcount[a + 1], mcount[b + 1], tij(a, b)))
    }
  }
  add(
    "    d/dt(v_noninf) <- n_burst * kdeath_infected * (",
    paste(noninf, collapse = " + "),
    ") - kel_virus * v_noninf"
  )
  add("")
  add("    # ---- waiting-time integrals: singly infected (R_i, I_i), gated off once emerged ----")
  for (i in genomes) {
    act <- sprintf("(%s > -0.5)", rwi(i))
    add(sprintf("    d/dt(%s) <- %s * kinfect * target * %s", rwi(i), act, gi(i)))
    add(sprintf("    d/dt(%s) <- %s * exp(-%s)", iwi(i), act, rwi(i)))
  }
  add("")
  add("    # ---- waiting-time integrals: doubly infected ----")
  for (r in seq_len(npair)) {
    a <- pairs[r, "i"]
    b <- pairs[r, "j"]
    act <- sprintf("(%s > -0.5)", rwd(a, b))
    if (a == b) {
      form <- sprintf("kinfect_super * %s * %s", ti(a), gi(a))
    } else {
      form <- sprintf("kinfect_super * (%s * %s + %s * %s)", ti(a), gi(b), ti(b), gi(a))
    }
    add(sprintf("    d/dt(%s) <- %s * (%s)", rwd(a, b), act, form))
    add(sprintf("    d/dt(%s) <- %s * exp(-%s)", iwd(a, b), act, rwd(a, b)))
  }
  add("")
  add("    # ---- passage boundary: reset target, cells, and unemerged waiting integrals ----")
  # Each replace() is a modelled event (counts against maxExtra), so guard every
  # reset to fire only for a state that is actually non-negligible: dormant cells
  # and waiting-time integrals are already ~0, and emerged genomes (rw = -1) must
  # not be reset. This keeps the per-passage event count to the active frontier.
  # Emitted BEFORE the emergence latches so that if a genome emerges exactly on a
  # passage-boundary record its latch replace(-1, rw) is the last writer and wins.
  add("    if (t + 0.5 * dt_check >= kpass * t_passage) {")
  add("      replace(kpass + 1, kpass)")
  add("      replace(target0, target)")
  for (i in genomes) {
    add(sprintf("      if (%s > 1e-6) { replace(0, %s) }", ti(i), ti(i)))
  }
  for (r in seq_len(npair)) {
    a <- pairs[r, "i"]
    b <- pairs[r, "j"]
    add(sprintf("      if (%s > 1e-6) { replace(0, %s) }", tij(a, b), tij(a, b)))
  }
  for (i in genomes) {
    add(sprintf("      if (%s > 1e-9) { replace(0, %s); replace(0, %s) }", rwi(i), rwi(i), iwi(i)))
  }
  for (r in seq_len(npair)) {
    a <- pairs[r, "i"]
    b <- pairs[r, "j"]
    add(sprintf("      if (%s > 1e-9) { replace(0, %s); replace(0, %s) }", rwd(a, b), rwd(a, b), iwd(a, b)))
  }
  add("    }")
  add("")
  add("    # ---- emergence latches (singly): emerge when exp(-R_i) <= r_i*(tau - I_i) ----")
  for (i in genomes) {
    ri <- sprintf("kinfect * target * %s", gi(i))
    add(sprintf(
      "    if (%s > -0.5 && exp(-%s) <= (%s) * (tau - %s)) { replace(-1, %s); replace(ic_emerge, %s) }",
      rwi(i),
      rwi(i),
      ri,
      iwi(i),
      rwi(i),
      ti(i)
    ))
  }
  add("")
  add("    # ---- emergence latches (doubly) ----")
  for (r in seq_len(npair)) {
    a <- pairs[r, "i"]
    b <- pairs[r, "j"]
    if (a == b) {
      rr <- sprintf("kinfect_super * %s * %s", ti(a), gi(a))
    } else {
      rr <- sprintf("kinfect_super * (%s * %s + %s * %s)", ti(a), gi(b), ti(b), gi(a))
    }
    add(sprintf(
      "    if (%s > -0.5 && exp(-%s) <= (%s) * (tau - %s)) { replace(-1, %s); replace(ic_emerge, %s) }",
      rwd(a, b),
      rwd(a, b),
      rr,
      iwd(a, b),
      rwd(a, b),
      tij(a, b)
    ))
  }
  add("")
  add("    # ---- counter state and initial conditions ----")
  add("    d/dt(kpass) <- 0")
  add(
    "    kpass(0) <- 1  # 1-based passage counter (non-zero init keeps the dead-state check happy; moved only by replace())"
  )
  add("    target(0) <- target0")
  add(sprintf("    %s(0) <- virus0", vij(0, 0)))
  add("")
  add("    # ---- outputs ----")
  # homozygous infectious virions by mutation count (Fig 4B), total infected, resistant emergence
  for (m in 0:n) {
    homs <- genomes[mcount == m]
    vs <- vapply(homs, function(i) vij(i, i), character(1))
    add(sprintf("    Vhom_m%d <- %s", m, paste(vs, collapse = " + ")))
  }
  tis <- vapply(genomes, ti, character(1))
  add("    Tinf <- ", paste(tis, collapse = " + "))
  add("    Vinf <- Vtot")
  add("    Tuninf <- target")
  add(sprintf("    emerged_full <- (%s < -0.5)   # 1 once the fully-resistant genome has emerged (time = W)", rwi(S)))
  # per-mutation-level emergence indicators (1 once any genome with m mutations has emerged)
  for (m in 1:n) {
    gl <- genomes[mcount == m]
    ind <- paste(sprintf("(%s < -0.5)", vapply(gl, rwi, character(1))), collapse = " + ")
    add(sprintf("    emerged_m%d <- (%s) > 0.5", m, ind))
  }
  add("  })")

  ## ---- ini() block -------------------------------------------------------
  ini <- c(
    "  ini({",
    "    kprolif_target <- fixed(0.624); label('Uninfected-cell proliferation rate lambda (1/day)')  # Methods 'Model Parameters': lambda = 0.624 day^-1",
    "    kdeath_target <- fixed(0.018); label('Uninfected-cell death rate dT (1/day)')  # Methods: dT = 0.018 day^-1",
    "    kdeath_infected <- fixed(1.44); label('Infected-cell death rate delta (1/day)')  # Methods: delta = 1.44 day^-1",
    "    n_burst <- fixed(1000); label('Viral burst size N (virions/cell)')  # Methods: burst size = 10^3",
    "    kel_virus <- fixed(0.35); label('Free-virion clearance rate c (1/day)')  # Methods: c = 0.35 day^-1",
    "    kinfect <- fixed(1e-8); label('Infection rate constant of uninfected cells k0 (1/day)')  # Methods: k0 = 10^-8 day^-1",
    "    kinfect_super <- fixed(0.7e-8); label('Superinfection rate constant of singly infected cells k1 (1/day)')  # Methods: k1 = 0.7*k0",
    "    mu_mut <- fixed(3e-5); label('Point-mutation rate per site per replication mu (fraction)')  # Methods: mu = 3e-5 per site per replication",
    "    rho_recomb <- fixed(8.3e-4); label('Recombination (crossover) rate per nucleotide per replication rho (fraction)')  # Methods: rho = 8.3e-4 crossovers per site per replication",
    sprintf(
      "    l_locus <- fixed(100); label('Separation between adjacent resistance loci l, in nucleotides (unitless)')  # Figs 3-5: l = 100 nucleotides"
    ),
    "    efficacy_wildtype <- fixed(0.85); label('Drug efficacy against wild type eps0 (fraction)')  # Fig 3: eps0 = 0.85 (400 nM tipranavir)",
    "    efficacy_resistant <- fixed(0.25); label('Drug efficacy against the n-mutation strain epsn (fraction)')  # Fig 3: epsn = 0.25",
    "    epistasis_e <- fixed(0); label('Epistasis E between resistance loci, in log-fitness units (unitless)')  # Figs 4-5A: E = 0",
    "    t_passage <- fixed(3.5); label('Serial-passage duration tp (day)')  # Model Predictions: tp ~ 3.5 days",
    "    dt_check <- fixed(0.1); label('Emergence-check / passage-boundary grid step (day)')  # Text S1 integration step dt (figures insensitive, <0.2% from 0.0005 to 0.1 day)",
    "    ic_emerge <- fixed(0); label('Seed count for an infected-cell state at its emergence time (cells)')  # Methods p.8 writes Ti(wi)=1; all published figures match 0 (see vignette Errata)",
    "    target0 <- fixed(1e6); label('Uninfected cells seeded at the start of every passage T0 (cells)')  # Fig 4: T0 = 10^6 cells",
    "    virus0 <- fixed(5e5); label('Wild-type virions at the start of passage 1 V00 (virions)')  # Fig 4: V00 = 5e5 virions",
    "  })"
  )

  c(ini, "", L)
}
