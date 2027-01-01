source("/tmp/arora_work/gen.R")

buildAroraFile <- function(n) {
  S <- 2^n - 1
  fn <- sprintf("Arora_2009_tipranavir_n%d_qsp", n)
  body <- buildArora(n)
  nstate <- {
    npair <- (2^n) * (2^n + 1) / 2
    1 + (2^n) + npair + npair + 1 + 2 * (2^n) + 2 * npair + 1
  }
  desc <- sprintf(
    paste0(
      "QSP. Deterministic HIV-1 viral-dynamics and resistance-evolution model for a protease ",
      "inhibitor with a genetic barrier of n = %d resistance mutations (Arora 2009), applied to ",
      "tipranavir in-vitro serial-passage experiments. All 2^%d = %d viral genomes (each a binary ",
      "string over %d resistance loci), their singly- and doubly-infected host cells and homozygous/",
      "heterozygous virions are enumerated explicitly (Eqs 1-9), with mutation and recombination ",
      "between loci setting the reverse-transcription probabilities. The paper's defining mechanism ",
      "is the expected waiting time for the first stochastic appearance of each genome: a Heaviside ",
      "gate turns on production of an infected-cell state only once the running waiting-time estimate ",
      "(continuous ODE form of Text S1; emergence when exp(-R_i) <= r_i*(tau - I_i)) drops below the ",
      "within-passage elapsed time, and the estimate is reset for unemerged genomes at each 3.5-day ",
      "passage. W, the waiting time for the fully-resistant genome, is output as emerged_full. ",
      "Simulation only (no residual error, no between-subject variability). Solve with ",
      "rxSolve(..., method = 'dop853') over a dense time grid (dt_check day) so the emergence and ",
      "passage-reset checkpoints fire; the n = %d model has %d ODE states."
    ),
    n,
    n,
    2^n,
    n,
    n,
    nstate
  )

  ref <- paste(
    sprintf("  reference <- paste("),
    "    \"Arora P, Dixit NM. (2009). Timing the emergence of resistance to\",",
    "    \"anti-HIV drugs with large genetic barriers. PLoS Comput Biol\",",
    "    \"5(3):e1000305. doi:10.1371/journal.pcbi.1000305.\",",
    "    sep = \" \"",
    "  )",
    sep = "\n"
  )

  cmt_pat <- "^(target|ti_[0-9]+|tij_[0-9]+_[0-9]+|v_[0-9]+_[0-9]+|v_noninf|rw_[0-9]+(_[0-9]+)?|iw_[0-9]+(_[0-9]+)?|kpass)$"

  psp <- c(
    "  paper_specific_parameters <- c(",
    "    \"kprolif_target\", \"kdeath_target\", \"kdeath_infected\", \"kinfect\",",
    "    \"kinfect_super\", \"mu_mut\", \"rho_recomb\", \"l_locus\",",
    "    \"efficacy_wildtype\", \"efficacy_resistant\", \"epistasis_e\", \"t_passage\",",
    "    \"dt_check\", \"ic_emerge\", \"target0\", \"virus0\"",
    "  )"
  )

  hdr <- c(
    sprintf("%s <- function() {", fn),
    sprintf("  description <- %s", deparse(desc, width.cutoff = 500L)[1]),
    ref,
    sprintf("  vignette <- \"Arora_2009_hiv_resistance\""),
    "  # Every host-cell, virion and waiting-time state is a generated, per-genome",
    "  # mechanistic compartment with no canonical analogue; kpass is the passage counter.",
    sprintf("  paper_specific_compartment_pattern <- \"%s\"", cmt_pat),
    psp,
    "  units <- list(",
    "    time = \"day\",",
    "    dosing = \"virions\",",
    "    concentration = \"cells for target/ti_*/tij_* states; virions for v_* states; dimensionless for rw_*/iw_* waiting-time integrals\"",
    "  )",
    buildAroraCompartmentData(n),
    "  population <- list(",
    "    species = \"in vitro (HIV-1 serial passage)\",",
    "    disease_state = \"In-vitro serial-passage selection of HIV-1 under a protease inhibitor; parameters from the tipranavir experiments of Doyon 2005 and standard HIV viral-dynamics studies.\",",
    "    dose_range = \"Not applicable (virions carried forward between passages; no exogenous drug dosing event -- efficacy enters through the fixed eps0/epsn/E profile).\",",
    "    regions = \"Not applicable (in-vitro model; no fitted subject-level data).\",",
    sprintf(
      "    notes = \"Genetic barrier n = %d. No parameters were estimated here: every value is a fixed literature constant (Arora 2009 Methods). The packaged barriers n = 2..5 use the number-of-mutations efficacy profile of Fig 3; the n = 6 tipranavir parameterization (Tables S1-S2, per-genome IC50 and escalating drug concentrations) reproduces Fig 6 but is not packaged for ODE-compile cost.\"",
      n
    ),
    "  )",
    ""
  )

  out <- c(hdr, body, "}")
  out
}

writeAroraFile <- function(n, dir) {
  f <- file.path(dir, sprintf("Arora_2009_tipranavir_n%d_qsp.R", n))
  writeLines(buildAroraFile(n), f)
  f
}
