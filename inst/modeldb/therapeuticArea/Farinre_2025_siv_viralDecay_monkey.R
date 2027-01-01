Farinre_2025_siv_viralDecay_monkey <- function() {
  description <- paste(
    "Preclinical (rhesus macaque). Biphasic exponential nonlinear mixed-effects",
    "model of plasma SIVmac251 RNA viral-load decay following antiretroviral",
    "therapy (ART: TDF + FTC + DTG) initiation in infant rhesus macaques",
    "(n = 19 modeled of 21 enrolled; 468 observations from ART start through",
    "day 336, left-censored at 60 copies/mL), with additive treatment effects",
    "of a four-antibody SIV Env rhesus IgG1 monoclonal antibody cocktail",
    "(ITS09.01-LS, ITS102.01-LS, ITS103.01-LS, ITS113.01-LS; 20 mg/kg SC each)",
    "and the IL-15 superagonist N-803 (nogapendekin alfa inbakicept; 0.1 mg/kg",
    "SC single dose). Algebraic (no ODE); time is days since ART initiation.",
    "SIV RhmAbs accelerate first-phase viral decay (+0.65 /day), whereas adding",
    "N-803 slows both first-phase (-0.79 /day) and second-phase (-0.031 /day)",
    "decay. Fixed effects come from Table 2 (best of 100 SAEM realizations in",
    "Monolix 2023R1); normal IIV SDs on log10(V0), log10(A), and b1 (no IIV on",
    "b2) and constant additive residual error SD on log10 viral load come from",
    "the authors' published Monolix output (github.com/annehebert/ViralDecayFits).",
    sep = " "
  )
  reference <- paste(
    "Farinre O, Anaya T, King AC, Endrias K, Hebert AH, Hill AL, Jean S,",
    "Wood JS, Ehnert S, Liang S, Laird GM, Mason RD, Roederer M, Safrit JT,",
    "Mavigner M, Chahroudi A. (2025). SIV Env RhmAbs + N-803 at ART initiation",
    "prolongs viral decay without disrupting reservoir establishment in",
    "SIV-infected infant macaques. PLoS Pathog 21(1):e1012863.",
    "doi:10.1371/journal.ppat.1012863.",
    sep = " "
  )
  vignette <- "Farinre_2025_siv_viralDecay_monkey"
  units <- list(
    time = "day",
    dosing = "none",
    concentration = "log10 copies/mL"
  )

  covariateData <- list(
    CONMED_SIVRHMABS = list(
      description = paste(
        "Indicator for coadministration of the four-antibody SIV Env rhesus",
        "IgG1 monoclonal antibody cocktail (ITS09.01-LS, ITS102.01-LS,",
        "ITS103.01-LS, ITS113.01-LS; 20 mg/kg SC each) at ART initiation:",
        "1 = received SIV RhmAbs, 0 = ART only."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Time-fixed per subject. Additive effect on first-phase decay rate b1",
        "(+0.65 /day, p < 0.001); no statistically significant effect on",
        "second-phase decay rate b2 (p > 0.05, excluded in stepwise covariate",
        "modeling). Active in both the ART + SIV RhmAbs arm (n = 7) and the",
        "ART + SIV RhmAbs + N-803 arm (n = 5)."
      ),
      source_name = "RhmAbs (i_RhmAbs,j in Eq. 2)"
    ),
    CONMED_NOGAPENDEKIN = list(
      description = paste(
        "Indicator for coadministration of the IL-15 superagonist N-803",
        "(nogapendekin alfa inbakicept; 0.1 mg/kg SC single dose) at ART",
        "initiation: 1 = received N-803 (with ART + SIV RhmAbs), 0 = no N-803."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Time-fixed per subject. Additive shifts on both first-phase decay",
        "rate b1 (-0.79 /day, p < 0.001) and second-phase decay rate b2",
        "(-0.031 /day, p = 0.001). In this study N-803 was only administered",
        "together with ART + SIV RhmAbs (Group 3, n = 5 modeled after 2 early",
        "euthanasias due to adverse events; S2 Table), so setting",
        "CONMED_NOGAPENDEKIN = 1 with CONMED_SIVRHMABS = 1 reproduces Group 3."
      ),
      source_name = "N803 (i_N803,j in Eq. 2)"
    )
  )

  paper_specific_parameters <- c(
    "kdecay_fast",
    "log10a",
    "log10v0"
  )

  population <- list(
    species = "rhesus macaque (infant, Indian-origin)",
    n_subjects = 19L,
    n_studies = 1L,
    n_observations = 468L,
    age_range = "4-8 weeks at SIVmac251 infection; ART initiated 7-17 days post-infection",
    age_median = "4 weeks at SIVmac251 infection (15 of 19 modeled infants)",
    weight_range = "not reported",
    sex_female_pct = 42.1,
    disease_state = paste(
      "Acute oral SIVmac251 infection in Mamu-B*08- and B*17-negative infant",
      "rhesus macaques (5/19 Mamu-A*01-positive); pre-ART peak plasma viral",
      "load 1.83e4 to 6.25e8 SIV RNA copies/mL (S1 Table)"
    ),
    dose_range = paste(
      "ART backbone (all groups, QD SC): TDF 5.1 mg/kg + FTC 40 mg/kg +",
      "DTG 2.5 mg/kg; SIV RhmAbs (Groups 2-3, single SC dose): 20 mg/kg each",
      "of ITS09.01-LS, ITS102.01-LS, ITS103.01-LS, ITS113.01-LS (80 mg/kg",
      "total); N-803 (Group 3, single SC dose): 0.1 mg/kg"
    ),
    regions = "United States (Emory National Primate Research Center)",
    notes = paste(
      "Twenty-one infant rhesus macaques were enrolled across three arms",
      "(n = 7 per arm): ART only (Group 1, n = 7), ART + SIV RhmAbs (Group 2,",
      "n = 7), and ART + SIV RhmAbs + N-803 (Group 3, n = 7 enrolled; 2",
      "animals ROq22 and RBr22 were euthanized on days 1-3 due to severe",
      "adverse events, leaving n = 5 modeled in Group 3 and N = 19 total).",
      "Baseline characteristics in S1 Table (8 females, 11 males); adverse",
      "events in S2 Table. Longitudinal plasma SIV RNA (468 observations from",
      "ART initiation through day 336, LLOQ = 60 copies/mL) was fit in",
      "Monolix 2023R1 (SAEM)."
    )
  )

  ini({
    # Fixed effects from Farinre et al. (2025) Table 2 (lowest log-likelihood
    # of 100 SAEM realizations in Monolix 2023R1 / Rsmlx).
    log10v0 <- 6.9
    label("Pre-treatment plasma SIV RNA viral load on log10 scale (log10 copies/mL)") # Table 2, row 'Pre-treatment viral load' log10(V0) = 6.9 [6.5, 7.3]

    log10a <- -4.4
    label("Proportion of infected cells in long-lived state on log10 scale (unitless)") # Table 2, row 'Proportion of infected cells in long-lived state' log10(A) = -4.4 [-5.0, -3.9]

    kdecay_fast <- 0.72
    label("First-phase viral decay rate constant on ART alone (1/day)") # Table 2, row 'First phase decay rate' b1 (ART) = 0.72 [0.68, 0.77] /day

    cov_conmed_sivrhmabs_kdecay_fast <- 0.65
    label("Additive shift in first-phase viral decay rate b1 with SIV Env RhmAbs (1/day)") # Table 2, row 'First phase decay rate' SIV RhmAbs treatment effect = 0.65 [0.59, 0.71] /day (p < 0.001)

    cov_conmed_nogapendekin_kdecay_fast <- -0.79
    label("Additive shift in first-phase viral decay rate b1 with N-803 (1/day)") # Table 2, row 'First phase decay rate' N-803 treatment effect = -0.79 [-0.85, -0.74] /day (p < 0.001)

    kdecay_slow <- 0.064
    label("Second-phase viral decay rate constant on ART alone (1/day)") # Table 2, row 'Second phase decay rate' b2 (ART) = 0.064 [0.046, 0.082] /day

    cov_conmed_nogapendekin_kdecay_slow <- -0.031
    label("Additive shift in second-phase viral decay rate b2 with N-803 (1/day)") # Table 2, row 'Second phase decay rate' N-803 treatment effect = -0.031 [-0.050, -0.012] /day (p = 0.001)

    # Inter-individual variability (additive normal random effects per Eq. 2
    # and PAVE_biphasic_decay_final.mlxtran). Table 2 does not tabulate IIV;
    # SDs are taken from the authors' published Monolix output cited in Methods
    # (github.com/annehebert/ViralDecayFits, PAVE_biphasic_decay_final/
    # populationParameters.txt) and squared to variances for ini(). No random
    # effect on b2 (dropped during model selection because delta BIC < 2).
    etalog10v0 ~ 0.823106^2 # Authors' GitHub PAVE_biphasic_decay_final/populationParameters.txt: omega_x0 = 0.823106 (normal SD, RSE 19.9%)
    etalog10a ~ 0.768404^2 # Authors' GitHub PAVE_biphasic_decay_final/populationParameters.txt: omega_a = 0.768404 (normal SD, RSE 28.6%)
    etakdecay_fast ~ 0.059973^2 # Authors' GitHub PAVE_biphasic_decay_final/populationParameters.txt: omega_b1 = 0.059973 (normal SD, RSE 73.7%)

    # Constant additive residual error SD on log10 plasma SIV RNA viral load
    # (PAVE_biphasic_decay_final.mlxtran: errorModel = constant(a_)).
    addSd <- 0.642860
    label("Additive residual error SD on log10 plasma SIV RNA viral load (log10 copies/mL)") # Authors' GitHub PAVE_biphasic_decay_final/populationParameters.txt: a_ = 0.642860 (RSE 8.57%)
  })

  model({
    # Individual parameters (Eq. 2; normal random effects on log10(V0),
    # log10(A), and b1; no random effect on b2).
    log10v0_i <- log10v0 + etalog10v0
    log10a_i <- log10a + etalog10a
    kdecay_fast_i <- kdecay_fast +
      cov_conmed_sivrhmabs_kdecay_fast * CONMED_SIVRHMABS +
      cov_conmed_nogapendekin_kdecay_fast * CONMED_NOGAPENDEKIN +
      etakdecay_fast
    kdecay_slow_i <- kdecay_slow + cov_conmed_nogapendekin_kdecay_slow * CONMED_NOGAPENDEKIN

    # Biphasic exponential decay of plasma SIV RNA viral load (Eq. 1 and
    # exp_decay_model.txt; time is days since ART initiation, matching b1 and
    # b2 in 1/day).
    frac_long <- 10^log10a_i
    log10_viral_load <- log10v0_i +
      log10((1 - frac_long) * exp(-kdecay_fast_i * time) + frac_long * exp(-kdecay_slow_i * time))

    log10_viral_load ~ add(addSd)
  })
}
