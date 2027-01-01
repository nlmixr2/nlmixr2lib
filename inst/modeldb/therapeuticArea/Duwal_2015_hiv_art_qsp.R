Duwal_2015_hiv_art_qsp <- function() {
  description <- paste(
    "QSP. Coarse-grained stochastic within-host model of HIV-1 viral load and",
    "drug resistance under antiretroviral therapy (Duwal 2015), parameterised",
    "for treatment-naive adults in South Africa. The lumped chemical master",
    "equation dp/dt = L_a p is solved directly: four viral strains (wild type",
    "WT, R1 resistant to first-line therapy, R2 resistant to second-line",
    "therapy, HR resistant to both) each sit in one of four lumped copy-number",
    "levels (0 absent, l < 50, m 50-4000, h > 4000 copies/mL), giving 4^4 = 256",
    "viral states plus an absorbing patient-death state. The 257 ODE states",
    "s_<WT><R1><R2><HR> (letters 0/l/m/h) and s_death carry state-occupancy",
    "probabilities; the default initial state is s_h000 = 1 (treatment naive,",
    "high wild-type load); another start is set with rxSolve(inits = ...), and",
    "s_0000 = 1 (no virus, natural death only) is the uninfected reference.",
    "Within each strain, viral growth (l -> m, m -> h) is",
    "scaled by (1 - eta) for the strain's susceptibility to the current regimen",
    "and decay (m -> l, h -> m) is treatment-independent; a strain at m or h",
    "seeds an absent neighbouring strain at level l (WT <-> R1, WT <-> R2,",
    "R1 <-> HR, R2 <-> HR) at a mutation propensity also scaled by (1 - eta) of",
    "the source strain. Patient death has a propensity set by the highest",
    "copy-number level present. Treatment enters through two time-varying",
    "indicators: TRT_EFV_HAART (first-line efavirenz + zidovudine +",
    "lamivudine, a1, active on WT and R2) and TRT_LPVR_HAART (second-line",
    "ritonavir-boosted lopinavir + NRTI backbone, a2, active on WT and R1);",
    "both 0 is no treatment. Outputs are the probabilities of undetectable",
    "(<= 50), intermediate (50-4000) and high (> 4000 copies/mL) total viral",
    "load and of death, the expected HIV-1 incidence rate in partners per",
    "survivor, and integrals for the paper's outcome measures: life-time lost,",
    "onward transmissions, discounted productivity-loss days and discounted",
    "person-days on each regimen (multiplying the last three by the daily GDP",
    "and the daily regimen prices of Table 2 gives the expected discounted",
    "state and treatment costs).",
    "Deterministic: no between-subject variability and no residual error. The",
    "optimal-control strategies of the paper are event schedules of the",
    "treatment indicators, not part of the model.",
    sep = " "
  )
  reference <- paste(
    "Duwal S, Winkelmann S, Schutte C, von Kleist M.",
    "Optimal Treatment Strategies in the Context of 'Treatment for Prevention'",
    "against HIV-1 in Resource-Poor Settings.",
    "PLoS Comput Biol. 2015;11(4):e1004200. doi:10.1371/journal.pcbi.1004200.",
    "PMCID: PMC4423987. Open access under CC BY 4.0.",
    "Generator from Eqs 4-12 and Figure 1; parameter values from Table 1",
    "(viral dynamics, death propensities, incidence rates) and Table 2",
    "(productivity-loss weights and discount rate); incidence rates derived in",
    "S5 Text.",
    sep = " "
  )
  vignette <- "Duwal_2015_hiv_art"

  # The 256 lumped viral states s_<WT><R1><R2><HR> and the death state are
  # state-occupancy probabilities of a Markov jump process (same family as
  # the s_* states of Lin_2024_TB_multistate.R). The cum_* states are
  # integrals that the paper's outcome measures (Eqs 15, 32, 33) are built on.
  paper_specific_compartments <- c(
    paste0(
      "s_",
      do.call(
        paste0,
        expand.grid(c("0", "l", "m", "h"), c("0", "l", "m", "h"), c("0", "l", "m", "h"), c("0", "l", "m", "h"))
      )
    ),
    "s_death",
    "cum_prob_death",
    "cum_ir_alive",
    "cum_ploss_disc",
    "cum_line1_disc",
    "cum_line2_disc"
  )
  paper_specific_parameters <- c(
    "kgrow_low",
    "kgrow_med",
    "kdecay_med",
    "kdecay_high",
    "kmort_low",
    "kmort_med",
    "kmort_high",
    "kmut_r1",
    "kmut_r2",
    "eff_line1",
    "eff_line2",
    "ir_low",
    "ir_med",
    "ir_high",
    "ploss_low",
    "ploss_med",
    "ploss_high",
    "ploss_death",
    "kdisc"
  )

  units <- list(
    time = "day",
    dosing = "n/a (no drug-dosing events; treatment enters through the time-varying indicators TRT_EFV_HAART and TRT_LPVR_HAART)",
    concentration = "probability (state-occupancy probabilities of the lumped viral states and of death)"
  )

  covariateData <- list(
    TRT_EFV_HAART = list(
      description = "Indicator that first-line therapy a1 (efavirenz + zidovudine + lamivudine) is being given at this time",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (first-line therapy not being given)",
      notes = "Time-varying; switched by the event table to encode a treatment strategy (for example 1 for days 0-14 then 0 for the pro-active strategy). Sets eta(a1, WT) = eta(a1, R2) = eff_line1; R1 and HR are resistant (eta = 0). Mutually exclusive with TRT_LPVR_HAART; both 0 = no treatment (a_0).",
      source_name = "a1 (action / treatment line 1)"
    ),
    TRT_LPVR_HAART = list(
      description = "Indicator that second-line therapy a2 (ritonavir-boosted lopinavir + NRTI backbone) is being given at this time",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (second-line therapy not being given)",
      notes = "Time-varying. Sets eta(a2, WT) = eta(a2, R1) = eff_line2; R2 and HR are resistant (eta = 0). Mutually exclusive with TRT_EFV_HAART.",
      source_name = "a2 (action / treatment line 2)"
    )
  )

  compartmentData <- c(
    stats::setNames(
      lapply(
        do.call(
          paste0,
          expand.grid(c("0", "l", "m", "h"), c("0", "l", "m", "h"), c("0", "l", "m", "h"), c("0", "l", "m", "h"))
        ),
        function(x) {
          list(
            analyte = sprintf(
              "probability of viral state [WT, R1, R2, HR] = [%s] (copy-number levels 0 absent, l < 50, m 50-4000, h > 4000 copies/mL)",
              paste(strsplit(x, "")[[1]], collapse = ", ")
            ),
            units = NA_character_,
            specimen = "not applicable",
            verified = TRUE
          )
        }
      ),
      paste0(
        "s_",
        do.call(
          paste0,
          expand.grid(c("0", "l", "m", "h"), c("0", "l", "m", "h"), c("0", "l", "m", "h"), c("0", "l", "m", "h"))
        )
      )
    ),
    list(
      s_death = list(
        analyte = "probability of having died (absorbing state)",
        units = NA_character_,
        specimen = "not applicable",
        verified = TRUE
      ),
      cum_prob_death = list(
        analyte = "integral of the death probability over time; differences between strategies give the expected life-time gained (Eq 32)",
        units = "day",
        specimen = "not applicable",
        verified = TRUE
      ),
      cum_ir_alive = list(
        analyte = "integral of the expected incidence rate per survivor; ratios between strategies give the relative reduction of secondary cases (Eqs 33-34)",
        units = "events/(100 year) * day",
        specimen = "not applicable",
        verified = TRUE
      ),
      cum_ploss_disc = list(
        analyte = "discounted integral of the productivity loss pL(x), including the death state; times GDP per day gives the expected discounted state cost (Eqs 14-15)",
        units = "day",
        specimen = "not applicable",
        verified = TRUE
      ),
      cum_line1_disc = list(
        analyte = "discounted integral of the probability of being alive and on first-line therapy; times cA(a1) gives the expected discounted first-line treatment cost",
        units = "day",
        specimen = "not applicable",
        verified = TRUE
      ),
      cum_line2_disc = list(
        analyte = "discounted integral of the probability of being alive and on second-line therapy; times cA(a2) gives the expected discounted second-line treatment cost",
        units = "day",
        specimen = "not applicable",
        verified = TRUE
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 15L,
    disease_state = "HIV-1 infection; viral decay after treatment initiation, viral rebound after treatment interruption, and long-term (> 2 years) viral suppression on efavirenz-based first-line and lopinavir/ritonavir-based second-line regimens",
    regions = "Parameters from published clinical studies; costs, life expectancy and incidence rates for South Africa and sub-Saharan Africa",
    notes = paste(
      "Fitted by weighted least squares (MATLAB lsqcurvefit) to data-derived",
      "state probabilities from published studies: viral decay, 311 viral loads",
      "from 31 patients in 4 studies; viral growth, 89 viral loads from 17",
      "patients in 3 treatment-interruption trials; long-term suppression,",
      "5 first-line and 3 second-line studies (Figures 2 and 3). Death",
      "propensities from life-expectancy data (Winkelmann 2014); incidence rates",
      "from the Attia 2009 meta-analysis of 11 studies of serodiscordant",
      "heterosexual couples (S5 Text)."
    )
  )

  ini({
    # Viral growth without treatment (Table 1; Eqs 4, 10, 11)
    kgrow_low <- 0.2027; label("Viral growth propensity from level l to m without treatment, k_l,0 (1/day)") # Table 1 'k l,0' 0.2027
    kgrow_med <- 0.1308; label("Viral growth propensity from level m to h without treatment, k_m,0 (1/day)") # Table 1 'k m,0' 0.1308

    # Viral decay (Table 1; Eq 4); treatment-independent
    kdecay_med <- 1.13e-2; label("Viral decay propensity from level m to l, delta_m (1/day)") # Table 1 'delta m' 1.13e-2
    kdecay_high <- 6.62e-2; label("Viral decay propensity from level h to m, delta_h (1/day)") # Table 1 'delta h' 6.62e-2

    # Patient death (Table 1; Eq 5); computed from life-expectancy data, not fitted
    kmort_low <- fixed(9.4e-5); label("Death propensity at low or no viral load, natural death, d_l (1/day)") # Table 1 'd l' 9.4e-5
    kmort_med <- fixed(2.7e-4); label("Death propensity when the highest level is m, d_m (1/day)") # Table 1 'd m' 2.7e-4
    kmort_high <- fixed(5.5e-4); label("Death propensity when the highest level is h, d_h (1/day)") # Table 1 'd h' 5.5e-4

    # Strain transitions without treatment (Table 1; Eqs 6-9, 12; Figure 1B)
    kmut_r1 <- 1.739e-1; label("Propensity of gaining or losing resistance to first-line therapy, mu_R1,0 (1/day)") # Table 1 'mu R1,0' 1.739e-1
    kmut_r2 <- 2.54e-2; label("Propensity of gaining or losing resistance to second-line therapy, mu_R2,0 (1/day)") # Table 1 'mu R2,0' 2.54e-2

    # Clinical drug efficacy on susceptible strains (Table 1; Eqs 10-12)
    eff_line1 <- 0.9894; label("Efficacy of first-line therapy on WT and R2, eta(a1, {WT, R2}) (fraction)") # Table 1 'eta(a1, {WT, R2})' 0.9894
    eff_line2 <- 0.9825; label("Efficacy of second-line therapy on WT and R1, eta(a2, {WT, R1}) (fraction)") # Table 1 'eta(a2, {WT, R1})' 0.9825

    # HIV-1 incidence in partners by total viral load (Table 1; S5 Text)
    ir_low <- 0.2; label("Incidence rate when total viral load is at level l, IR(l) (events/(100 year))") # Table 1 'IR(nC = l)' 0.2
    ir_med <- 1.85; label("Incidence rate when total viral load is at level m, IR(m) (events/(100 year))") # Table 1 'IR(nC = m)' 1.85
    ir_high <- 13.18; label("Incidence rate when total viral load is at level h, IR(h) (events/(100 year))") # Table 1 'IR(nC = h)' 13.18

    # Cost criterion for South Africa (Table 2; Eqs 14-15). The monetary
    # prices cA(a1) = 0.3 and cA(a2) = 1.08 US$/day and GDP = 6,620 US$ per
    # person per year multiply the cum_* integrals below.
    ploss_low <- fixed(0); label("Productivity loss at total viral load l, pL(l) (fraction)") # Table 2 'pL(nC = l)' 0
    ploss_med <- fixed(0.1); label("Productivity loss at total viral load m, pL(m) (fraction)") # Table 2 'pL(nC = m)' 0.1
    ploss_high <- fixed(0.4); label("Productivity loss at total viral load h, pL(h) (fraction)") # Table 2 'pL(nC = h)' 0.4
    ploss_death <- fixed(1); label("Productivity loss after death, pL(death) (fraction)") # Table 2 'pL(death)' 1
    kdisc <- fixed(1.47e-4); label("Discount rate, from 5.4 percent annual inflation, lambda (1/day)") # Table 2 'lambda' 1.47e-4 1/d
  })
  model({
    # Strain-specific efficacy eta(a, M) of the current regimen (Eqs 10-12,
    # Table 1): WT is susceptible to both lines, R1 only to a2, R2 only to a1,
    # HR to neither.
    eff_wt <- eff_line1 * TRT_EFV_HAART + eff_line2 * TRT_LPVR_HAART
    eff_r1 <- eff_line2 * TRT_LPVR_HAART
    eff_r2 <- eff_line1 * TRT_EFV_HAART

    # Growth propensities k_l,a and k_m,a per strain (Eqs 10-11)
    kgl_wt <- kgrow_low * (1 - eff_wt)
    kgm_wt <- kgrow_med * (1 - eff_wt)
    kgl_r1 <- kgrow_low * (1 - eff_r1)
    kgm_r1 <- kgrow_med * (1 - eff_r1)
    kgl_r2 <- kgrow_low * (1 - eff_r2)
    kgm_r2 <- kgrow_med * (1 - eff_r2)
    kgl_hr <- kgrow_low
    kgm_hr <- kgrow_med

    # Strain-transition propensities kmu_<source>_<target> (Eqs 6-9, 12): the
    # mutation class follows Figure 1B (WT <-> R1 and R2 <-> HR gain or lose
    # resistance to a1, mu_R1; WT <-> R2 and R1 <-> HR to a2, mu_R2) and the
    # efficacy factor is that of the reactant (source) strain.
    kmu_wt_r1 <- kmut_r1 * (1 - eff_wt)
    kmu_wt_r2 <- kmut_r2 * (1 - eff_wt)
    kmu_r1_wt <- kmut_r1 * (1 - eff_r1)
    kmu_r1_hr <- kmut_r2 * (1 - eff_r1)
    kmu_r2_wt <- kmut_r2 * (1 - eff_r2)
    kmu_r2_hr <- kmut_r1 * (1 - eff_r2)
    kmu_hr_r1 <- kmut_r2
    kmu_hr_r2 <- kmut_r1

    # Master equation dp/dt = L_a p (Eq 2). State s_<WT><R1><R2><HR>, levels
    # 0 (absent), l (< 50), m (50-4000), h (> 4000 copies/mL). A strain at l
    # never returns to 0, and an absent strain is seeded only by a neighbour
    # at m or h (Figure 1). The death propensity is set by the highest level
    # present (Eq 5); the all-absent state s_0000 is unreachable from any
    # state carrying virus and takes the natural death propensity d_l.
    s_h000(0) <- 1
    d/dt(s_0000) <- -(kmort_low) * s_0000
    d/dt(s_l000) <- kdecay_med * s_m000 -
      (kgl_wt + kmort_low) * s_l000
    d/dt(s_m000) <- kgl_wt * s_l000 + kdecay_high * s_h000 -
      (kgm_wt + kdecay_med + kmu_wt_r1 + kmu_wt_r2 + kmort_med) * s_m000
    d/dt(s_h000) <- kgm_wt * s_m000 -
      (kdecay_high + kmu_wt_r1 + kmu_wt_r2 + kmort_high) * s_h000
    d/dt(s_0l00) <- kdecay_med * s_0m00 -
      (kgl_r1 + kmort_low) * s_0l00
    d/dt(s_ll00) <- kdecay_med * s_ml00 + kdecay_med * s_lm00 -
      (kgl_wt + kgl_r1 + kmort_low) * s_ll00
    d/dt(s_ml00) <- kmu_wt_r1 * s_m000 + kgl_wt * s_ll00 + kdecay_high * s_hl00 + kdecay_med * s_mm00 -
      (kgm_wt + kdecay_med + kgl_r1 + kmu_wt_r2 + kmort_med) * s_ml00
    d/dt(s_hl00) <- kmu_wt_r1 * s_h000 + kgm_wt * s_ml00 + kdecay_med * s_hm00 -
      (kdecay_high + kgl_r1 + kmu_wt_r2 + kmort_high) * s_hl00
    d/dt(s_0m00) <- kgl_r1 * s_0l00 + kdecay_high * s_0h00 -
      (kgm_r1 + kdecay_med + kmu_r1_wt + kmu_r1_hr + kmort_med) * s_0m00
    d/dt(s_lm00) <- kgl_r1 * s_ll00 + kmu_r1_wt * s_0m00 + kdecay_med * s_mm00 + kdecay_high * s_lh00 -
      (kgl_wt + kgm_r1 + kdecay_med + kmu_r1_hr + kmort_med) * s_lm00
    d/dt(s_mm00) <- kgl_r1 * s_ml00 + kgl_wt * s_lm00 + kdecay_high * s_hm00 + kdecay_high * s_mh00 -
      (kgm_wt + kdecay_med + kgm_r1 + kdecay_med + kmu_wt_r2 + kmu_r1_hr + kmort_med) * s_mm00
    d/dt(s_hm00) <- kgl_r1 * s_hl00 + kgm_wt * s_mm00 + kdecay_high * s_hh00 -
      (kdecay_high + kgm_r1 + kdecay_med + kmu_wt_r2 + kmu_r1_hr + kmort_high) * s_hm00
    d/dt(s_0h00) <- kgm_r1 * s_0m00 -
      (kdecay_high + kmu_r1_wt + kmu_r1_hr + kmort_high) * s_0h00
    d/dt(s_lh00) <- kgm_r1 * s_lm00 + kmu_r1_wt * s_0h00 + kdecay_med * s_mh00 -
      (kgl_wt + kdecay_high + kmu_r1_hr + kmort_high) * s_lh00
    d/dt(s_mh00) <- kgm_r1 * s_mm00 + kgl_wt * s_lh00 + kdecay_high * s_hh00 -
      (kgm_wt + kdecay_med + kdecay_high + kmu_wt_r2 + kmu_r1_hr + kmort_high) * s_mh00
    d/dt(s_hh00) <- kgm_r1 * s_hm00 + kgm_wt * s_mh00 -
      (kdecay_high + kdecay_high + kmu_wt_r2 + kmu_r1_hr + kmort_high) * s_hh00
    d/dt(s_00l0) <- kdecay_med * s_00m0 -
      (kgl_r2 + kmort_low) * s_00l0
    d/dt(s_l0l0) <- kdecay_med * s_m0l0 + kdecay_med * s_l0m0 -
      (kgl_wt + kgl_r2 + kmort_low) * s_l0l0
    d/dt(s_m0l0) <- kmu_wt_r2 * s_m000 + kgl_wt * s_l0l0 + kdecay_high * s_h0l0 + kdecay_med * s_m0m0 -
      (kgm_wt + kdecay_med + kgl_r2 + kmu_wt_r1 + kmort_med) * s_m0l0
    d/dt(s_h0l0) <- kmu_wt_r2 * s_h000 + kgm_wt * s_m0l0 + kdecay_med * s_h0m0 -
      (kdecay_high + kgl_r2 + kmu_wt_r1 + kmort_high) * s_h0l0
    d/dt(s_0ll0) <- kdecay_med * s_0ml0 + kdecay_med * s_0lm0 -
      (kgl_r1 + kgl_r2 + kmort_low) * s_0ll0
    d/dt(s_lll0) <- kdecay_med * s_mll0 + kdecay_med * s_lml0 + kdecay_med * s_llm0 -
      (kgl_wt + kgl_r1 + kgl_r2 + kmort_low) * s_lll0
    d/dt(s_mll0) <- kmu_wt_r2 * s_ml00 + kmu_wt_r1 * s_m0l0 + kgl_wt * s_lll0 + kdecay_high * s_hll0 +
      kdecay_med * s_mml0 + kdecay_med * s_mlm0 -
      (kgm_wt + kdecay_med + kgl_r1 + kgl_r2 + kmort_med) * s_mll0
    d/dt(s_hll0) <- kmu_wt_r2 * s_hl00 + kmu_wt_r1 * s_h0l0 + kgm_wt * s_mll0 + kdecay_med * s_hml0 +
      kdecay_med * s_hlm0 -
      (kdecay_high + kgl_r1 + kgl_r2 + kmort_high) * s_hll0
    d/dt(s_0ml0) <- kgl_r1 * s_0ll0 + kdecay_high * s_0hl0 + kdecay_med * s_0mm0 -
      (kgm_r1 + kdecay_med + kgl_r2 + kmu_r1_wt + kmu_r1_hr + kmort_med) * s_0ml0
    d/dt(s_lml0) <- kgl_r1 * s_lll0 + kmu_r1_wt * s_0ml0 + kdecay_med * s_mml0 + kdecay_high * s_lhl0 +
      kdecay_med * s_lmm0 -
      (kgl_wt + kgm_r1 + kdecay_med + kgl_r2 + kmu_r1_hr + kmort_med) * s_lml0
    d/dt(s_mml0) <- kmu_wt_r2 * s_mm00 + kgl_r1 * s_mll0 + kgl_wt * s_lml0 + kdecay_high * s_hml0 +
      kdecay_high * s_mhl0 + kdecay_med * s_mmm0 -
      (kgm_wt + kdecay_med + kgm_r1 + kdecay_med + kgl_r2 + kmu_r1_hr + kmort_med) * s_mml0
    d/dt(s_hml0) <- kmu_wt_r2 * s_hm00 + kgl_r1 * s_hll0 + kgm_wt * s_mml0 + kdecay_high * s_hhl0 +
      kdecay_med * s_hmm0 -
      (kdecay_high + kgm_r1 + kdecay_med + kgl_r2 + kmu_r1_hr + kmort_high) * s_hml0
    d/dt(s_0hl0) <- kgm_r1 * s_0ml0 + kdecay_med * s_0hm0 -
      (kdecay_high + kgl_r2 + kmu_r1_wt + kmu_r1_hr + kmort_high) * s_0hl0
    d/dt(s_lhl0) <- kgm_r1 * s_lml0 + kmu_r1_wt * s_0hl0 + kdecay_med * s_mhl0 + kdecay_med * s_lhm0 -
      (kgl_wt + kdecay_high + kgl_r2 + kmu_r1_hr + kmort_high) * s_lhl0
    d/dt(s_mhl0) <- kmu_wt_r2 * s_mh00 + kgm_r1 * s_mml0 + kgl_wt * s_lhl0 + kdecay_high * s_hhl0 +
      kdecay_med * s_mhm0 -
      (kgm_wt + kdecay_med + kdecay_high + kgl_r2 + kmu_r1_hr + kmort_high) * s_mhl0
    d/dt(s_hhl0) <- kmu_wt_r2 * s_hh00 + kgm_r1 * s_hml0 + kgm_wt * s_mhl0 + kdecay_med * s_hhm0 -
      (kdecay_high + kdecay_high + kgl_r2 + kmu_r1_hr + kmort_high) * s_hhl0
    d/dt(s_00m0) <- kgl_r2 * s_00l0 + kdecay_high * s_00h0 -
      (kgm_r2 + kdecay_med + kmu_r2_wt + kmu_r2_hr + kmort_med) * s_00m0
    d/dt(s_l0m0) <- kgl_r2 * s_l0l0 + kmu_r2_wt * s_00m0 + kdecay_med * s_m0m0 + kdecay_high * s_l0h0 -
      (kgl_wt + kgm_r2 + kdecay_med + kmu_r2_hr + kmort_med) * s_l0m0
    d/dt(s_m0m0) <- kgl_r2 * s_m0l0 + kgl_wt * s_l0m0 + kdecay_high * s_h0m0 + kdecay_high * s_m0h0 -
      (kgm_wt + kdecay_med + kgm_r2 + kdecay_med + kmu_wt_r1 + kmu_r2_hr + kmort_med) * s_m0m0
    d/dt(s_h0m0) <- kgl_r2 * s_h0l0 + kgm_wt * s_m0m0 + kdecay_high * s_h0h0 -
      (kdecay_high + kgm_r2 + kdecay_med + kmu_wt_r1 + kmu_r2_hr + kmort_high) * s_h0m0
    d/dt(s_0lm0) <- kgl_r2 * s_0ll0 + kdecay_med * s_0mm0 + kdecay_high * s_0lh0 -
      (kgl_r1 + kgm_r2 + kdecay_med + kmu_r2_wt + kmu_r2_hr + kmort_med) * s_0lm0
    d/dt(s_llm0) <- kgl_r2 * s_lll0 + kmu_r2_wt * s_0lm0 + kdecay_med * s_mlm0 + kdecay_med * s_lmm0 +
      kdecay_high * s_llh0 -
      (kgl_wt + kgl_r1 + kgm_r2 + kdecay_med + kmu_r2_hr + kmort_med) * s_llm0
    d/dt(s_mlm0) <- kgl_r2 * s_mll0 + kmu_wt_r1 * s_m0m0 + kgl_wt * s_llm0 + kdecay_high * s_hlm0 +
      kdecay_med * s_mmm0 + kdecay_high * s_mlh0 -
      (kgm_wt + kdecay_med + kgl_r1 + kgm_r2 + kdecay_med + kmu_r2_hr + kmort_med) * s_mlm0
    d/dt(s_hlm0) <- kgl_r2 * s_hll0 + kmu_wt_r1 * s_h0m0 + kgm_wt * s_mlm0 + kdecay_med * s_hmm0 +
      kdecay_high * s_hlh0 -
      (kdecay_high + kgl_r1 + kgm_r2 + kdecay_med + kmu_r2_hr + kmort_high) * s_hlm0
    d/dt(s_0mm0) <- kgl_r2 * s_0ml0 + kgl_r1 * s_0lm0 + kdecay_high * s_0hm0 + kdecay_high * s_0mh0 -
      (kgm_r1 + kdecay_med + kgm_r2 + kdecay_med + kmu_r1_wt + kmu_r2_wt + kmu_r1_hr + kmu_r2_hr +
      kmort_med) * s_0mm0
    d/dt(s_lmm0) <- kgl_r2 * s_lml0 + kgl_r1 * s_llm0 + kmu_r1_wt * s_0mm0 + kmu_r2_wt * s_0mm0 +
      kdecay_med * s_mmm0 + kdecay_high * s_lhm0 + kdecay_high * s_lmh0 -
      (kgl_wt + kgm_r1 + kdecay_med + kgm_r2 + kdecay_med + kmu_r1_hr + kmu_r2_hr + kmort_med) * s_lmm0
    d/dt(s_mmm0) <- kgl_r2 * s_mml0 + kgl_r1 * s_mlm0 + kgl_wt * s_lmm0 + kdecay_high * s_hmm0 +
      kdecay_high * s_mhm0 + kdecay_high * s_mmh0 -
      (kgm_wt + kdecay_med + kgm_r1 + kdecay_med + kgm_r2 + kdecay_med + kmu_r1_hr + kmu_r2_hr +
      kmort_med) * s_mmm0
    d/dt(s_hmm0) <- kgl_r2 * s_hml0 + kgl_r1 * s_hlm0 + kgm_wt * s_mmm0 + kdecay_high * s_hhm0 +
      kdecay_high * s_hmh0 -
      (kdecay_high + kgm_r1 + kdecay_med + kgm_r2 + kdecay_med + kmu_r1_hr + kmu_r2_hr + kmort_high) * s_hmm0
    d/dt(s_0hm0) <- kgl_r2 * s_0hl0 + kgm_r1 * s_0mm0 + kdecay_high * s_0hh0 -
      (kdecay_high + kgm_r2 + kdecay_med + kmu_r1_wt + kmu_r2_wt + kmu_r1_hr + kmu_r2_hr + kmort_high) * s_0hm0
    d/dt(s_lhm0) <- kgl_r2 * s_lhl0 + kgm_r1 * s_lmm0 + kmu_r1_wt * s_0hm0 + kmu_r2_wt * s_0hm0 +
      kdecay_med * s_mhm0 + kdecay_high * s_lhh0 -
      (kgl_wt + kdecay_high + kgm_r2 + kdecay_med + kmu_r1_hr + kmu_r2_hr + kmort_high) * s_lhm0
    d/dt(s_mhm0) <- kgl_r2 * s_mhl0 + kgm_r1 * s_mmm0 + kgl_wt * s_lhm0 + kdecay_high * s_hhm0 +
      kdecay_high * s_mhh0 -
      (kgm_wt + kdecay_med + kdecay_high + kgm_r2 + kdecay_med + kmu_r1_hr + kmu_r2_hr + kmort_high) * s_mhm0
    d/dt(s_hhm0) <- kgl_r2 * s_hhl0 + kgm_r1 * s_hmm0 + kgm_wt * s_mhm0 + kdecay_high * s_hhh0 -
      (kdecay_high + kdecay_high + kgm_r2 + kdecay_med + kmu_r1_hr + kmu_r2_hr + kmort_high) * s_hhm0
    d/dt(s_00h0) <- kgm_r2 * s_00m0 -
      (kdecay_high + kmu_r2_wt + kmu_r2_hr + kmort_high) * s_00h0
    d/dt(s_l0h0) <- kgm_r2 * s_l0m0 + kmu_r2_wt * s_00h0 + kdecay_med * s_m0h0 -
      (kgl_wt + kdecay_high + kmu_r2_hr + kmort_high) * s_l0h0
    d/dt(s_m0h0) <- kgm_r2 * s_m0m0 + kgl_wt * s_l0h0 + kdecay_high * s_h0h0 -
      (kgm_wt + kdecay_med + kdecay_high + kmu_wt_r1 + kmu_r2_hr + kmort_high) * s_m0h0
    d/dt(s_h0h0) <- kgm_r2 * s_h0m0 + kgm_wt * s_m0h0 -
      (kdecay_high + kdecay_high + kmu_wt_r1 + kmu_r2_hr + kmort_high) * s_h0h0
    d/dt(s_0lh0) <- kgm_r2 * s_0lm0 + kdecay_med * s_0mh0 -
      (kgl_r1 + kdecay_high + kmu_r2_wt + kmu_r2_hr + kmort_high) * s_0lh0
    d/dt(s_llh0) <- kgm_r2 * s_llm0 + kmu_r2_wt * s_0lh0 + kdecay_med * s_mlh0 + kdecay_med * s_lmh0 -
      (kgl_wt + kgl_r1 + kdecay_high + kmu_r2_hr + kmort_high) * s_llh0
    d/dt(s_mlh0) <- kgm_r2 * s_mlm0 + kmu_wt_r1 * s_m0h0 + kgl_wt * s_llh0 + kdecay_high * s_hlh0 +
      kdecay_med * s_mmh0 -
      (kgm_wt + kdecay_med + kgl_r1 + kdecay_high + kmu_r2_hr + kmort_high) * s_mlh0
    d/dt(s_hlh0) <- kgm_r2 * s_hlm0 + kmu_wt_r1 * s_h0h0 + kgm_wt * s_mlh0 + kdecay_med * s_hmh0 -
      (kdecay_high + kgl_r1 + kdecay_high + kmu_r2_hr + kmort_high) * s_hlh0
    d/dt(s_0mh0) <- kgm_r2 * s_0mm0 + kgl_r1 * s_0lh0 + kdecay_high * s_0hh0 -
      (kgm_r1 + kdecay_med + kdecay_high + kmu_r1_wt + kmu_r2_wt + kmu_r1_hr + kmu_r2_hr + kmort_high) * s_0mh0
    d/dt(s_lmh0) <- kgm_r2 * s_lmm0 + kgl_r1 * s_llh0 + kmu_r1_wt * s_0mh0 + kmu_r2_wt * s_0mh0 +
      kdecay_med * s_mmh0 + kdecay_high * s_lhh0 -
      (kgl_wt + kgm_r1 + kdecay_med + kdecay_high + kmu_r1_hr + kmu_r2_hr + kmort_high) * s_lmh0
    d/dt(s_mmh0) <- kgm_r2 * s_mmm0 + kgl_r1 * s_mlh0 + kgl_wt * s_lmh0 + kdecay_high * s_hmh0 +
      kdecay_high * s_mhh0 -
      (kgm_wt + kdecay_med + kgm_r1 + kdecay_med + kdecay_high + kmu_r1_hr + kmu_r2_hr + kmort_high) * s_mmh0
    d/dt(s_hmh0) <- kgm_r2 * s_hmm0 + kgl_r1 * s_hlh0 + kgm_wt * s_mmh0 + kdecay_high * s_hhh0 -
      (kdecay_high + kgm_r1 + kdecay_med + kdecay_high + kmu_r1_hr + kmu_r2_hr + kmort_high) * s_hmh0
    d/dt(s_0hh0) <- kgm_r2 * s_0hm0 + kgm_r1 * s_0mh0 -
      (kdecay_high + kdecay_high + kmu_r1_wt + kmu_r2_wt + kmu_r1_hr + kmu_r2_hr + kmort_high) * s_0hh0
    d/dt(s_lhh0) <- kgm_r2 * s_lhm0 + kgm_r1 * s_lmh0 + kmu_r1_wt * s_0hh0 + kmu_r2_wt * s_0hh0 +
      kdecay_med * s_mhh0 -
      (kgl_wt + kdecay_high + kdecay_high + kmu_r1_hr + kmu_r2_hr + kmort_high) * s_lhh0
    d/dt(s_mhh0) <- kgm_r2 * s_mhm0 + kgm_r1 * s_mmh0 + kgl_wt * s_lhh0 + kdecay_high * s_hhh0 -
      (kgm_wt + kdecay_med + kdecay_high + kdecay_high + kmu_r1_hr + kmu_r2_hr + kmort_high) * s_mhh0
    d/dt(s_hhh0) <- kgm_r2 * s_hhm0 + kgm_r1 * s_hmh0 + kgm_wt * s_mhh0 -
      (kdecay_high + kdecay_high + kdecay_high + kmu_r1_hr + kmu_r2_hr + kmort_high) * s_hhh0
    d/dt(s_000l) <- kdecay_med * s_000m -
      (kgl_hr + kmort_low) * s_000l
    d/dt(s_l00l) <- kdecay_med * s_m00l + kdecay_med * s_l00m -
      (kgl_wt + kgl_hr + kmort_low) * s_l00l
    d/dt(s_m00l) <- kgl_wt * s_l00l + kdecay_high * s_h00l + kdecay_med * s_m00m -
      (kgm_wt + kdecay_med + kgl_hr + kmu_wt_r1 + kmu_wt_r2 + kmort_med) * s_m00l
    d/dt(s_h00l) <- kgm_wt * s_m00l + kdecay_med * s_h00m -
      (kdecay_high + kgl_hr + kmu_wt_r1 + kmu_wt_r2 + kmort_high) * s_h00l
    d/dt(s_0l0l) <- kdecay_med * s_0m0l + kdecay_med * s_0l0m -
      (kgl_r1 + kgl_hr + kmort_low) * s_0l0l
    d/dt(s_ll0l) <- kdecay_med * s_ml0l + kdecay_med * s_lm0l + kdecay_med * s_ll0m -
      (kgl_wt + kgl_r1 + kgl_hr + kmort_low) * s_ll0l
    d/dt(s_ml0l) <- kmu_wt_r1 * s_m00l + kgl_wt * s_ll0l + kdecay_high * s_hl0l + kdecay_med * s_mm0l +
      kdecay_med * s_ml0m -
      (kgm_wt + kdecay_med + kgl_r1 + kgl_hr + kmu_wt_r2 + kmort_med) * s_ml0l
    d/dt(s_hl0l) <- kmu_wt_r1 * s_h00l + kgm_wt * s_ml0l + kdecay_med * s_hm0l + kdecay_med * s_hl0m -
      (kdecay_high + kgl_r1 + kgl_hr + kmu_wt_r2 + kmort_high) * s_hl0l
    d/dt(s_0m0l) <- kmu_r1_hr * s_0m00 + kgl_r1 * s_0l0l + kdecay_high * s_0h0l + kdecay_med * s_0m0m -
      (kgm_r1 + kdecay_med + kgl_hr + kmu_r1_wt + kmort_med) * s_0m0l
    d/dt(s_lm0l) <- kmu_r1_hr * s_lm00 + kgl_r1 * s_ll0l + kmu_r1_wt * s_0m0l + kdecay_med * s_mm0l +
      kdecay_high * s_lh0l + kdecay_med * s_lm0m -
      (kgl_wt + kgm_r1 + kdecay_med + kgl_hr + kmort_med) * s_lm0l
    d/dt(s_mm0l) <- kmu_r1_hr * s_mm00 + kgl_r1 * s_ml0l + kgl_wt * s_lm0l + kdecay_high * s_hm0l +
      kdecay_high * s_mh0l + kdecay_med * s_mm0m -
      (kgm_wt + kdecay_med + kgm_r1 + kdecay_med + kgl_hr + kmu_wt_r2 + kmort_med) * s_mm0l
    d/dt(s_hm0l) <- kmu_r1_hr * s_hm00 + kgl_r1 * s_hl0l + kgm_wt * s_mm0l + kdecay_high * s_hh0l +
      kdecay_med * s_hm0m -
      (kdecay_high + kgm_r1 + kdecay_med + kgl_hr + kmu_wt_r2 + kmort_high) * s_hm0l
    d/dt(s_0h0l) <- kmu_r1_hr * s_0h00 + kgm_r1 * s_0m0l + kdecay_med * s_0h0m -
      (kdecay_high + kgl_hr + kmu_r1_wt + kmort_high) * s_0h0l
    d/dt(s_lh0l) <- kmu_r1_hr * s_lh00 + kgm_r1 * s_lm0l + kmu_r1_wt * s_0h0l + kdecay_med * s_mh0l +
      kdecay_med * s_lh0m -
      (kgl_wt + kdecay_high + kgl_hr + kmort_high) * s_lh0l
    d/dt(s_mh0l) <- kmu_r1_hr * s_mh00 + kgm_r1 * s_mm0l + kgl_wt * s_lh0l + kdecay_high * s_hh0l +
      kdecay_med * s_mh0m -
      (kgm_wt + kdecay_med + kdecay_high + kgl_hr + kmu_wt_r2 + kmort_high) * s_mh0l
    d/dt(s_hh0l) <- kmu_r1_hr * s_hh00 + kgm_r1 * s_hm0l + kgm_wt * s_mh0l + kdecay_med * s_hh0m -
      (kdecay_high + kdecay_high + kgl_hr + kmu_wt_r2 + kmort_high) * s_hh0l
    d/dt(s_00ll) <- kdecay_med * s_00ml + kdecay_med * s_00lm -
      (kgl_r2 + kgl_hr + kmort_low) * s_00ll
    d/dt(s_l0ll) <- kdecay_med * s_m0ll + kdecay_med * s_l0ml + kdecay_med * s_l0lm -
      (kgl_wt + kgl_r2 + kgl_hr + kmort_low) * s_l0ll
    d/dt(s_m0ll) <- kmu_wt_r2 * s_m00l + kgl_wt * s_l0ll + kdecay_high * s_h0ll + kdecay_med * s_m0ml +
      kdecay_med * s_m0lm -
      (kgm_wt + kdecay_med + kgl_r2 + kgl_hr + kmu_wt_r1 + kmort_med) * s_m0ll
    d/dt(s_h0ll) <- kmu_wt_r2 * s_h00l + kgm_wt * s_m0ll + kdecay_med * s_h0ml + kdecay_med * s_h0lm -
      (kdecay_high + kgl_r2 + kgl_hr + kmu_wt_r1 + kmort_high) * s_h0ll
    d/dt(s_0lll) <- kdecay_med * s_0mll + kdecay_med * s_0lml + kdecay_med * s_0llm -
      (kgl_r1 + kgl_r2 + kgl_hr + kmort_low) * s_0lll
    d/dt(s_llll) <- kdecay_med * s_mlll + kdecay_med * s_lmll + kdecay_med * s_llml + kdecay_med * s_lllm -
      (kgl_wt + kgl_r1 + kgl_r2 + kgl_hr + kmort_low) * s_llll
    d/dt(s_mlll) <- kmu_wt_r2 * s_ml0l + kmu_wt_r1 * s_m0ll + kgl_wt * s_llll + kdecay_high * s_hlll +
      kdecay_med * s_mmll + kdecay_med * s_mlml + kdecay_med * s_mllm -
      (kgm_wt + kdecay_med + kgl_r1 + kgl_r2 + kgl_hr + kmort_med) * s_mlll
    d/dt(s_hlll) <- kmu_wt_r2 * s_hl0l + kmu_wt_r1 * s_h0ll + kgm_wt * s_mlll + kdecay_med * s_hmll +
      kdecay_med * s_hlml + kdecay_med * s_hllm -
      (kdecay_high + kgl_r1 + kgl_r2 + kgl_hr + kmort_high) * s_hlll
    d/dt(s_0mll) <- kmu_r1_hr * s_0ml0 + kgl_r1 * s_0lll + kdecay_high * s_0hll + kdecay_med * s_0mml +
      kdecay_med * s_0mlm -
      (kgm_r1 + kdecay_med + kgl_r2 + kgl_hr + kmu_r1_wt + kmort_med) * s_0mll
    d/dt(s_lmll) <- kmu_r1_hr * s_lml0 + kgl_r1 * s_llll + kmu_r1_wt * s_0mll + kdecay_med * s_mmll +
      kdecay_high * s_lhll + kdecay_med * s_lmml + kdecay_med * s_lmlm -
      (kgl_wt + kgm_r1 + kdecay_med + kgl_r2 + kgl_hr + kmort_med) * s_lmll
    d/dt(s_mmll) <- kmu_r1_hr * s_mml0 + kmu_wt_r2 * s_mm0l + kgl_r1 * s_mlll + kgl_wt * s_lmll +
      kdecay_high * s_hmll + kdecay_high * s_mhll + kdecay_med * s_mmml + kdecay_med * s_mmlm -
      (kgm_wt + kdecay_med + kgm_r1 + kdecay_med + kgl_r2 + kgl_hr + kmort_med) * s_mmll
    d/dt(s_hmll) <- kmu_r1_hr * s_hml0 + kmu_wt_r2 * s_hm0l + kgl_r1 * s_hlll + kgm_wt * s_mmll +
      kdecay_high * s_hhll + kdecay_med * s_hmml + kdecay_med * s_hmlm -
      (kdecay_high + kgm_r1 + kdecay_med + kgl_r2 + kgl_hr + kmort_high) * s_hmll
    d/dt(s_0hll) <- kmu_r1_hr * s_0hl0 + kgm_r1 * s_0mll + kdecay_med * s_0hml + kdecay_med * s_0hlm -
      (kdecay_high + kgl_r2 + kgl_hr + kmu_r1_wt + kmort_high) * s_0hll
    d/dt(s_lhll) <- kmu_r1_hr * s_lhl0 + kgm_r1 * s_lmll + kmu_r1_wt * s_0hll + kdecay_med * s_mhll +
      kdecay_med * s_lhml + kdecay_med * s_lhlm -
      (kgl_wt + kdecay_high + kgl_r2 + kgl_hr + kmort_high) * s_lhll
    d/dt(s_mhll) <- kmu_r1_hr * s_mhl0 + kmu_wt_r2 * s_mh0l + kgm_r1 * s_mmll + kgl_wt * s_lhll +
      kdecay_high * s_hhll + kdecay_med * s_mhml + kdecay_med * s_mhlm -
      (kgm_wt + kdecay_med + kdecay_high + kgl_r2 + kgl_hr + kmort_high) * s_mhll
    d/dt(s_hhll) <- kmu_r1_hr * s_hhl0 + kmu_wt_r2 * s_hh0l + kgm_r1 * s_hmll + kgm_wt * s_mhll +
      kdecay_med * s_hhml + kdecay_med * s_hhlm -
      (kdecay_high + kdecay_high + kgl_r2 + kgl_hr + kmort_high) * s_hhll
    d/dt(s_00ml) <- kmu_r2_hr * s_00m0 + kgl_r2 * s_00ll + kdecay_high * s_00hl + kdecay_med * s_00mm -
      (kgm_r2 + kdecay_med + kgl_hr + kmu_r2_wt + kmort_med) * s_00ml
    d/dt(s_l0ml) <- kmu_r2_hr * s_l0m0 + kgl_r2 * s_l0ll + kmu_r2_wt * s_00ml + kdecay_med * s_m0ml +
      kdecay_high * s_l0hl + kdecay_med * s_l0mm -
      (kgl_wt + kgm_r2 + kdecay_med + kgl_hr + kmort_med) * s_l0ml
    d/dt(s_m0ml) <- kmu_r2_hr * s_m0m0 + kgl_r2 * s_m0ll + kgl_wt * s_l0ml + kdecay_high * s_h0ml +
      kdecay_high * s_m0hl + kdecay_med * s_m0mm -
      (kgm_wt + kdecay_med + kgm_r2 + kdecay_med + kgl_hr + kmu_wt_r1 + kmort_med) * s_m0ml
    d/dt(s_h0ml) <- kmu_r2_hr * s_h0m0 + kgl_r2 * s_h0ll + kgm_wt * s_m0ml + kdecay_high * s_h0hl +
      kdecay_med * s_h0mm -
      (kdecay_high + kgm_r2 + kdecay_med + kgl_hr + kmu_wt_r1 + kmort_high) * s_h0ml
    d/dt(s_0lml) <- kmu_r2_hr * s_0lm0 + kgl_r2 * s_0lll + kdecay_med * s_0mml + kdecay_high * s_0lhl +
      kdecay_med * s_0lmm -
      (kgl_r1 + kgm_r2 + kdecay_med + kgl_hr + kmu_r2_wt + kmort_med) * s_0lml
    d/dt(s_llml) <- kmu_r2_hr * s_llm0 + kgl_r2 * s_llll + kmu_r2_wt * s_0lml + kdecay_med * s_mlml +
      kdecay_med * s_lmml + kdecay_high * s_llhl + kdecay_med * s_llmm -
      (kgl_wt + kgl_r1 + kgm_r2 + kdecay_med + kgl_hr + kmort_med) * s_llml
    d/dt(s_mlml) <- kmu_r2_hr * s_mlm0 + kgl_r2 * s_mlll + kmu_wt_r1 * s_m0ml + kgl_wt * s_llml +
      kdecay_high * s_hlml + kdecay_med * s_mmml + kdecay_high * s_mlhl + kdecay_med * s_mlmm -
      (kgm_wt + kdecay_med + kgl_r1 + kgm_r2 + kdecay_med + kgl_hr + kmort_med) * s_mlml
    d/dt(s_hlml) <- kmu_r2_hr * s_hlm0 + kgl_r2 * s_hlll + kmu_wt_r1 * s_h0ml + kgm_wt * s_mlml +
      kdecay_med * s_hmml + kdecay_high * s_hlhl + kdecay_med * s_hlmm -
      (kdecay_high + kgl_r1 + kgm_r2 + kdecay_med + kgl_hr + kmort_high) * s_hlml
    d/dt(s_0mml) <- kmu_r1_hr * s_0mm0 + kmu_r2_hr * s_0mm0 + kgl_r2 * s_0mll + kgl_r1 * s_0lml +
      kdecay_high * s_0hml + kdecay_high * s_0mhl + kdecay_med * s_0mmm -
      (kgm_r1 + kdecay_med + kgm_r2 + kdecay_med + kgl_hr + kmu_r1_wt + kmu_r2_wt + kmort_med) * s_0mml
    d/dt(s_lmml) <- kmu_r1_hr * s_lmm0 + kmu_r2_hr * s_lmm0 + kgl_r2 * s_lmll + kgl_r1 * s_llml +
      kmu_r1_wt * s_0mml + kmu_r2_wt * s_0mml + kdecay_med * s_mmml + kdecay_high * s_lhml +
      kdecay_high * s_lmhl + kdecay_med * s_lmmm -
      (kgl_wt + kgm_r1 + kdecay_med + kgm_r2 + kdecay_med + kgl_hr + kmort_med) * s_lmml
    d/dt(s_mmml) <- kmu_r1_hr * s_mmm0 + kmu_r2_hr * s_mmm0 + kgl_r2 * s_mmll + kgl_r1 * s_mlml + kgl_wt * s_lmml +
      kdecay_high * s_hmml + kdecay_high * s_mhml + kdecay_high * s_mmhl + kdecay_med * s_mmmm -
      (kgm_wt + kdecay_med + kgm_r1 + kdecay_med + kgm_r2 + kdecay_med + kgl_hr + kmort_med) * s_mmml
    d/dt(s_hmml) <- kmu_r1_hr * s_hmm0 + kmu_r2_hr * s_hmm0 + kgl_r2 * s_hmll + kgl_r1 * s_hlml + kgm_wt * s_mmml +
      kdecay_high * s_hhml + kdecay_high * s_hmhl + kdecay_med * s_hmmm -
      (kdecay_high + kgm_r1 + kdecay_med + kgm_r2 + kdecay_med + kgl_hr + kmort_high) * s_hmml
    d/dt(s_0hml) <- kmu_r1_hr * s_0hm0 + kmu_r2_hr * s_0hm0 + kgl_r2 * s_0hll + kgm_r1 * s_0mml +
      kdecay_high * s_0hhl + kdecay_med * s_0hmm -
      (kdecay_high + kgm_r2 + kdecay_med + kgl_hr + kmu_r1_wt + kmu_r2_wt + kmort_high) * s_0hml
    d/dt(s_lhml) <- kmu_r1_hr * s_lhm0 + kmu_r2_hr * s_lhm0 + kgl_r2 * s_lhll + kgm_r1 * s_lmml +
      kmu_r1_wt * s_0hml + kmu_r2_wt * s_0hml + kdecay_med * s_mhml + kdecay_high * s_lhhl +
      kdecay_med * s_lhmm -
      (kgl_wt + kdecay_high + kgm_r2 + kdecay_med + kgl_hr + kmort_high) * s_lhml
    d/dt(s_mhml) <- kmu_r1_hr * s_mhm0 + kmu_r2_hr * s_mhm0 + kgl_r2 * s_mhll + kgm_r1 * s_mmml + kgl_wt * s_lhml +
      kdecay_high * s_hhml + kdecay_high * s_mhhl + kdecay_med * s_mhmm -
      (kgm_wt + kdecay_med + kdecay_high + kgm_r2 + kdecay_med + kgl_hr + kmort_high) * s_mhml
    d/dt(s_hhml) <- kmu_r1_hr * s_hhm0 + kmu_r2_hr * s_hhm0 + kgl_r2 * s_hhll + kgm_r1 * s_hmml + kgm_wt * s_mhml +
      kdecay_high * s_hhhl + kdecay_med * s_hhmm -
      (kdecay_high + kdecay_high + kgm_r2 + kdecay_med + kgl_hr + kmort_high) * s_hhml
    d/dt(s_00hl) <- kmu_r2_hr * s_00h0 + kgm_r2 * s_00ml + kdecay_med * s_00hm -
      (kdecay_high + kgl_hr + kmu_r2_wt + kmort_high) * s_00hl
    d/dt(s_l0hl) <- kmu_r2_hr * s_l0h0 + kgm_r2 * s_l0ml + kmu_r2_wt * s_00hl + kdecay_med * s_m0hl +
      kdecay_med * s_l0hm -
      (kgl_wt + kdecay_high + kgl_hr + kmort_high) * s_l0hl
    d/dt(s_m0hl) <- kmu_r2_hr * s_m0h0 + kgm_r2 * s_m0ml + kgl_wt * s_l0hl + kdecay_high * s_h0hl +
      kdecay_med * s_m0hm -
      (kgm_wt + kdecay_med + kdecay_high + kgl_hr + kmu_wt_r1 + kmort_high) * s_m0hl
    d/dt(s_h0hl) <- kmu_r2_hr * s_h0h0 + kgm_r2 * s_h0ml + kgm_wt * s_m0hl + kdecay_med * s_h0hm -
      (kdecay_high + kdecay_high + kgl_hr + kmu_wt_r1 + kmort_high) * s_h0hl
    d/dt(s_0lhl) <- kmu_r2_hr * s_0lh0 + kgm_r2 * s_0lml + kdecay_med * s_0mhl + kdecay_med * s_0lhm -
      (kgl_r1 + kdecay_high + kgl_hr + kmu_r2_wt + kmort_high) * s_0lhl
    d/dt(s_llhl) <- kmu_r2_hr * s_llh0 + kgm_r2 * s_llml + kmu_r2_wt * s_0lhl + kdecay_med * s_mlhl +
      kdecay_med * s_lmhl + kdecay_med * s_llhm -
      (kgl_wt + kgl_r1 + kdecay_high + kgl_hr + kmort_high) * s_llhl
    d/dt(s_mlhl) <- kmu_r2_hr * s_mlh0 + kgm_r2 * s_mlml + kmu_wt_r1 * s_m0hl + kgl_wt * s_llhl +
      kdecay_high * s_hlhl + kdecay_med * s_mmhl + kdecay_med * s_mlhm -
      (kgm_wt + kdecay_med + kgl_r1 + kdecay_high + kgl_hr + kmort_high) * s_mlhl
    d/dt(s_hlhl) <- kmu_r2_hr * s_hlh0 + kgm_r2 * s_hlml + kmu_wt_r1 * s_h0hl + kgm_wt * s_mlhl +
      kdecay_med * s_hmhl + kdecay_med * s_hlhm -
      (kdecay_high + kgl_r1 + kdecay_high + kgl_hr + kmort_high) * s_hlhl
    d/dt(s_0mhl) <- kmu_r1_hr * s_0mh0 + kmu_r2_hr * s_0mh0 + kgm_r2 * s_0mml + kgl_r1 * s_0lhl +
      kdecay_high * s_0hhl + kdecay_med * s_0mhm -
      (kgm_r1 + kdecay_med + kdecay_high + kgl_hr + kmu_r1_wt + kmu_r2_wt + kmort_high) * s_0mhl
    d/dt(s_lmhl) <- kmu_r1_hr * s_lmh0 + kmu_r2_hr * s_lmh0 + kgm_r2 * s_lmml + kgl_r1 * s_llhl +
      kmu_r1_wt * s_0mhl + kmu_r2_wt * s_0mhl + kdecay_med * s_mmhl + kdecay_high * s_lhhl +
      kdecay_med * s_lmhm -
      (kgl_wt + kgm_r1 + kdecay_med + kdecay_high + kgl_hr + kmort_high) * s_lmhl
    d/dt(s_mmhl) <- kmu_r1_hr * s_mmh0 + kmu_r2_hr * s_mmh0 + kgm_r2 * s_mmml + kgl_r1 * s_mlhl + kgl_wt * s_lmhl +
      kdecay_high * s_hmhl + kdecay_high * s_mhhl + kdecay_med * s_mmhm -
      (kgm_wt + kdecay_med + kgm_r1 + kdecay_med + kdecay_high + kgl_hr + kmort_high) * s_mmhl
    d/dt(s_hmhl) <- kmu_r1_hr * s_hmh0 + kmu_r2_hr * s_hmh0 + kgm_r2 * s_hmml + kgl_r1 * s_hlhl + kgm_wt * s_mmhl +
      kdecay_high * s_hhhl + kdecay_med * s_hmhm -
      (kdecay_high + kgm_r1 + kdecay_med + kdecay_high + kgl_hr + kmort_high) * s_hmhl
    d/dt(s_0hhl) <- kmu_r1_hr * s_0hh0 + kmu_r2_hr * s_0hh0 + kgm_r2 * s_0hml + kgm_r1 * s_0mhl +
      kdecay_med * s_0hhm -
      (kdecay_high + kdecay_high + kgl_hr + kmu_r1_wt + kmu_r2_wt + kmort_high) * s_0hhl
    d/dt(s_lhhl) <- kmu_r1_hr * s_lhh0 + kmu_r2_hr * s_lhh0 + kgm_r2 * s_lhml + kgm_r1 * s_lmhl +
      kmu_r1_wt * s_0hhl + kmu_r2_wt * s_0hhl + kdecay_med * s_mhhl + kdecay_med * s_lhhm -
      (kgl_wt + kdecay_high + kdecay_high + kgl_hr + kmort_high) * s_lhhl
    d/dt(s_mhhl) <- kmu_r1_hr * s_mhh0 + kmu_r2_hr * s_mhh0 + kgm_r2 * s_mhml + kgm_r1 * s_mmhl + kgl_wt * s_lhhl +
      kdecay_high * s_hhhl + kdecay_med * s_mhhm -
      (kgm_wt + kdecay_med + kdecay_high + kdecay_high + kgl_hr + kmort_high) * s_mhhl
    d/dt(s_hhhl) <- kmu_r1_hr * s_hhh0 + kmu_r2_hr * s_hhh0 + kgm_r2 * s_hhml + kgm_r1 * s_hmhl + kgm_wt * s_mhhl +
      kdecay_med * s_hhhm -
      (kdecay_high + kdecay_high + kdecay_high + kgl_hr + kmort_high) * s_hhhl
    d/dt(s_000m) <- kgl_hr * s_000l + kdecay_high * s_000h -
      (kgm_hr + kdecay_med + kmu_hr_r1 + kmu_hr_r2 + kmort_med) * s_000m
    d/dt(s_l00m) <- kgl_hr * s_l00l + kdecay_med * s_m00m + kdecay_high * s_l00h -
      (kgl_wt + kgm_hr + kdecay_med + kmu_hr_r1 + kmu_hr_r2 + kmort_med) * s_l00m
    d/dt(s_m00m) <- kgl_hr * s_m00l + kgl_wt * s_l00m + kdecay_high * s_h00m + kdecay_high * s_m00h -
      (kgm_wt + kdecay_med + kgm_hr + kdecay_med + kmu_wt_r1 + kmu_wt_r2 + kmu_hr_r1 + kmu_hr_r2 +
      kmort_med) * s_m00m
    d/dt(s_h00m) <- kgl_hr * s_h00l + kgm_wt * s_m00m + kdecay_high * s_h00h -
      (kdecay_high + kgm_hr + kdecay_med + kmu_wt_r1 + kmu_wt_r2 + kmu_hr_r1 + kmu_hr_r2 + kmort_high) * s_h00m
    d/dt(s_0l0m) <- kgl_hr * s_0l0l + kmu_hr_r1 * s_000m + kdecay_med * s_0m0m + kdecay_high * s_0l0h -
      (kgl_r1 + kgm_hr + kdecay_med + kmu_hr_r2 + kmort_med) * s_0l0m
    d/dt(s_ll0m) <- kgl_hr * s_ll0l + kmu_hr_r1 * s_l00m + kdecay_med * s_ml0m + kdecay_med * s_lm0m +
      kdecay_high * s_ll0h -
      (kgl_wt + kgl_r1 + kgm_hr + kdecay_med + kmu_hr_r2 + kmort_med) * s_ll0m
    d/dt(s_ml0m) <- kgl_hr * s_ml0l + kmu_wt_r1 * s_m00m + kmu_hr_r1 * s_m00m + kgl_wt * s_ll0m +
      kdecay_high * s_hl0m + kdecay_med * s_mm0m + kdecay_high * s_ml0h -
      (kgm_wt + kdecay_med + kgl_r1 + kgm_hr + kdecay_med + kmu_wt_r2 + kmu_hr_r2 + kmort_med) * s_ml0m
    d/dt(s_hl0m) <- kgl_hr * s_hl0l + kmu_wt_r1 * s_h00m + kmu_hr_r1 * s_h00m + kgm_wt * s_ml0m +
      kdecay_med * s_hm0m + kdecay_high * s_hl0h -
      (kdecay_high + kgl_r1 + kgm_hr + kdecay_med + kmu_wt_r2 + kmu_hr_r2 + kmort_high) * s_hl0m
    d/dt(s_0m0m) <- kgl_hr * s_0m0l + kgl_r1 * s_0l0m + kdecay_high * s_0h0m + kdecay_high * s_0m0h -
      (kgm_r1 + kdecay_med + kgm_hr + kdecay_med + kmu_r1_wt + kmu_hr_r2 + kmort_med) * s_0m0m
    d/dt(s_lm0m) <- kgl_hr * s_lm0l + kgl_r1 * s_ll0m + kmu_r1_wt * s_0m0m + kdecay_med * s_mm0m +
      kdecay_high * s_lh0m + kdecay_high * s_lm0h -
      (kgl_wt + kgm_r1 + kdecay_med + kgm_hr + kdecay_med + kmu_hr_r2 + kmort_med) * s_lm0m
    d/dt(s_mm0m) <- kgl_hr * s_mm0l + kgl_r1 * s_ml0m + kgl_wt * s_lm0m + kdecay_high * s_hm0m +
      kdecay_high * s_mh0m + kdecay_high * s_mm0h -
      (kgm_wt + kdecay_med + kgm_r1 + kdecay_med + kgm_hr + kdecay_med + kmu_wt_r2 + kmu_hr_r2 +
      kmort_med) * s_mm0m
    d/dt(s_hm0m) <- kgl_hr * s_hm0l + kgl_r1 * s_hl0m + kgm_wt * s_mm0m + kdecay_high * s_hh0m +
      kdecay_high * s_hm0h -
      (kdecay_high + kgm_r1 + kdecay_med + kgm_hr + kdecay_med + kmu_wt_r2 + kmu_hr_r2 + kmort_high) * s_hm0m
    d/dt(s_0h0m) <- kgl_hr * s_0h0l + kgm_r1 * s_0m0m + kdecay_high * s_0h0h -
      (kdecay_high + kgm_hr + kdecay_med + kmu_r1_wt + kmu_hr_r2 + kmort_high) * s_0h0m
    d/dt(s_lh0m) <- kgl_hr * s_lh0l + kgm_r1 * s_lm0m + kmu_r1_wt * s_0h0m + kdecay_med * s_mh0m +
      kdecay_high * s_lh0h -
      (kgl_wt + kdecay_high + kgm_hr + kdecay_med + kmu_hr_r2 + kmort_high) * s_lh0m
    d/dt(s_mh0m) <- kgl_hr * s_mh0l + kgm_r1 * s_mm0m + kgl_wt * s_lh0m + kdecay_high * s_hh0m +
      kdecay_high * s_mh0h -
      (kgm_wt + kdecay_med + kdecay_high + kgm_hr + kdecay_med + kmu_wt_r2 + kmu_hr_r2 + kmort_high) * s_mh0m
    d/dt(s_hh0m) <- kgl_hr * s_hh0l + kgm_r1 * s_hm0m + kgm_wt * s_mh0m + kdecay_high * s_hh0h -
      (kdecay_high + kdecay_high + kgm_hr + kdecay_med + kmu_wt_r2 + kmu_hr_r2 + kmort_high) * s_hh0m
    d/dt(s_00lm) <- kgl_hr * s_00ll + kmu_hr_r2 * s_000m + kdecay_med * s_00mm + kdecay_high * s_00lh -
      (kgl_r2 + kgm_hr + kdecay_med + kmu_hr_r1 + kmort_med) * s_00lm
    d/dt(s_l0lm) <- kgl_hr * s_l0ll + kmu_hr_r2 * s_l00m + kdecay_med * s_m0lm + kdecay_med * s_l0mm +
      kdecay_high * s_l0lh -
      (kgl_wt + kgl_r2 + kgm_hr + kdecay_med + kmu_hr_r1 + kmort_med) * s_l0lm
    d/dt(s_m0lm) <- kgl_hr * s_m0ll + kmu_wt_r2 * s_m00m + kmu_hr_r2 * s_m00m + kgl_wt * s_l0lm +
      kdecay_high * s_h0lm + kdecay_med * s_m0mm + kdecay_high * s_m0lh -
      (kgm_wt + kdecay_med + kgl_r2 + kgm_hr + kdecay_med + kmu_wt_r1 + kmu_hr_r1 + kmort_med) * s_m0lm
    d/dt(s_h0lm) <- kgl_hr * s_h0ll + kmu_wt_r2 * s_h00m + kmu_hr_r2 * s_h00m + kgm_wt * s_m0lm +
      kdecay_med * s_h0mm + kdecay_high * s_h0lh -
      (kdecay_high + kgl_r2 + kgm_hr + kdecay_med + kmu_wt_r1 + kmu_hr_r1 + kmort_high) * s_h0lm
    d/dt(s_0llm) <- kgl_hr * s_0lll + kmu_hr_r2 * s_0l0m + kmu_hr_r1 * s_00lm + kdecay_med * s_0mlm +
      kdecay_med * s_0lmm + kdecay_high * s_0llh -
      (kgl_r1 + kgl_r2 + kgm_hr + kdecay_med + kmort_med) * s_0llm
    d/dt(s_lllm) <- kgl_hr * s_llll + kmu_hr_r2 * s_ll0m + kmu_hr_r1 * s_l0lm + kdecay_med * s_mllm +
      kdecay_med * s_lmlm + kdecay_med * s_llmm + kdecay_high * s_lllh -
      (kgl_wt + kgl_r1 + kgl_r2 + kgm_hr + kdecay_med + kmort_med) * s_lllm
    d/dt(s_mllm) <- kgl_hr * s_mlll + kmu_wt_r2 * s_ml0m + kmu_hr_r2 * s_ml0m + kmu_wt_r1 * s_m0lm +
      kmu_hr_r1 * s_m0lm + kgl_wt * s_lllm + kdecay_high * s_hllm + kdecay_med * s_mmlm +
      kdecay_med * s_mlmm + kdecay_high * s_mllh -
      (kgm_wt + kdecay_med + kgl_r1 + kgl_r2 + kgm_hr + kdecay_med + kmort_med) * s_mllm
    d/dt(s_hllm) <- kgl_hr * s_hlll + kmu_wt_r2 * s_hl0m + kmu_hr_r2 * s_hl0m + kmu_wt_r1 * s_h0lm +
      kmu_hr_r1 * s_h0lm + kgm_wt * s_mllm + kdecay_med * s_hmlm + kdecay_med * s_hlmm +
      kdecay_high * s_hllh -
      (kdecay_high + kgl_r1 + kgl_r2 + kgm_hr + kdecay_med + kmort_high) * s_hllm
    d/dt(s_0mlm) <- kgl_hr * s_0mll + kmu_hr_r2 * s_0m0m + kgl_r1 * s_0llm + kdecay_high * s_0hlm +
      kdecay_med * s_0mmm + kdecay_high * s_0mlh -
      (kgm_r1 + kdecay_med + kgl_r2 + kgm_hr + kdecay_med + kmu_r1_wt + kmort_med) * s_0mlm
    d/dt(s_lmlm) <- kgl_hr * s_lmll + kmu_hr_r2 * s_lm0m + kgl_r1 * s_lllm + kmu_r1_wt * s_0mlm +
      kdecay_med * s_mmlm + kdecay_high * s_lhlm + kdecay_med * s_lmmm + kdecay_high * s_lmlh -
      (kgl_wt + kgm_r1 + kdecay_med + kgl_r2 + kgm_hr + kdecay_med + kmort_med) * s_lmlm
    d/dt(s_mmlm) <- kgl_hr * s_mmll + kmu_wt_r2 * s_mm0m + kmu_hr_r2 * s_mm0m + kgl_r1 * s_mllm + kgl_wt * s_lmlm +
      kdecay_high * s_hmlm + kdecay_high * s_mhlm + kdecay_med * s_mmmm + kdecay_high * s_mmlh -
      (kgm_wt + kdecay_med + kgm_r1 + kdecay_med + kgl_r2 + kgm_hr + kdecay_med + kmort_med) * s_mmlm
    d/dt(s_hmlm) <- kgl_hr * s_hmll + kmu_wt_r2 * s_hm0m + kmu_hr_r2 * s_hm0m + kgl_r1 * s_hllm + kgm_wt * s_mmlm +
      kdecay_high * s_hhlm + kdecay_med * s_hmmm + kdecay_high * s_hmlh -
      (kdecay_high + kgm_r1 + kdecay_med + kgl_r2 + kgm_hr + kdecay_med + kmort_high) * s_hmlm
    d/dt(s_0hlm) <- kgl_hr * s_0hll + kmu_hr_r2 * s_0h0m + kgm_r1 * s_0mlm + kdecay_med * s_0hmm +
      kdecay_high * s_0hlh -
      (kdecay_high + kgl_r2 + kgm_hr + kdecay_med + kmu_r1_wt + kmort_high) * s_0hlm
    d/dt(s_lhlm) <- kgl_hr * s_lhll + kmu_hr_r2 * s_lh0m + kgm_r1 * s_lmlm + kmu_r1_wt * s_0hlm +
      kdecay_med * s_mhlm + kdecay_med * s_lhmm + kdecay_high * s_lhlh -
      (kgl_wt + kdecay_high + kgl_r2 + kgm_hr + kdecay_med + kmort_high) * s_lhlm
    d/dt(s_mhlm) <- kgl_hr * s_mhll + kmu_wt_r2 * s_mh0m + kmu_hr_r2 * s_mh0m + kgm_r1 * s_mmlm + kgl_wt * s_lhlm +
      kdecay_high * s_hhlm + kdecay_med * s_mhmm + kdecay_high * s_mhlh -
      (kgm_wt + kdecay_med + kdecay_high + kgl_r2 + kgm_hr + kdecay_med + kmort_high) * s_mhlm
    d/dt(s_hhlm) <- kgl_hr * s_hhll + kmu_wt_r2 * s_hh0m + kmu_hr_r2 * s_hh0m + kgm_r1 * s_hmlm + kgm_wt * s_mhlm +
      kdecay_med * s_hhmm + kdecay_high * s_hhlh -
      (kdecay_high + kdecay_high + kgl_r2 + kgm_hr + kdecay_med + kmort_high) * s_hhlm
    d/dt(s_00mm) <- kgl_hr * s_00ml + kgl_r2 * s_00lm + kdecay_high * s_00hm + kdecay_high * s_00mh -
      (kgm_r2 + kdecay_med + kgm_hr + kdecay_med + kmu_r2_wt + kmu_hr_r1 + kmort_med) * s_00mm
    d/dt(s_l0mm) <- kgl_hr * s_l0ml + kgl_r2 * s_l0lm + kmu_r2_wt * s_00mm + kdecay_med * s_m0mm +
      kdecay_high * s_l0hm + kdecay_high * s_l0mh -
      (kgl_wt + kgm_r2 + kdecay_med + kgm_hr + kdecay_med + kmu_hr_r1 + kmort_med) * s_l0mm
    d/dt(s_m0mm) <- kgl_hr * s_m0ml + kgl_r2 * s_m0lm + kgl_wt * s_l0mm + kdecay_high * s_h0mm +
      kdecay_high * s_m0hm + kdecay_high * s_m0mh -
      (kgm_wt + kdecay_med + kgm_r2 + kdecay_med + kgm_hr + kdecay_med + kmu_wt_r1 + kmu_hr_r1 +
      kmort_med) * s_m0mm
    d/dt(s_h0mm) <- kgl_hr * s_h0ml + kgl_r2 * s_h0lm + kgm_wt * s_m0mm + kdecay_high * s_h0hm +
      kdecay_high * s_h0mh -
      (kdecay_high + kgm_r2 + kdecay_med + kgm_hr + kdecay_med + kmu_wt_r1 + kmu_hr_r1 + kmort_high) * s_h0mm
    d/dt(s_0lmm) <- kgl_hr * s_0lml + kgl_r2 * s_0llm + kmu_hr_r1 * s_00mm + kdecay_med * s_0mmm +
      kdecay_high * s_0lhm + kdecay_high * s_0lmh -
      (kgl_r1 + kgm_r2 + kdecay_med + kgm_hr + kdecay_med + kmu_r2_wt + kmort_med) * s_0lmm
    d/dt(s_llmm) <- kgl_hr * s_llml + kgl_r2 * s_lllm + kmu_hr_r1 * s_l0mm + kmu_r2_wt * s_0lmm +
      kdecay_med * s_mlmm + kdecay_med * s_lmmm + kdecay_high * s_llhm + kdecay_high * s_llmh -
      (kgl_wt + kgl_r1 + kgm_r2 + kdecay_med + kgm_hr + kdecay_med + kmort_med) * s_llmm
    d/dt(s_mlmm) <- kgl_hr * s_mlml + kgl_r2 * s_mllm + kmu_wt_r1 * s_m0mm + kmu_hr_r1 * s_m0mm + kgl_wt * s_llmm +
      kdecay_high * s_hlmm + kdecay_med * s_mmmm + kdecay_high * s_mlhm + kdecay_high * s_mlmh -
      (kgm_wt + kdecay_med + kgl_r1 + kgm_r2 + kdecay_med + kgm_hr + kdecay_med + kmort_med) * s_mlmm
    d/dt(s_hlmm) <- kgl_hr * s_hlml + kgl_r2 * s_hllm + kmu_wt_r1 * s_h0mm + kmu_hr_r1 * s_h0mm + kgm_wt * s_mlmm +
      kdecay_med * s_hmmm + kdecay_high * s_hlhm + kdecay_high * s_hlmh -
      (kdecay_high + kgl_r1 + kgm_r2 + kdecay_med + kgm_hr + kdecay_med + kmort_high) * s_hlmm
    d/dt(s_0mmm) <- kgl_hr * s_0mml + kgl_r2 * s_0mlm + kgl_r1 * s_0lmm + kdecay_high * s_0hmm +
      kdecay_high * s_0mhm + kdecay_high * s_0mmh -
      (kgm_r1 + kdecay_med + kgm_r2 + kdecay_med + kgm_hr + kdecay_med + kmu_r1_wt + kmu_r2_wt +
      kmort_med) * s_0mmm
    d/dt(s_lmmm) <- kgl_hr * s_lmml + kgl_r2 * s_lmlm + kgl_r1 * s_llmm + kmu_r1_wt * s_0mmm + kmu_r2_wt * s_0mmm +
      kdecay_med * s_mmmm + kdecay_high * s_lhmm + kdecay_high * s_lmhm + kdecay_high * s_lmmh -
      (kgl_wt + kgm_r1 + kdecay_med + kgm_r2 + kdecay_med + kgm_hr + kdecay_med + kmort_med) * s_lmmm
    d/dt(s_mmmm) <- kgl_hr * s_mmml + kgl_r2 * s_mmlm + kgl_r1 * s_mlmm + kgl_wt * s_lmmm + kdecay_high * s_hmmm +
      kdecay_high * s_mhmm + kdecay_high * s_mmhm + kdecay_high * s_mmmh -
      (kgm_wt + kdecay_med + kgm_r1 + kdecay_med + kgm_r2 + kdecay_med + kgm_hr + kdecay_med +
      kmort_med) * s_mmmm
    d/dt(s_hmmm) <- kgl_hr * s_hmml + kgl_r2 * s_hmlm + kgl_r1 * s_hlmm + kgm_wt * s_mmmm + kdecay_high * s_hhmm +
      kdecay_high * s_hmhm + kdecay_high * s_hmmh -
      (kdecay_high + kgm_r1 + kdecay_med + kgm_r2 + kdecay_med + kgm_hr + kdecay_med + kmort_high) * s_hmmm
    d/dt(s_0hmm) <- kgl_hr * s_0hml + kgl_r2 * s_0hlm + kgm_r1 * s_0mmm + kdecay_high * s_0hhm +
      kdecay_high * s_0hmh -
      (kdecay_high + kgm_r2 + kdecay_med + kgm_hr + kdecay_med + kmu_r1_wt + kmu_r2_wt + kmort_high) * s_0hmm
    d/dt(s_lhmm) <- kgl_hr * s_lhml + kgl_r2 * s_lhlm + kgm_r1 * s_lmmm + kmu_r1_wt * s_0hmm + kmu_r2_wt * s_0hmm +
      kdecay_med * s_mhmm + kdecay_high * s_lhhm + kdecay_high * s_lhmh -
      (kgl_wt + kdecay_high + kgm_r2 + kdecay_med + kgm_hr + kdecay_med + kmort_high) * s_lhmm
    d/dt(s_mhmm) <- kgl_hr * s_mhml + kgl_r2 * s_mhlm + kgm_r1 * s_mmmm + kgl_wt * s_lhmm + kdecay_high * s_hhmm +
      kdecay_high * s_mhhm + kdecay_high * s_mhmh -
      (kgm_wt + kdecay_med + kdecay_high + kgm_r2 + kdecay_med + kgm_hr + kdecay_med + kmort_high) * s_mhmm
    d/dt(s_hhmm) <- kgl_hr * s_hhml + kgl_r2 * s_hhlm + kgm_r1 * s_hmmm + kgm_wt * s_mhmm + kdecay_high * s_hhhm +
      kdecay_high * s_hhmh -
      (kdecay_high + kdecay_high + kgm_r2 + kdecay_med + kgm_hr + kdecay_med + kmort_high) * s_hhmm
    d/dt(s_00hm) <- kgl_hr * s_00hl + kgm_r2 * s_00mm + kdecay_high * s_00hh -
      (kdecay_high + kgm_hr + kdecay_med + kmu_r2_wt + kmu_hr_r1 + kmort_high) * s_00hm
    d/dt(s_l0hm) <- kgl_hr * s_l0hl + kgm_r2 * s_l0mm + kmu_r2_wt * s_00hm + kdecay_med * s_m0hm +
      kdecay_high * s_l0hh -
      (kgl_wt + kdecay_high + kgm_hr + kdecay_med + kmu_hr_r1 + kmort_high) * s_l0hm
    d/dt(s_m0hm) <- kgl_hr * s_m0hl + kgm_r2 * s_m0mm + kgl_wt * s_l0hm + kdecay_high * s_h0hm +
      kdecay_high * s_m0hh -
      (kgm_wt + kdecay_med + kdecay_high + kgm_hr + kdecay_med + kmu_wt_r1 + kmu_hr_r1 + kmort_high) * s_m0hm
    d/dt(s_h0hm) <- kgl_hr * s_h0hl + kgm_r2 * s_h0mm + kgm_wt * s_m0hm + kdecay_high * s_h0hh -
      (kdecay_high + kdecay_high + kgm_hr + kdecay_med + kmu_wt_r1 + kmu_hr_r1 + kmort_high) * s_h0hm
    d/dt(s_0lhm) <- kgl_hr * s_0lhl + kgm_r2 * s_0lmm + kmu_hr_r1 * s_00hm + kdecay_med * s_0mhm +
      kdecay_high * s_0lhh -
      (kgl_r1 + kdecay_high + kgm_hr + kdecay_med + kmu_r2_wt + kmort_high) * s_0lhm
    d/dt(s_llhm) <- kgl_hr * s_llhl + kgm_r2 * s_llmm + kmu_hr_r1 * s_l0hm + kmu_r2_wt * s_0lhm +
      kdecay_med * s_mlhm + kdecay_med * s_lmhm + kdecay_high * s_llhh -
      (kgl_wt + kgl_r1 + kdecay_high + kgm_hr + kdecay_med + kmort_high) * s_llhm
    d/dt(s_mlhm) <- kgl_hr * s_mlhl + kgm_r2 * s_mlmm + kmu_wt_r1 * s_m0hm + kmu_hr_r1 * s_m0hm + kgl_wt * s_llhm +
      kdecay_high * s_hlhm + kdecay_med * s_mmhm + kdecay_high * s_mlhh -
      (kgm_wt + kdecay_med + kgl_r1 + kdecay_high + kgm_hr + kdecay_med + kmort_high) * s_mlhm
    d/dt(s_hlhm) <- kgl_hr * s_hlhl + kgm_r2 * s_hlmm + kmu_wt_r1 * s_h0hm + kmu_hr_r1 * s_h0hm + kgm_wt * s_mlhm +
      kdecay_med * s_hmhm + kdecay_high * s_hlhh -
      (kdecay_high + kgl_r1 + kdecay_high + kgm_hr + kdecay_med + kmort_high) * s_hlhm
    d/dt(s_0mhm) <- kgl_hr * s_0mhl + kgm_r2 * s_0mmm + kgl_r1 * s_0lhm + kdecay_high * s_0hhm +
      kdecay_high * s_0mhh -
      (kgm_r1 + kdecay_med + kdecay_high + kgm_hr + kdecay_med + kmu_r1_wt + kmu_r2_wt + kmort_high) * s_0mhm
    d/dt(s_lmhm) <- kgl_hr * s_lmhl + kgm_r2 * s_lmmm + kgl_r1 * s_llhm + kmu_r1_wt * s_0mhm + kmu_r2_wt * s_0mhm +
      kdecay_med * s_mmhm + kdecay_high * s_lhhm + kdecay_high * s_lmhh -
      (kgl_wt + kgm_r1 + kdecay_med + kdecay_high + kgm_hr + kdecay_med + kmort_high) * s_lmhm
    d/dt(s_mmhm) <- kgl_hr * s_mmhl + kgm_r2 * s_mmmm + kgl_r1 * s_mlhm + kgl_wt * s_lmhm + kdecay_high * s_hmhm +
      kdecay_high * s_mhhm + kdecay_high * s_mmhh -
      (kgm_wt + kdecay_med + kgm_r1 + kdecay_med + kdecay_high + kgm_hr + kdecay_med + kmort_high) * s_mmhm
    d/dt(s_hmhm) <- kgl_hr * s_hmhl + kgm_r2 * s_hmmm + kgl_r1 * s_hlhm + kgm_wt * s_mmhm + kdecay_high * s_hhhm +
      kdecay_high * s_hmhh -
      (kdecay_high + kgm_r1 + kdecay_med + kdecay_high + kgm_hr + kdecay_med + kmort_high) * s_hmhm
    d/dt(s_0hhm) <- kgl_hr * s_0hhl + kgm_r2 * s_0hmm + kgm_r1 * s_0mhm + kdecay_high * s_0hhh -
      (kdecay_high + kdecay_high + kgm_hr + kdecay_med + kmu_r1_wt + kmu_r2_wt + kmort_high) * s_0hhm
    d/dt(s_lhhm) <- kgl_hr * s_lhhl + kgm_r2 * s_lhmm + kgm_r1 * s_lmhm + kmu_r1_wt * s_0hhm + kmu_r2_wt * s_0hhm +
      kdecay_med * s_mhhm + kdecay_high * s_lhhh -
      (kgl_wt + kdecay_high + kdecay_high + kgm_hr + kdecay_med + kmort_high) * s_lhhm
    d/dt(s_mhhm) <- kgl_hr * s_mhhl + kgm_r2 * s_mhmm + kgm_r1 * s_mmhm + kgl_wt * s_lhhm + kdecay_high * s_hhhm +
      kdecay_high * s_mhhh -
      (kgm_wt + kdecay_med + kdecay_high + kdecay_high + kgm_hr + kdecay_med + kmort_high) * s_mhhm
    d/dt(s_hhhm) <- kgl_hr * s_hhhl + kgm_r2 * s_hhmm + kgm_r1 * s_hmhm + kgm_wt * s_mhhm + kdecay_high * s_hhhh -
      (kdecay_high + kdecay_high + kdecay_high + kgm_hr + kdecay_med + kmort_high) * s_hhhm
    d/dt(s_000h) <- kgm_hr * s_000m -
      (kdecay_high + kmu_hr_r1 + kmu_hr_r2 + kmort_high) * s_000h
    d/dt(s_l00h) <- kgm_hr * s_l00m + kdecay_med * s_m00h -
      (kgl_wt + kdecay_high + kmu_hr_r1 + kmu_hr_r2 + kmort_high) * s_l00h
    d/dt(s_m00h) <- kgm_hr * s_m00m + kgl_wt * s_l00h + kdecay_high * s_h00h -
      (kgm_wt + kdecay_med + kdecay_high + kmu_wt_r1 + kmu_wt_r2 + kmu_hr_r1 + kmu_hr_r2 + kmort_high) * s_m00h
    d/dt(s_h00h) <- kgm_hr * s_h00m + kgm_wt * s_m00h -
      (kdecay_high + kdecay_high + kmu_wt_r1 + kmu_wt_r2 + kmu_hr_r1 + kmu_hr_r2 + kmort_high) * s_h00h
    d/dt(s_0l0h) <- kgm_hr * s_0l0m + kmu_hr_r1 * s_000h + kdecay_med * s_0m0h -
      (kgl_r1 + kdecay_high + kmu_hr_r2 + kmort_high) * s_0l0h
    d/dt(s_ll0h) <- kgm_hr * s_ll0m + kmu_hr_r1 * s_l00h + kdecay_med * s_ml0h + kdecay_med * s_lm0h -
      (kgl_wt + kgl_r1 + kdecay_high + kmu_hr_r2 + kmort_high) * s_ll0h
    d/dt(s_ml0h) <- kgm_hr * s_ml0m + kmu_wt_r1 * s_m00h + kmu_hr_r1 * s_m00h + kgl_wt * s_ll0h +
      kdecay_high * s_hl0h + kdecay_med * s_mm0h -
      (kgm_wt + kdecay_med + kgl_r1 + kdecay_high + kmu_wt_r2 + kmu_hr_r2 + kmort_high) * s_ml0h
    d/dt(s_hl0h) <- kgm_hr * s_hl0m + kmu_wt_r1 * s_h00h + kmu_hr_r1 * s_h00h + kgm_wt * s_ml0h +
      kdecay_med * s_hm0h -
      (kdecay_high + kgl_r1 + kdecay_high + kmu_wt_r2 + kmu_hr_r2 + kmort_high) * s_hl0h
    d/dt(s_0m0h) <- kgm_hr * s_0m0m + kgl_r1 * s_0l0h + kdecay_high * s_0h0h -
      (kgm_r1 + kdecay_med + kdecay_high + kmu_r1_wt + kmu_hr_r2 + kmort_high) * s_0m0h
    d/dt(s_lm0h) <- kgm_hr * s_lm0m + kgl_r1 * s_ll0h + kmu_r1_wt * s_0m0h + kdecay_med * s_mm0h +
      kdecay_high * s_lh0h -
      (kgl_wt + kgm_r1 + kdecay_med + kdecay_high + kmu_hr_r2 + kmort_high) * s_lm0h
    d/dt(s_mm0h) <- kgm_hr * s_mm0m + kgl_r1 * s_ml0h + kgl_wt * s_lm0h + kdecay_high * s_hm0h +
      kdecay_high * s_mh0h -
      (kgm_wt + kdecay_med + kgm_r1 + kdecay_med + kdecay_high + kmu_wt_r2 + kmu_hr_r2 + kmort_high) * s_mm0h
    d/dt(s_hm0h) <- kgm_hr * s_hm0m + kgl_r1 * s_hl0h + kgm_wt * s_mm0h + kdecay_high * s_hh0h -
      (kdecay_high + kgm_r1 + kdecay_med + kdecay_high + kmu_wt_r2 + kmu_hr_r2 + kmort_high) * s_hm0h
    d/dt(s_0h0h) <- kgm_hr * s_0h0m + kgm_r1 * s_0m0h -
      (kdecay_high + kdecay_high + kmu_r1_wt + kmu_hr_r2 + kmort_high) * s_0h0h
    d/dt(s_lh0h) <- kgm_hr * s_lh0m + kgm_r1 * s_lm0h + kmu_r1_wt * s_0h0h + kdecay_med * s_mh0h -
      (kgl_wt + kdecay_high + kdecay_high + kmu_hr_r2 + kmort_high) * s_lh0h
    d/dt(s_mh0h) <- kgm_hr * s_mh0m + kgm_r1 * s_mm0h + kgl_wt * s_lh0h + kdecay_high * s_hh0h -
      (kgm_wt + kdecay_med + kdecay_high + kdecay_high + kmu_wt_r2 + kmu_hr_r2 + kmort_high) * s_mh0h
    d/dt(s_hh0h) <- kgm_hr * s_hh0m + kgm_r1 * s_hm0h + kgm_wt * s_mh0h -
      (kdecay_high + kdecay_high + kdecay_high + kmu_wt_r2 + kmu_hr_r2 + kmort_high) * s_hh0h
    d/dt(s_00lh) <- kgm_hr * s_00lm + kmu_hr_r2 * s_000h + kdecay_med * s_00mh -
      (kgl_r2 + kdecay_high + kmu_hr_r1 + kmort_high) * s_00lh
    d/dt(s_l0lh) <- kgm_hr * s_l0lm + kmu_hr_r2 * s_l00h + kdecay_med * s_m0lh + kdecay_med * s_l0mh -
      (kgl_wt + kgl_r2 + kdecay_high + kmu_hr_r1 + kmort_high) * s_l0lh
    d/dt(s_m0lh) <- kgm_hr * s_m0lm + kmu_wt_r2 * s_m00h + kmu_hr_r2 * s_m00h + kgl_wt * s_l0lh +
      kdecay_high * s_h0lh + kdecay_med * s_m0mh -
      (kgm_wt + kdecay_med + kgl_r2 + kdecay_high + kmu_wt_r1 + kmu_hr_r1 + kmort_high) * s_m0lh
    d/dt(s_h0lh) <- kgm_hr * s_h0lm + kmu_wt_r2 * s_h00h + kmu_hr_r2 * s_h00h + kgm_wt * s_m0lh +
      kdecay_med * s_h0mh -
      (kdecay_high + kgl_r2 + kdecay_high + kmu_wt_r1 + kmu_hr_r1 + kmort_high) * s_h0lh
    d/dt(s_0llh) <- kgm_hr * s_0llm + kmu_hr_r2 * s_0l0h + kmu_hr_r1 * s_00lh + kdecay_med * s_0mlh +
      kdecay_med * s_0lmh -
      (kgl_r1 + kgl_r2 + kdecay_high + kmort_high) * s_0llh
    d/dt(s_lllh) <- kgm_hr * s_lllm + kmu_hr_r2 * s_ll0h + kmu_hr_r1 * s_l0lh + kdecay_med * s_mllh +
      kdecay_med * s_lmlh + kdecay_med * s_llmh -
      (kgl_wt + kgl_r1 + kgl_r2 + kdecay_high + kmort_high) * s_lllh
    d/dt(s_mllh) <- kgm_hr * s_mllm + kmu_wt_r2 * s_ml0h + kmu_hr_r2 * s_ml0h + kmu_wt_r1 * s_m0lh +
      kmu_hr_r1 * s_m0lh + kgl_wt * s_lllh + kdecay_high * s_hllh + kdecay_med * s_mmlh +
      kdecay_med * s_mlmh -
      (kgm_wt + kdecay_med + kgl_r1 + kgl_r2 + kdecay_high + kmort_high) * s_mllh
    d/dt(s_hllh) <- kgm_hr * s_hllm + kmu_wt_r2 * s_hl0h + kmu_hr_r2 * s_hl0h + kmu_wt_r1 * s_h0lh +
      kmu_hr_r1 * s_h0lh + kgm_wt * s_mllh + kdecay_med * s_hmlh + kdecay_med * s_hlmh -
      (kdecay_high + kgl_r1 + kgl_r2 + kdecay_high + kmort_high) * s_hllh
    d/dt(s_0mlh) <- kgm_hr * s_0mlm + kmu_hr_r2 * s_0m0h + kgl_r1 * s_0llh + kdecay_high * s_0hlh +
      kdecay_med * s_0mmh -
      (kgm_r1 + kdecay_med + kgl_r2 + kdecay_high + kmu_r1_wt + kmort_high) * s_0mlh
    d/dt(s_lmlh) <- kgm_hr * s_lmlm + kmu_hr_r2 * s_lm0h + kgl_r1 * s_lllh + kmu_r1_wt * s_0mlh +
      kdecay_med * s_mmlh + kdecay_high * s_lhlh + kdecay_med * s_lmmh -
      (kgl_wt + kgm_r1 + kdecay_med + kgl_r2 + kdecay_high + kmort_high) * s_lmlh
    d/dt(s_mmlh) <- kgm_hr * s_mmlm + kmu_wt_r2 * s_mm0h + kmu_hr_r2 * s_mm0h + kgl_r1 * s_mllh + kgl_wt * s_lmlh +
      kdecay_high * s_hmlh + kdecay_high * s_mhlh + kdecay_med * s_mmmh -
      (kgm_wt + kdecay_med + kgm_r1 + kdecay_med + kgl_r2 + kdecay_high + kmort_high) * s_mmlh
    d/dt(s_hmlh) <- kgm_hr * s_hmlm + kmu_wt_r2 * s_hm0h + kmu_hr_r2 * s_hm0h + kgl_r1 * s_hllh + kgm_wt * s_mmlh +
      kdecay_high * s_hhlh + kdecay_med * s_hmmh -
      (kdecay_high + kgm_r1 + kdecay_med + kgl_r2 + kdecay_high + kmort_high) * s_hmlh
    d/dt(s_0hlh) <- kgm_hr * s_0hlm + kmu_hr_r2 * s_0h0h + kgm_r1 * s_0mlh + kdecay_med * s_0hmh -
      (kdecay_high + kgl_r2 + kdecay_high + kmu_r1_wt + kmort_high) * s_0hlh
    d/dt(s_lhlh) <- kgm_hr * s_lhlm + kmu_hr_r2 * s_lh0h + kgm_r1 * s_lmlh + kmu_r1_wt * s_0hlh +
      kdecay_med * s_mhlh + kdecay_med * s_lhmh -
      (kgl_wt + kdecay_high + kgl_r2 + kdecay_high + kmort_high) * s_lhlh
    d/dt(s_mhlh) <- kgm_hr * s_mhlm + kmu_wt_r2 * s_mh0h + kmu_hr_r2 * s_mh0h + kgm_r1 * s_mmlh + kgl_wt * s_lhlh +
      kdecay_high * s_hhlh + kdecay_med * s_mhmh -
      (kgm_wt + kdecay_med + kdecay_high + kgl_r2 + kdecay_high + kmort_high) * s_mhlh
    d/dt(s_hhlh) <- kgm_hr * s_hhlm + kmu_wt_r2 * s_hh0h + kmu_hr_r2 * s_hh0h + kgm_r1 * s_hmlh + kgm_wt * s_mhlh +
      kdecay_med * s_hhmh -
      (kdecay_high + kdecay_high + kgl_r2 + kdecay_high + kmort_high) * s_hhlh
    d/dt(s_00mh) <- kgm_hr * s_00mm + kgl_r2 * s_00lh + kdecay_high * s_00hh -
      (kgm_r2 + kdecay_med + kdecay_high + kmu_r2_wt + kmu_hr_r1 + kmort_high) * s_00mh
    d/dt(s_l0mh) <- kgm_hr * s_l0mm + kgl_r2 * s_l0lh + kmu_r2_wt * s_00mh + kdecay_med * s_m0mh +
      kdecay_high * s_l0hh -
      (kgl_wt + kgm_r2 + kdecay_med + kdecay_high + kmu_hr_r1 + kmort_high) * s_l0mh
    d/dt(s_m0mh) <- kgm_hr * s_m0mm + kgl_r2 * s_m0lh + kgl_wt * s_l0mh + kdecay_high * s_h0mh +
      kdecay_high * s_m0hh -
      (kgm_wt + kdecay_med + kgm_r2 + kdecay_med + kdecay_high + kmu_wt_r1 + kmu_hr_r1 + kmort_high) * s_m0mh
    d/dt(s_h0mh) <- kgm_hr * s_h0mm + kgl_r2 * s_h0lh + kgm_wt * s_m0mh + kdecay_high * s_h0hh -
      (kdecay_high + kgm_r2 + kdecay_med + kdecay_high + kmu_wt_r1 + kmu_hr_r1 + kmort_high) * s_h0mh
    d/dt(s_0lmh) <- kgm_hr * s_0lmm + kgl_r2 * s_0llh + kmu_hr_r1 * s_00mh + kdecay_med * s_0mmh +
      kdecay_high * s_0lhh -
      (kgl_r1 + kgm_r2 + kdecay_med + kdecay_high + kmu_r2_wt + kmort_high) * s_0lmh
    d/dt(s_llmh) <- kgm_hr * s_llmm + kgl_r2 * s_lllh + kmu_hr_r1 * s_l0mh + kmu_r2_wt * s_0lmh +
      kdecay_med * s_mlmh + kdecay_med * s_lmmh + kdecay_high * s_llhh -
      (kgl_wt + kgl_r1 + kgm_r2 + kdecay_med + kdecay_high + kmort_high) * s_llmh
    d/dt(s_mlmh) <- kgm_hr * s_mlmm + kgl_r2 * s_mllh + kmu_wt_r1 * s_m0mh + kmu_hr_r1 * s_m0mh + kgl_wt * s_llmh +
      kdecay_high * s_hlmh + kdecay_med * s_mmmh + kdecay_high * s_mlhh -
      (kgm_wt + kdecay_med + kgl_r1 + kgm_r2 + kdecay_med + kdecay_high + kmort_high) * s_mlmh
    d/dt(s_hlmh) <- kgm_hr * s_hlmm + kgl_r2 * s_hllh + kmu_wt_r1 * s_h0mh + kmu_hr_r1 * s_h0mh + kgm_wt * s_mlmh +
      kdecay_med * s_hmmh + kdecay_high * s_hlhh -
      (kdecay_high + kgl_r1 + kgm_r2 + kdecay_med + kdecay_high + kmort_high) * s_hlmh
    d/dt(s_0mmh) <- kgm_hr * s_0mmm + kgl_r2 * s_0mlh + kgl_r1 * s_0lmh + kdecay_high * s_0hmh +
      kdecay_high * s_0mhh -
      (kgm_r1 + kdecay_med + kgm_r2 + kdecay_med + kdecay_high + kmu_r1_wt + kmu_r2_wt + kmort_high) * s_0mmh
    d/dt(s_lmmh) <- kgm_hr * s_lmmm + kgl_r2 * s_lmlh + kgl_r1 * s_llmh + kmu_r1_wt * s_0mmh + kmu_r2_wt * s_0mmh +
      kdecay_med * s_mmmh + kdecay_high * s_lhmh + kdecay_high * s_lmhh -
      (kgl_wt + kgm_r1 + kdecay_med + kgm_r2 + kdecay_med + kdecay_high + kmort_high) * s_lmmh
    d/dt(s_mmmh) <- kgm_hr * s_mmmm + kgl_r2 * s_mmlh + kgl_r1 * s_mlmh + kgl_wt * s_lmmh + kdecay_high * s_hmmh +
      kdecay_high * s_mhmh + kdecay_high * s_mmhh -
      (kgm_wt + kdecay_med + kgm_r1 + kdecay_med + kgm_r2 + kdecay_med + kdecay_high + kmort_high) * s_mmmh
    d/dt(s_hmmh) <- kgm_hr * s_hmmm + kgl_r2 * s_hmlh + kgl_r1 * s_hlmh + kgm_wt * s_mmmh + kdecay_high * s_hhmh +
      kdecay_high * s_hmhh -
      (kdecay_high + kgm_r1 + kdecay_med + kgm_r2 + kdecay_med + kdecay_high + kmort_high) * s_hmmh
    d/dt(s_0hmh) <- kgm_hr * s_0hmm + kgl_r2 * s_0hlh + kgm_r1 * s_0mmh + kdecay_high * s_0hhh -
      (kdecay_high + kgm_r2 + kdecay_med + kdecay_high + kmu_r1_wt + kmu_r2_wt + kmort_high) * s_0hmh
    d/dt(s_lhmh) <- kgm_hr * s_lhmm + kgl_r2 * s_lhlh + kgm_r1 * s_lmmh + kmu_r1_wt * s_0hmh + kmu_r2_wt * s_0hmh +
      kdecay_med * s_mhmh + kdecay_high * s_lhhh -
      (kgl_wt + kdecay_high + kgm_r2 + kdecay_med + kdecay_high + kmort_high) * s_lhmh
    d/dt(s_mhmh) <- kgm_hr * s_mhmm + kgl_r2 * s_mhlh + kgm_r1 * s_mmmh + kgl_wt * s_lhmh + kdecay_high * s_hhmh +
      kdecay_high * s_mhhh -
      (kgm_wt + kdecay_med + kdecay_high + kgm_r2 + kdecay_med + kdecay_high + kmort_high) * s_mhmh
    d/dt(s_hhmh) <- kgm_hr * s_hhmm + kgl_r2 * s_hhlh + kgm_r1 * s_hmmh + kgm_wt * s_mhmh + kdecay_high * s_hhhh -
      (kdecay_high + kdecay_high + kgm_r2 + kdecay_med + kdecay_high + kmort_high) * s_hhmh
    d/dt(s_00hh) <- kgm_hr * s_00hm + kgm_r2 * s_00mh -
      (kdecay_high + kdecay_high + kmu_r2_wt + kmu_hr_r1 + kmort_high) * s_00hh
    d/dt(s_l0hh) <- kgm_hr * s_l0hm + kgm_r2 * s_l0mh + kmu_r2_wt * s_00hh + kdecay_med * s_m0hh -
      (kgl_wt + kdecay_high + kdecay_high + kmu_hr_r1 + kmort_high) * s_l0hh
    d/dt(s_m0hh) <- kgm_hr * s_m0hm + kgm_r2 * s_m0mh + kgl_wt * s_l0hh + kdecay_high * s_h0hh -
      (kgm_wt + kdecay_med + kdecay_high + kdecay_high + kmu_wt_r1 + kmu_hr_r1 + kmort_high) * s_m0hh
    d/dt(s_h0hh) <- kgm_hr * s_h0hm + kgm_r2 * s_h0mh + kgm_wt * s_m0hh -
      (kdecay_high + kdecay_high + kdecay_high + kmu_wt_r1 + kmu_hr_r1 + kmort_high) * s_h0hh
    d/dt(s_0lhh) <- kgm_hr * s_0lhm + kgm_r2 * s_0lmh + kmu_hr_r1 * s_00hh + kdecay_med * s_0mhh -
      (kgl_r1 + kdecay_high + kdecay_high + kmu_r2_wt + kmort_high) * s_0lhh
    d/dt(s_llhh) <- kgm_hr * s_llhm + kgm_r2 * s_llmh + kmu_hr_r1 * s_l0hh + kmu_r2_wt * s_0lhh +
      kdecay_med * s_mlhh + kdecay_med * s_lmhh -
      (kgl_wt + kgl_r1 + kdecay_high + kdecay_high + kmort_high) * s_llhh
    d/dt(s_mlhh) <- kgm_hr * s_mlhm + kgm_r2 * s_mlmh + kmu_wt_r1 * s_m0hh + kmu_hr_r1 * s_m0hh + kgl_wt * s_llhh +
      kdecay_high * s_hlhh + kdecay_med * s_mmhh -
      (kgm_wt + kdecay_med + kgl_r1 + kdecay_high + kdecay_high + kmort_high) * s_mlhh
    d/dt(s_hlhh) <- kgm_hr * s_hlhm + kgm_r2 * s_hlmh + kmu_wt_r1 * s_h0hh + kmu_hr_r1 * s_h0hh + kgm_wt * s_mlhh +
      kdecay_med * s_hmhh -
      (kdecay_high + kgl_r1 + kdecay_high + kdecay_high + kmort_high) * s_hlhh
    d/dt(s_0mhh) <- kgm_hr * s_0mhm + kgm_r2 * s_0mmh + kgl_r1 * s_0lhh + kdecay_high * s_0hhh -
      (kgm_r1 + kdecay_med + kdecay_high + kdecay_high + kmu_r1_wt + kmu_r2_wt + kmort_high) * s_0mhh
    d/dt(s_lmhh) <- kgm_hr * s_lmhm + kgm_r2 * s_lmmh + kgl_r1 * s_llhh + kmu_r1_wt * s_0mhh + kmu_r2_wt * s_0mhh +
      kdecay_med * s_mmhh + kdecay_high * s_lhhh -
      (kgl_wt + kgm_r1 + kdecay_med + kdecay_high + kdecay_high + kmort_high) * s_lmhh
    d/dt(s_mmhh) <- kgm_hr * s_mmhm + kgm_r2 * s_mmmh + kgl_r1 * s_mlhh + kgl_wt * s_lmhh + kdecay_high * s_hmhh +
      kdecay_high * s_mhhh -
      (kgm_wt + kdecay_med + kgm_r1 + kdecay_med + kdecay_high + kdecay_high + kmort_high) * s_mmhh
    d/dt(s_hmhh) <- kgm_hr * s_hmhm + kgm_r2 * s_hmmh + kgl_r1 * s_hlhh + kgm_wt * s_mmhh + kdecay_high * s_hhhh -
      (kdecay_high + kgm_r1 + kdecay_med + kdecay_high + kdecay_high + kmort_high) * s_hmhh
    d/dt(s_0hhh) <- kgm_hr * s_0hhm + kgm_r2 * s_0hmh + kgm_r1 * s_0mhh -
      (kdecay_high + kdecay_high + kdecay_high + kmu_r1_wt + kmu_r2_wt + kmort_high) * s_0hhh
    d/dt(s_lhhh) <- kgm_hr * s_lhhm + kgm_r2 * s_lhmh + kgm_r1 * s_lmhh + kmu_r1_wt * s_0hhh + kmu_r2_wt * s_0hhh +
      kdecay_med * s_mhhh -
      (kgl_wt + kdecay_high + kdecay_high + kdecay_high + kmort_high) * s_lhhh
    d/dt(s_mhhh) <- kgm_hr * s_mhhm + kgm_r2 * s_mhmh + kgm_r1 * s_mmhh + kgl_wt * s_lhhh + kdecay_high * s_hhhh -
      (kgm_wt + kdecay_med + kdecay_high + kdecay_high + kdecay_high + kmort_high) * s_mhhh
    d/dt(s_hhhh) <- kgm_hr * s_hhhm + kgm_r2 * s_hhmh + kgm_r1 * s_hmhh + kgm_wt * s_mhhh -
      (kdecay_high + kdecay_high + kdecay_high + kdecay_high + kmort_high) * s_hhhh
    d/dt(s_death) <- kmort_low * (s_0000 + s_l000 + s_0l00 + s_ll00 + s_00l0 + s_l0l0 + s_0ll0 + s_lll0 + s_000l + s_l00l +
        s_0l0l + s_ll0l + s_00ll + s_l0ll + s_0lll + s_llll) +
      kmort_med * (s_m000 + s_ml00 + s_0m00 + s_lm00 + s_mm00 + s_m0l0 + s_mll0 + s_0ml0 + s_lml0 + s_mml0 +
        s_00m0 + s_l0m0 + s_m0m0 + s_0lm0 + s_llm0 + s_mlm0 + s_0mm0 + s_lmm0 + s_mmm0 + s_m00l +
        s_ml0l + s_0m0l + s_lm0l + s_mm0l + s_m0ll + s_mlll + s_0mll + s_lmll + s_mmll + s_00ml +
        s_l0ml + s_m0ml + s_0lml + s_llml + s_mlml + s_0mml + s_lmml + s_mmml + s_000m + s_l00m +
        s_m00m + s_0l0m + s_ll0m + s_ml0m + s_0m0m + s_lm0m + s_mm0m + s_00lm + s_l0lm + s_m0lm +
        s_0llm + s_lllm + s_mllm + s_0mlm + s_lmlm + s_mmlm + s_00mm + s_l0mm + s_m0mm + s_0lmm +
        s_llmm + s_mlmm + s_0mmm + s_lmmm + s_mmmm) +
      kmort_high * (s_h000 + s_hl00 + s_hm00 + s_0h00 + s_lh00 + s_mh00 + s_hh00 + s_h0l0 + s_hll0 + s_hml0 +
        s_0hl0 + s_lhl0 + s_mhl0 + s_hhl0 + s_h0m0 + s_hlm0 + s_hmm0 + s_0hm0 + s_lhm0 + s_mhm0 +
        s_hhm0 + s_00h0 + s_l0h0 + s_m0h0 + s_h0h0 + s_0lh0 + s_llh0 + s_mlh0 + s_hlh0 + s_0mh0 +
        s_lmh0 + s_mmh0 + s_hmh0 + s_0hh0 + s_lhh0 + s_mhh0 + s_hhh0 + s_h00l + s_hl0l + s_hm0l +
        s_0h0l + s_lh0l + s_mh0l + s_hh0l + s_h0ll + s_hlll + s_hmll + s_0hll + s_lhll + s_mhll +
        s_hhll + s_h0ml + s_hlml + s_hmml + s_0hml + s_lhml + s_mhml + s_hhml + s_00hl + s_l0hl +
        s_m0hl + s_h0hl + s_0lhl + s_llhl + s_mlhl + s_hlhl + s_0mhl + s_lmhl + s_mmhl + s_hmhl +
        s_0hhl + s_lhhl + s_mhhl + s_hhhl + s_h00m + s_hl0m + s_hm0m + s_0h0m + s_lh0m + s_mh0m +
        s_hh0m + s_h0lm + s_hllm + s_hmlm + s_0hlm + s_lhlm + s_mhlm + s_hhlm + s_h0mm + s_hlmm +
        s_hmmm + s_0hmm + s_lhmm + s_mhmm + s_hhmm + s_00hm + s_l0hm + s_m0hm + s_h0hm + s_0lhm +
        s_llhm + s_mlhm + s_hlhm + s_0mhm + s_lmhm + s_mmhm + s_hmhm + s_0hhm + s_lhhm + s_mhhm +
        s_hhhm + s_000h + s_l00h + s_m00h + s_h00h + s_0l0h + s_ll0h + s_ml0h + s_hl0h + s_0m0h +
        s_lm0h + s_mm0h + s_hm0h + s_0h0h + s_lh0h + s_mh0h + s_hh0h + s_00lh + s_l0lh + s_m0lh +
        s_h0lh + s_0llh + s_lllh + s_mllh + s_hllh + s_0mlh + s_lmlh + s_mmlh + s_hmlh + s_0hlh +
        s_lhlh + s_mhlh + s_hhlh + s_00mh + s_l0mh + s_m0mh + s_h0mh + s_0lmh + s_llmh + s_mlmh +
        s_hlmh + s_0mmh + s_lmmh + s_mmmh + s_hmmh + s_0hmh + s_lhmh + s_mhmh + s_hhmh + s_00hh +
        s_l0hh + s_m0hh + s_h0hh + s_0lhh + s_llhh + s_mlhh + s_hlhh + s_0mhh + s_lmhh + s_mmhh +
        s_hmhh + s_0hhh + s_lhhh + s_mhhh + s_hhhh)

    # Lumped sets of Figure 4 / S4 Text: undetectable (all strains <= l),
    # high (at least one strain at h) and intermediate (the rest).
    prob_hivrna_lt50 <- s_0000 + s_l000 + s_0l00 + s_ll00 + s_00l0 + s_l0l0 + s_0ll0 + s_lll0 + s_000l + s_l00l +
      s_0l0l + s_ll0l + s_00ll + s_l0ll + s_0lll + s_llll
    prob_hivrna_50to4000 <- s_m000 + s_ml00 + s_0m00 + s_lm00 + s_mm00 + s_m0l0 + s_mll0 + s_0ml0 + s_lml0 + s_mml0 +
      s_00m0 + s_l0m0 + s_m0m0 + s_0lm0 + s_llm0 + s_mlm0 + s_0mm0 + s_lmm0 + s_mmm0 + s_m00l +
      s_ml0l + s_0m0l + s_lm0l + s_mm0l + s_m0ll + s_mlll + s_0mll + s_lmll + s_mmll + s_00ml +
      s_l0ml + s_m0ml + s_0lml + s_llml + s_mlml + s_0mml + s_lmml + s_mmml + s_000m + s_l00m +
      s_m00m + s_0l0m + s_ll0m + s_ml0m + s_0m0m + s_lm0m + s_mm0m + s_00lm + s_l0lm + s_m0lm +
      s_0llm + s_lllm + s_mllm + s_0mlm + s_lmlm + s_mmlm + s_00mm + s_l0mm + s_m0mm + s_0lmm +
      s_llmm + s_mlmm + s_0mmm + s_lmmm + s_mmmm
    prob_hivrna_gt4000 <- s_h000 + s_hl00 + s_hm00 + s_0h00 + s_lh00 + s_mh00 + s_hh00 + s_h0l0 + s_hll0 + s_hml0 +
      s_0hl0 + s_lhl0 + s_mhl0 + s_hhl0 + s_h0m0 + s_hlm0 + s_hmm0 + s_0hm0 + s_lhm0 + s_mhm0 +
      s_hhm0 + s_00h0 + s_l0h0 + s_m0h0 + s_h0h0 + s_0lh0 + s_llh0 + s_mlh0 + s_hlh0 + s_0mh0 +
      s_lmh0 + s_mmh0 + s_hmh0 + s_0hh0 + s_lhh0 + s_mhh0 + s_hhh0 + s_h00l + s_hl0l + s_hm0l +
      s_0h0l + s_lh0l + s_mh0l + s_hh0l + s_h0ll + s_hlll + s_hmll + s_0hll + s_lhll + s_mhll +
      s_hhll + s_h0ml + s_hlml + s_hmml + s_0hml + s_lhml + s_mhml + s_hhml + s_00hl + s_l0hl +
      s_m0hl + s_h0hl + s_0lhl + s_llhl + s_mlhl + s_hlhl + s_0mhl + s_lmhl + s_mmhl + s_hmhl +
      s_0hhl + s_lhhl + s_mhhl + s_hhhl + s_h00m + s_hl0m + s_hm0m + s_0h0m + s_lh0m + s_mh0m +
      s_hh0m + s_h0lm + s_hllm + s_hmlm + s_0hlm + s_lhlm + s_mhlm + s_hhlm + s_h0mm + s_hlmm +
      s_hmmm + s_0hmm + s_lhmm + s_mhmm + s_hhmm + s_00hm + s_l0hm + s_m0hm + s_h0hm + s_0lhm +
      s_llhm + s_mlhm + s_hlhm + s_0mhm + s_lmhm + s_mmhm + s_hmhm + s_0hhm + s_lhhm + s_mhhm +
      s_hhhm + s_000h + s_l00h + s_m00h + s_h00h + s_0l0h + s_ll0h + s_ml0h + s_hl0h + s_0m0h +
      s_lm0h + s_mm0h + s_hm0h + s_0h0h + s_lh0h + s_mh0h + s_hh0h + s_00lh + s_l0lh + s_m0lh +
      s_h0lh + s_0llh + s_lllh + s_mllh + s_hllh + s_0mlh + s_lmlh + s_mmlh + s_hmlh + s_0hlh +
      s_lhlh + s_mhlh + s_hhlh + s_00mh + s_l0mh + s_m0mh + s_h0mh + s_0lmh + s_llmh + s_mlmh +
      s_hlmh + s_0mmh + s_lmmh + s_mmmh + s_hmmh + s_0hmh + s_lhmh + s_mhmh + s_hhmh + s_00hh +
      s_l0hh + s_m0hh + s_h0hh + s_0lhh + s_llhh + s_mlhh + s_hlhh + s_0mhh + s_lmhh + s_mmhh +
      s_hmhh + s_0hhh + s_lhhh + s_mhhh + s_hhhh
    prob_death <- s_death
    prob_alive <- prob_hivrna_lt50 + prob_hivrna_50to4000 + prob_hivrna_gt4000

    # Expected incidence rate in partners per survivor, the integrand of Eq 33
    # (per 100 person-years); IR follows the total viral load (S5 Text), and
    # the virus-free state s_0000 does not transmit.
    ir_alive <- (ir_low * (prob_hivrna_lt50 - s_0000) + ir_med * prob_hivrna_50to4000 +
      ir_high * prob_hivrna_gt4000) / prob_alive

    # Cost criterion c(x, a) = cS(x) + cA(a) (Eq 14, Table 2) with cS(x) =
    # pL(x) * GDP: the productivity loss follows the total viral load and is 1
    # after death; the regimen cost accrues only while the patient is alive.
    ploss_rate <- ploss_low * prob_hivrna_lt50 + ploss_med * prob_hivrna_50to4000 +
      ploss_high * prob_hivrna_gt4000 + ploss_death * prob_death

    # Integrals behind the outcome measures: life-time lost (Eq 32) from
    # cum_prob_death, expected onward transmissions per survivor (Eq 33) from
    # cum_ir_alive, and the expected discounted costs (Eq 15) from the
    # discounted productivity-loss days and person-days on each regimen.
    d/dt(cum_prob_death) <- prob_death
    d/dt(cum_ir_alive) <- ir_alive
    d/dt(cum_ploss_disc) <- exp(-kdisc * t) * ploss_rate
    d/dt(cum_line1_disc) <- exp(-kdisc * t) * TRT_EFV_HAART * prob_alive
    d/dt(cum_line2_disc) <- exp(-kdisc * t) * TRT_LPVR_HAART * prob_alive
  })
}
