Chandrasekaran_2021_staph_aureus_tauleap <- function() {
  description <- "QSP. Stochastic two-compartment (2C) Staphylococcus aureus skin-colonisation and dose-response model of Chandrasekaran 2021, as run by the authors: a continuous-time Markov chain over integer bacterial counts in an un-adjusted (lag-phase, decaying) state and a host-adjusted state with a stochastic logistic growth process (first-order birth, second-order cooperative birth, second-order competitive death), simulated by adaptive tau-leaping (Cao 2006, epsilon 0.03, critical reactions and exact SSA steps at small counts). The inoculum (CFU) is dosed into the unadjusted state. Each subject is one exposed person: outcome is unaffected (load 0), asymptomatic carrier, or response (skin lesion, load >= the individual effective dose ied); the dose-response probability is the fraction of subjects with response at day 6. By default (int32_counts = 1) the per-leap reaction counts wrap at 2^31 as they do in the authors' simulation code, with which b2 and i_thresh were fitted: near the carrying capacity a wrapped leap ends the chain as a response, which raises the response probability at high doses; int32_counts = 0 gives the exact chain. Random numbers come from an MRG32k3a generator carried in six model states (mrg1..mrg6) seeded per subject through mrg_seed1..mrg_seed6; the model schedules its own output segments (one output row per dt_seg); solve with rxSolve(..., maxExtra = 0L, method = 'lsoda'). Simulation only. Same deterministic rate constants as Chandrasekaran_2021_staph_aureus."
  reference <- paste(
    "Chandrasekaran S, Jiang SC. (2021). A dose response model for",
    "Staphylococcus aureus. Sci Rep 11:12542. doi:10.1038/s41598-021-91822-y.",
    "Simulation algorithm, inoculation area and fitted no-alcohol",
    "hypothesis constants from the authors' deposited code",
    "(github.com/JiangLabUCI/TwoCompartment, commit 0d60af6).",
    sep = " "
  )
  vignette <- "Chandrasekaran_2021_staph_aureus"

  # The two bacterial states have no canonical compartment analogue; mrg1..mrg6 hold the
  # MRG32k3a generator and kseg the output-segment counter.
  paper_specific_compartments <- c("unadjusted", "adjusted", "mrg1", "mrg2", "mrg3", "mrg4", "mrg5", "mrg6", "kseg")
  paper_specific_parameters <- c(
    "area_skin_inoculated",
    "dens_max",
    "dt_seg",
    "hyp_soap",
    "threshold_lesion_load",
    "int32_counts",
    "k_unadjusted_adjusted",
    "kcoop",
    "klogis",
    "ncrit",
    "time_end_output",
    "tol_tauleap"
  )

  dosing <- "unadjusted"

  units <- list(
    time = "day",
    dosing = "CFU (Staphylococcus aureus colony-forming units applied to the skin)",
    concentration = "CFU for the unadjusted / adjusted states and cfu; CFU/cm^2 for dens"
  )

  compartmentData <- list(
    unadjusted = list(
      analyte = "Staphylococcus aureus, un-adjusted (lag-phase) state S1",
      units = "CFU",
      specimen = "tissue",
      verified = TRUE
    ),
    adjusted = list(
      analyte = "Staphylococcus aureus, host-adjusted (growing) state S2",
      units = "CFU",
      specimen = "tissue",
      verified = TRUE
    ),
    mrg1 = list(
      analyte = "MRG32k3a generator state (not a bacterial amount)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    mrg2 = list(
      analyte = "MRG32k3a generator state (not a bacterial amount)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    mrg3 = list(
      analyte = "MRG32k3a generator state (not a bacterial amount)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    mrg4 = list(
      analyte = "MRG32k3a generator state (not a bacterial amount)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    mrg5 = list(
      analyte = "MRG32k3a generator state (not a bacterial amount)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    mrg6 = list(
      analyte = "MRG32k3a generator state (not a bacterial amount)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    kseg = list(
      analyte = "output-segment counter (not a bacterial amount)",
      units = "count",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    disease_state = "Healthy adult volunteers experimentally inoculated with Staphylococcus aureus on the forearm skin under an occlusive polyethylene patch (Singh 1971; skin pre-treated with alcohol). The no-alcohol hypotheses were fitted to the soap-washed-skin growth data of Rose and Haas 1999.",
    dose_range = "Inoculum 40 to 1e7 CFU/cm^2 on a 3 cm^2 area (120 to 3e7 CFU) in the fitted dose-response data; predictions over 10 to 1.26e6 CFU.",
    n_subjects = 120,
    regions = "United States (Singh 1971, Philadelphia)",
    notes = "No individual-level data and no between-subject variability: the stochasticity of the outcome comes only from the Markov chain. Growth (kinetic) data: 3 inoculum densities, 6 days (Singh 1971 Fig. 1). Dose-response data: 6 doses x 20 volunteers, lesion by day 6 (Supplementary Table S1)."
  )

  ini({
    # ---- Deterministic 2C rate constants: Pareto rank-1 solution with fdev = 6.34 (the one plotted in Figs. 3c and 4) ----
    kdeath_unadj <- fixed(1.69); label("Death rate of un-adjusted bacteria r1, alcohol-treated skin (1/day)") # Table S2 row 5: r1 = 1.69
    k_unadjusted_adjusted <- fixed(0.0102); label("Un-adjusted to host-adjusted transition rate r2 (1/day)") # Table S2 row 5: r2 = 1.02e-02
    klogis <- fixed(3.91e-7); label("Logistic growth rate constant of adjusted bacteria r3 (cm^2/(CFU*day))") # Table S2 row 5: r3 = 3.91e-07
    dens_max <- fixed(8.70e6); label("Logistic carrying capacity imax (CFU/cm^2)") # Table S2 row 5: imax = 8.70e+06
    area_skin_inoculated <- fixed(3); label("Skin area over which the inoculum is spread A (cm^2)") # authors' code staph/utils/data.py get_singh_data(): A = 3.0 cm^2

    # ---- Stochastic logistic-growth process (Table 1; d1 = 0 hypothesis) ----
    kcoop <- fixed(1.70); label("Second-order cooperative birth rate b2, stochastic (1/(CFU*day))") # Table S2 row 5: b2 = 1.70
    kdeath_adj <- fixed(0); label("First-order death rate of adjusted bacteria d1, stochastic (1/day)") # Results 'Assessing stochastic model fit': rank-1 solutions found with d1 = 0
    threshold_lesion_load <- fixed(7.97e6); label("Individual effective dose i_thresh: load at or above which a lesion develops (CFU)") # Table S2 row 5: ithresh = 7.97e+06

    # ---- No-alcohol (soap-washed skin, inoculated 24 h later) hypotheses ----
    kdeath_unadj_soap <- fixed(13.43); label("r1* hypothesis: death rate of un-adjusted bacteria on soap-washed skin (1/day)") # authors' code results/pred_consts.csv Dataset 2, Parameterset 5, Hyp 2: 13.4345
    kdeath_mf <- fixed(11.62); label("rmf hypothesis: resident-microflora death rate on both states (1/day)") # authors' code results/pred_consts.csv Dataset 2, Parameterset 5, Hyp 6: 11.6192
    hyp_soap <- fixed(0); label("Skin-condition switch: 0 = alcohol-treated (Singh 1971), 1 = r1* hypothesis, 2 = rmf hypothesis (unitless)") # Results 'Parameters in the absence of alcohol pre-treatment'

    # ---- Simulation controls ----
    tol_tauleap <- fixed(0.03); label("Tau-selection error-control parameter epsilon (unitless)") # authors' code staph/utils/tau_twocomp.py: eps = 0.03
    ncrit <- fixed(10); label("Critical-reaction threshold nc (count)") # authors' code staph/utils/tau_twocomp.py: nc = 10
    dt_seg <- fixed(0.25); label("Output segment length: the chain is advanced and reported every dt_seg (day)")
    time_end_output <- fixed(6); label("Last time at which output segments are scheduled (day)") # authors' code: t_max = 6.0; Singh 1971 lesions scored by day 6
    int32_counts <- fixed(1); label("1 = per-leap reaction counts wrap as 32-bit integers, as in the authors' simulation that the parameters were fitted with; 0 = exact chain (unitless)") # authors' code staph/utils/tau_twocomp.py: K = np.zeros(nprop, dtype=np.int32)
    mrg_seed1 <- fixed(12345); label("MRG32k3a generator seed 1 (set per subject) (unitless)")
    mrg_seed2 <- fixed(12345); label("MRG32k3a generator seed 2 (set per subject) (unitless)")
    mrg_seed3 <- fixed(12345); label("MRG32k3a generator seed 3 (set per subject) (unitless)")
    mrg_seed4 <- fixed(12345); label("MRG32k3a generator seed 4 (set per subject) (unitless)")
    mrg_seed5 <- fixed(12345); label("MRG32k3a generator seed 5 (set per subject) (unitless)")
    mrg_seed6 <- fixed(12345); label("MRG32k3a generator seed 6 (set per subject) (unitless)")
  })
  model({
    # ---- Effective first-order death rates for the chosen skin condition ----
    if (hyp_soap > 1.5) {
      kdh <- kdeath_unadj + kdeath_mf
      kdi <- kdeath_adj + kdeath_mf
    } else {
      if (hyp_soap > 0.5) {
        kdh <- kdeath_unadj_soap
      } else {
        kdh <- kdeath_unadj
      }
      kdi <- kdeath_adj
    }
    # Eq. (3): b1 - d1 = r3 * imax and b2 - d2 = -2 * r3 / A
    kbirth_adj <- kdeath_adj + klogis * dens_max
    kcomp <- kcoop + 2 * klogis / area_skin_inoculated

    # ---- Stochastic state: bacterial counts, MRG32k3a generator, segment counter ----
    d/dt(unadjusted) <- 0
    d/dt(adjusted) <- 0
    d/dt(mrg1) <- 0
    d/dt(mrg2) <- 0
    d/dt(mrg3) <- 0
    d/dt(mrg4) <- 0
    d/dt(mrg5) <- 0
    d/dt(mrg6) <- 0
    d/dt(kseg) <- 0
    mrg1(0) <- mrg_seed1
    mrg2(0) <- mrg_seed2
    mrg3(0) <- mrg_seed3
    mrg4(0) <- mrg_seed4
    mrg5(0) <- mrg_seed5
    mrg6(0) <- mrg_seed6
    kseg(0) <- 0
    # segment k ends at t = k / nsd exactly, so segment ends coincide with whole-day records
    nsd <- floor(1 / dt_seg + 0.5)

    # ---- Outputs ----
    # The counts on a row are the chain state at time tstate: a row at a segment
    # end before that segment's update has tstate == time.
    tstate <- kseg / nsd
    cfu <- unadjusted + adjusted
    dens <- cfu / area_skin_inoculated
    log_cfu <- log10(cfu + 1)
    if (cfu < 0.5) {
      outcome <- 0
    } else {
      if (cfu >= threshold_lesion_load) {
        outcome <- 2
      } else {
        outcome <- 1
      }
    }

    # ---- Adaptive tau-leap over one segment (authors' tau_twocomp.py), run once per segment ----
    # Reactions: 0 H -> 0 (kdh), 1 H -> I (kadj), 2 I -> I + I (kbirth_adj),
    # 3 I + I -> I + I + I (kcoop), 4 I -> 0 (kdi), 5 I + I -> I (kcomp).
    # The segment that starts at t advances the counts from t to t + dt_seg; the
    # result is written at t and reported on the next segment's row.
    if (t >= kseg / nsd - 1e-9 && (kseg + 1) / nsd <= time_end_output + 1e-9) {
      r10 <- mrg1; r11 <- mrg2; r12 <- mrg3; r20 <- mrg4; r21 <- mrg5; r22 <- mrg6
      nh <- unadjusted
      ni <- adjusted
      tc <- kseg / nsd
      tnx <- (kseg + 1) / nsd
      tscale <- 1
      iter <- 0
      while (tc < tnx - 1e-12 && nh + ni > 0.5 && ni < 5e9 && iter < 90000) {
        iter <- iter + 1
        a0 <- kdh * nh
        a1 <- k_unadjusted_adjusted * nh
        a2 <- kbirth_adj * ni
        a3 <- kcoop * ni * (ni - 1) / 2
        a4 <- kdi * ni
        a5 <- kcomp * ni * (ni - 1) / 2
        asum <- a0 + a1 + a2 + a3 + a4 + a5
        if (asum <= 0) { asum <- 1e-12 }
        # critical reactions (J = 0) can exhaust a reactant within ncrit firings
        jh <- 1; if (nh > 0.5 && nh < ncrit) { jh <- 0 }
        j4 <- 1; if (ni > 0.5 && ni < ncrit) { j4 <- 0 }
        j5 <- 1; if (ni > 1.5 && ni - 1 < ncrit) { j5 <- 0 }
        # Cao 2006 Eq. 33 tau selection, as coded by the authors
        mu0 <- abs(-a0 * jh - a1 * jh)
        mu1 <- abs(a2 + a3 - a4 * j4 - a5 * j5)
        sg0 <- a0 * jh + a1 * jh
        sg1 <- a2 + a3 + a4 * j4 + a5 * j5
        if (mu0 == 0) { mu0 <- 1e-12; sg0 <- 1e-12 }
        if (mu1 == 0) { mu1 <- 1e-12; sg1 <- 1e-12 }
        if (abs(ni - 1) < 0.5) { g1 <- 2 } else { g1 <- 2 + 1 / (ni - 1) }
        mv0 <- max(tol_tauleap * nh, 1)
        mv1 <- max(tol_tauleap * ni / g1, 1)
        taup <- tscale * min(min(mv0 / mu0, mv0 * mv0 / sg0), min(mv1 / mu1, mv1 * mv1 / sg1))
        k0 <- 0; k1 <- 0; k2 <- 0; k3 <- 0; k4 <- 0; k5 <- 0
        if (taup < 10 / asum) {
          # exact SSA step
          p1 <- 1403580 * r11 - 810728 * r10; p1 <- p1 - 4294967087 * floor(p1 / 4294967087); r10 <- r11; r11 <- r12; r12 <- p1
          p2 <- 527612 * r22 - 1370589 * r20; p2 <- p2 - 4294944443 * floor(p2 / 4294944443); r20 <- r21; r21 <- r22; r22 <- p2
          if (p1 > p2) { u <- (p1 - p2) * 2.328306549295727688e-10 } else { u <- (p1 - p2 + 4294967087) * 2.328306549295727688e-10 }
          tau <- -log(u) / asum
          if (tc + tau < tnx) {
            p1 <- 1403580 * r11 - 810728 * r10; p1 <- p1 - 4294967087 * floor(p1 / 4294967087); r10 <- r11; r11 <- r12; r12 <- p1
            p2 <- 527612 * r22 - 1370589 * r20; p2 <- p2 - 4294944443 * floor(p2 / 4294944443); r20 <- r21; r21 <- r22; r22 <- p2
            if (p1 > p2) { u <- (p1 - p2) * 2.328306549295727688e-10 } else { u <- (p1 - p2 + 4294967087) * 2.328306549295727688e-10 }
            ua <- u * asum
            if (ua < a0) { k0 <- 1 } else { if (ua < a0 + a1) { k1 <- 1 } else { if (ua < a0 + a1 + a2) { k2 <- 1 } else { if (ua < a0 + a1 + a2 + a3) { k3 <- 1 } else { if (ua < a0 + a1 + a2 + a3 + a4) { k4 <- 1 } else { k5 <- 1 } } } } }
            tc <- tc + tau
          } else {
            tc <- tnx
          }
          nh <- nh - k0 - k1
          ni <- ni + k1 + k2 + k3 - k4 - k5
        } else {
          # tau-leap: Poisson counts for non-critical reactions, at most one critical firing
          acr <- a0 * (1 - jh) + a1 * (1 - jh) + a4 * (1 - j4) + a5 * (1 - j5)
          p1 <- 1403580 * r11 - 810728 * r10; p1 <- p1 - 4294967087 * floor(p1 / 4294967087); r10 <- r11; r11 <- r12; r12 <- p1
          p2 <- 527612 * r22 - 1370589 * r20; p2 <- p2 - 4294944443 * floor(p2 / 4294944443); r20 <- r21; r21 <- r22; r22 <- p2
          if (p1 > p2) { u <- (p1 - p2) * 2.328306549295727688e-10 } else { u <- (p1 - p2 + 4294967087) * 2.328306549295727688e-10 }
          taupp <- -log(u) / max(acr, 1e-12)
          fcrit <- 0
          if (taup < taupp) { tau <- taup } else { tau <- taupp; fcrit <- 1 }
          if (tc + tau > tnx) { tau <- tnx - tc; fcrit <- 0 }
          jr <- 0
          while (jr < 6) {
            mu <- 0
            if (jr < 0.5) { mu <- a0 * jh * tau } else { if (jr < 1.5) { mu <- a1 * jh * tau } else { if (jr < 2.5) { mu <- a2 * tau } else { if (jr < 3.5) { mu <- a3 * tau } else { if (jr < 4.5) { mu <- a4 * j4 * tau } else { mu <- a5 * j5 * tau } } } } }
            nn <- 0
            if (mu > 0) {
              p1 <- 1403580 * r11 - 810728 * r10; p1 <- p1 - 4294967087 * floor(p1 / 4294967087); r10 <- r11; r11 <- r12; r12 <- p1
              p2 <- 527612 * r22 - 1370589 * r20; p2 <- p2 - 4294944443 * floor(p2 / 4294944443); r20 <- r21; r21 <- r22; r22 <- p2
              if (p1 > p2) { u <- (p1 - p2) * 2.328306549295727688e-10 } else { u <- (p1 - p2 + 4294967087) * 2.328306549295727688e-10 }
              if (mu > 100) { nn <- max(0, floor(mu + sqrt(mu) * probit(u) + 0.5)) } else { pk <- exp(-mu); cdf <- pk; while (u > cdf && nn < 1000) { nn <- nn + 1; pk <- pk * mu / nn; cdf <- cdf + pk } }
            }
            # the authors store each count in an int32 array: counts above 2^31 wrap
            if (int32_counts > 0.5) { nn <- nn - 4294967296 * floor((nn + 2147483648) / 4294967296) }
            if (jr < 0.5) { k0 <- nn } else { if (jr < 1.5) { k1 <- nn } else { if (jr < 2.5) { k2 <- nn } else { if (jr < 3.5) { k3 <- nn } else { if (jr < 4.5) { k4 <- nn } else { k5 <- nn } } } } }
            jr <- jr + 1
          }
          if (fcrit > 0.5) {
            p1 <- 1403580 * r11 - 810728 * r10; p1 <- p1 - 4294967087 * floor(p1 / 4294967087); r10 <- r11; r11 <- r12; r12 <- p1
            p2 <- 527612 * r22 - 1370589 * r20; p2 <- p2 - 4294944443 * floor(p2 / 4294944443); r20 <- r21; r21 <- r22; r22 <- p2
            if (p1 > p2) { u <- (p1 - p2) * 2.328306549295727688e-10 } else { u <- (p1 - p2 + 4294967087) * 2.328306549295727688e-10 }
            ua <- u * acr
            c0 <- a0 * (1 - jh)
            c1 <- a1 * (1 - jh)
            c4 <- a4 * (1 - j4)
            if (ua < c0) { k0 <- k0 + 1 } else { if (ua < c0 + c1) { k1 <- k1 + 1 } else { if (ua < c0 + c1 + c4) { k4 <- k4 + 1 } else { k5 <- k5 + 1 } } }
          }
          nhn <- nh - k0 - k1
          nin <- ni + k1 + k2 + k3 - k4 - k5
          if (int32_counts > 0.5 && (nin < -0.5 || nin > 1e9 || nhn + nin < -0.5)) {
            # authors' code: a negative adjusted count or one above 1e9 ends the chain and is
            # scored as a response (final load set to 1e10, dev_thresh.py r_to_load())
            nh <- 0
            ni <- 1e10
            tc <- tnx
          } else {
            if (nhn < -0.5 || nin < -0.5) {
              # Cao 2006: reject a leap that drives a count negative and retry with half the step
              tscale <- tscale / 2
            } else {
              nh <- nhn
              ni <- nin
              tc <- tc + tau
              tscale <- 1
            }
          }
        }
      }
      if (nh != unadjusted) { replace(nh, unadjusted) }
      if (ni != adjusted) { replace(ni, adjusted) }
      replace(r10, mrg1)
      replace(r11, mrg2)
      replace(r12, mrg3)
      replace(r20, mrg4)
      replace(r21, mrg5)
      replace(r22, mrg6)
      replace(kseg + 1, kseg)
      obs((kseg + 1) / nsd - t)
    }
  })
}
