Portillo_2026_infliximab_qsp <- function() {
  description <- paste(
    "QSP. Four-ODE mechanistic model of infliximab binding to TNF-alpha and",
    "competing with cell-surface TNF-alpha receptors in adult patients with",
    "active inflammatory bowel disease (Crohn's disease and ulcerative colitis;",
    "Portillo et al. 2026, Eq. 8). Derived from Jit et al. (2005) by replacing",
    "constant TNF-alpha production with a steady-state-consistent dynamic",
    "production term omega_1 = epsilon * r * Rtot + delta_c * C + delta_1 * L",
    "(Eq. 7), which eliminates free-TNF-alpha clearance delta_1 from the ODEs",
    "and yields the exact conservation invariant L(t) + Rtot * r(t) + C(t) = P0",
    "(Eq. 11). States are free infliximab concentration (central, A, M), free",
    "TNF-alpha concentration (target, L, M), bound fraction of cell-surface",
    "TNF-alpha receptors (occ_tnfr, r, fraction), and infliximab-TNF-alpha",
    "complex concentration (complex, C, M). Disease subtype is selected via",
    "IBD_CD (1 = Crohn's disease, L0 = 4.35e-11 M giving untreated equilibrium",
    "2.07e-11 M; 0 = ulcerative colitis, L0 = 2.75e-11 M giving untreated",
    "equilibrium 1.40e-11 M). Dosing enters central directly in concentration",
    "units (M = mol/L) because Eq. (8) carries no explicit distribution volume:",
    "a 350 mg 2-hour infusion equals omega_a* = 3.3713e-10 M/s for 7200 s",
    "(amt = 2.427336e-6 M, dur = 7200 s; 500 and 700 mg doses scale linearly).",
    "Infliximab clearance rate kel (delta_a) defaults to 3.5e-6 1/s (Appendix",
    "MATLAB script; literature range [1.5, 5]e-6 1/s); the model also computes",
    "the inverted Hill trough-clearance relationship kel_hill (Eq. 17) used to",
    "update clearance between 4-week dosing intervals. Deterministic QSP model",
    "parameterised from literature values: no subjects were fitted, so there",
    "is no inter-individual variability and no residual-error model.",
    sep = " "
  )
  reference <- paste(
    "Portillo AM, De Prado A, Soares AJ. A mathematical model to simulate the",
    "biological action of Infliximab on TNF-alpha in patients with Inflammatory",
    "Bowel Disease: the critical role of drug clearance. Bull Math Biol.",
    "2026; doi:10.1007/s11538-026-01603-9. PMID 41678027, PMCID PMC12901222.",
    "ODE system from Eq. (8) and Appendix MATLAB script (TNFmodel.m); fixed",
    "literature parameter values from Table 1 (citing Grell 1998, Imamura 1987,",
    "Mosselmans 1988, Smith 1990, Northrup and Erickson 1992, Foote and Eisen",
    "1995, Wagner 1998, Klotz 2007, Komatsu 2001); inverted Hill clearance",
    "function from Eq. (17) and Figures 8-9.",
    sep = " "
  )
  vignette <- "Portillo_2026_infliximab_qsp"

  # All concentration states (A, L, C) are in M (mol/L) and time is in seconds
  # (s), matching Eq. (8), Table 1 and the Appendix MATLAB script. There is no
  # volume of distribution in the model; doses enter central in M (for 350 mg
  # infused over 2 h = 7200 s, omega_a* = 3.3713e-10 M/s, so amt = 2.427336e-6
  # M with dur = 7200 s).
  units <- list(time = "s", dosing = "M", concentration = "M")

  # Bound proportion r(t) of cell-surface TNF-alpha receptors (dimensionless
  # fraction in [0, 1]) is specific to the Jit (2005) / Portillo (2026)
  # receptor-occupancy formulation.
  paper_specific_compartments <- c("occ_tnfr")

  compartmentData <- list(
    target = list(
      analyte = "TNF-alpha (free)",
      units = "M",
      specimen = "serum",
      verified = TRUE,
      notes = "Free TNF-alpha concentration L(t) in Eq. (8); untreated equilibrium matches serum TNF-alpha reported by Komatsu et al. (2001) in active CD (2.07e-11 M) and UC (1.40e-11 M)."
    ),
    occ_tnfr = list(
      analyte = "TNF-alpha-bound cell-surface receptor fraction",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE,
      notes = "Proportion r(t) in [0, 1] of cell-surface TNF-alpha receptors bound to free TNF-alpha; bound receptor concentration is r(t) * Rtot."
    ),
    central = list(
      analyte = "infliximab (free)",
      units = "M",
      specimen = "serum",
      verified = TRUE,
      notes = "Free infliximab (antibody) concentration A(t) in Eq. (8). Infusions enter here in M (350 mg over 2 h = 3.3713e-10 M/s * 7200 s = 2.427336e-6 M)."
    ),
    complex = list(
      analyte = "infliximab-TNF-alpha complex",
      units = "M",
      specimen = "serum",
      verified = TRUE,
      notes = "Antibody-antigen complex concentration C(t) formed by reversible binding of free infliximab and free TNF-alpha in Eq. (8)."
    )
  )

  covariateData <- list(
    IBD_CD = list(
      description = "1 = active Crohn's disease (CD), 0 = active ulcerative colitis (UC)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ulcerative colitis)",
      notes = "Selects the initial free TNF-alpha concentration L0: 4.35e-11 M in active CD (untreated equilibrium 2.07e-11 M) versus 2.75e-11 M in active UC (untreated equilibrium 1.40e-11 M; Table 1 and Numerical experiments section). All kinetic rate constants are identical between CD and UC.",
      source_name = "disease subtype (CD vs UC)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 0L,
    n_studies = 0L,
    weight_assumed = "70 kg (used for the 5 mg/kg = 350 mg reference dose in Fig. 4)",
    disease_state = "Active inflammatory bowel disease: Crohn's disease (CD) and ulcerative colitis (UC)",
    dose_range = "350, 500 and 700 mg infliximab as 2-hour IV infusions (weeks 0, 2, 6, 10 or q4w; 350 mg over 2 h = 3.3713e-10 M/s)",
    notes = paste(
      "Portillo et al. (2026) is a deterministic mathematical/QSP modeling study",
      "parameterised from published literature values (Table 1); no clinical",
      "subject-level dataset was fitted, so n_subjects = 0 and there is no IIV",
      "or residual-error model. Untreated TNF-alpha equilibria represent active",
      "CD (2.07e-11 M) and active UC (1.40e-11 M) patients from Komatsu et al.",
      "(2001). Infliximab clearance rate range [1.5, 5]e-6 1/s and 350 mg",
      "infusion rate 3.3713e-10 M/s are taken from Klotz et al. (2007). The",
      "inverted Hill clearance parameters (Eq. 17) were fitted to the model's",
      "own simulated trough-vs-clearance curve (Fig. 7 and Fig. 8)."
    )
  )

  paper_specific_parameters <- c("tnfr_total")

  ini({
    # ---- Infliximab disposition and binding (Table 1 & Appendix MATLAB) ------
    lkel <- fixed(log(3.5e-6)); label("Free infliximab clearance rate constant delta_a (1/s)") # Table 1 'delta_a' range [1.5, 5]e-6 s^-1 (Klotz 2007); Appendix MATLAB da = 3.5e-6
    kon <- fixed(1e6); label("TNF-alpha to infliximab association rate constant ka (1/(M*s))") # Table 1 'k_a' = 10^6 M^-1 s^-1 (Northrup and Erickson 1992); Appendix MATLAB ka = 1e6
    koff <- fixed(1e-4); label("TNF-alpha to infliximab dissociation rate constant k_-a (1/s)") # Table 1 'k_-a' = 10^-4 s^-1 (Foote and Eisen 1995); Appendix MATLAB kb = 1e-4
    kint <- fixed(8.5e-7); label("Infliximab-TNF-alpha complex clearance rate constant delta_c (1/s)") # Table 1 'delta_c' = 8.5e-7 s^-1 (Wagner 1998); Appendix MATLAB dc = 8.5e-7

    # ---- Endogenous TNF-alpha receptor kinetics (Table 1 & Appendix MATLAB) --
    kon_tnfr <- fixed(1.7e7); label("TNF-alpha to cell-surface receptor association rate constant k1 (1/(M*s))") # Table 1 'k_1' = 1.7e7 M^-1 s^-1 (Grell 1998); Appendix MATLAB k1 = 1.7e7
    koff_tnfr <- fixed(5.5e-4); label("TNF-alpha to cell-surface receptor dissociation rate constant k_-1 (1/s)") # Table 1 'k_-1' = 5.5e-4 s^-1 (Grell 1998); Appendix MATLAB k2 = 5.5e-4
    tnfr_total <- fixed(1.5e-10); label("Maximum total cell-surface TNF-alpha receptor concentration Rtot (M)") # Table 1 'R_tot' = 1.5e-10 M (Imamura 1987); Appendix MATLAB Rtot = 1.5e-10
    kint_tnfr <- fixed(6e-4); label("Stimulated endocytosis rate constant of bound TNF-alpha receptors epsilon (1/s)") # Table 1 'epsilon' = 6e-4 s^-1 (Mosselmans 1988); Appendix MATLAB dr = 6e-4

    # ---- Initial conditions (Numerical experiments & Appendix MATLAB) --------
    rbase_target_cd <- fixed(4.35e-11); label("Initial free TNF-alpha concentration L0 in active Crohn's disease (M)") # Numerical experiments section & Appendix MATLAB L0 = 4.35e-11 M (gives untreated Leq^C = 2.07e-11 M, Table 1, Komatsu 2001)
    rbase_target_uc <- fixed(2.75e-11); label("Initial free TNF-alpha concentration L0 in active ulcerative colitis (M)") # Numerical experiments section L0 = 2.75e-11 M (gives untreated Leq^UC = 1.40e-11 M, Table 1, Komatsu 2001)
    rbase_occ_tnfr <- fixed(0.0827); label("Initial bound proportion r0 of cell-surface TNF-alpha receptors (fraction)") # Numerical experiments section & Appendix MATLAB r0 = 0.0827

    # ---- Inverted Hill trough-clearance relationship (Eq. 17 & Figs. 8-9) ----
    kel_max <- fixed(6.8939e-6); label("Inverted Hill maximum infliximab clearance rate V as trough approaches zero (1/s)") # Eq. (17) & Figs. 8-9: V = 6.8939e-6 s^-1
    ic50_kel <- fixed(0.5809e-9); label("Inverted Hill trough infliximab concentration K for half-maximal clearance (M)") # Eq. (17) & Figs. 8-9: K = 0.5809e-9 M
    hill <- fixed(0.2590); label("Inverted Hill steepness exponent n for trough-clearance relation (unitless)") # Eq. (17) & Figs. 8-9: n = 0.2590
  })

  model({
    kel <- exp(lkel)

    # Initial conditions (Eq. 9; Numerical experiments; Appendix MATLAB).
    # central(0) and complex(0) default to 0 in rxode2, which also permits
    # non-zero inits when continuing across intervals for Eq. (17) adaptive
    # clearance simulations.
    target(0) <- rbase_target_uc + IBD_CD * (rbase_target_cd - rbase_target_uc)
    occ_tnfr(0) <- rbase_occ_tnfr

    # Eq. (8) and Appendix MATLAB TNFmodel.m:
    # Note that free-TNF-alpha clearance delta_1 cancels after substituting
    # dynamic production omega_1 = epsilon * r * Rtot + delta_c * C + delta_1 * L
    # (Eq. 7) into Eq. (2), conserving target + rtot_tnfr * occ_tnfr + complex.
    d/dt(target) <- kint_tnfr * occ_tnfr * tnfr_total + kint * complex -
      kon_tnfr * tnfr_total * (1 - occ_tnfr) * target + koff_tnfr * tnfr_total * occ_tnfr -
      kon * target * central + koff * complex

    d/dt(occ_tnfr) <- kon_tnfr * (1 - occ_tnfr) * target - koff_tnfr * occ_tnfr -
      kint_tnfr * occ_tnfr

    d/dt(central) <- -kon * target * central + koff * complex - kel * central

    d/dt(complex) <- kon * target * central - koff * complex - kint * complex

    # Observables
    Cc <- central
    tnf_unbound <- target
    receptorFrac_bound <- occ_tnfr
    tnfInfliximabComplex <- complex
    tnfPool_total <- target + tnfr_total * occ_tnfr + complex

    # Eq. (17): inverted Hill infliximab clearance rate evaluated at the
    # instantaneous free infliximab concentration (equals delta_a(A_min) when
    # evaluated at the pre-dose trough before each subsequent infusion).
    kel_hill <- kel_max / (1 + (max(central, 0) / ic50_kel)^hill)
  })
}
