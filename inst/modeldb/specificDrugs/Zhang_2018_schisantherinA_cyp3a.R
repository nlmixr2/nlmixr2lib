Zhang_2018_schisantherinA_cyp3a <- function() {
  description <- paste(
    "In vitro (pooled human liver microsomes). Inhibition of pooled CYP3A4/5",
    "by schisantherin A (STA), the most abundant active lignan of the Wuzhi",
    "capsule (Schisandra sphenanthera ethanol extract), which is co-prescribed",
    "with tacrolimus (FK506) in China. Two independently fitted mechanisms in",
    "pooled human liver microsomes (22 donors).",
    "(1) Competitive reversible inhibition of tacrolimus metabolism,",
    "characterised by Ki = 0.25 uM from a Dixon plot (Figure 1A), exposed as",
    "the derived factor riFactor_3a = 1 / (1 + CP_STA_UM / ki_3a).",
    "(2) Time-dependent (mechanism-based) inactivation of CYP3A4/5 measured",
    "with testosterone 6-beta-hydroxylation as the probe: the observed",
    "first-order inactivation rate constant is",
    "kobs_3a = kinact_3a * CP_STA_UM / (ki_inact_3a + CP_STA_UM) (Equation 1",
    "and double-reciprocal plot, Figure 2B; kinact = 0.238 /min, KI = 7.299 uM),",
    "encoded as d/dt(enzyme) = -kobs_3a * enzyme with enzyme(0) = 1.",
    "The inhibitor concentration I is supplied as the covariate CP_STA_UM.",
    "Sibling from the same paper: Zhang_2018_schisandrinA_cyp3a (the weaker",
    "Wuzhi lignan). Predecessor to the CYP3A5-genotyped isoform-resolved",
    "He_2021_schisantherinA_cyp3a model from the same research group. The",
    "whole-body Simcyp v13 R2 PBPK-DDI model that consumes these constants is",
    "a vendor platform model and is NOT part of this file; see the vignette.",
    sep = " "
  )

  reference <- paste(
    "Zhang H, Bu F, Li L, Jiao Z, Ma G, Cai W, Zhuang X, Lin HS, Shin JG,",
    "Xiang X. Prediction of Drug-Drug Interaction between Tacrolimus and",
    "Principal Ingredients of Wuzhi Capsule in Chinese Healthy Volunteers",
    "Using Physiologically-Based Pharmacokinetic Modelling.",
    "Basic Clin Pharmacol Toxicol. 2018;122(3):331-340.",
    "doi:10.1111/bcpt.12914. PMID: 28945011.",
    "Reversible inhibition constant on pooled CYP3A4/5 (Ki = 0.25 uM):",
    "Results p. 333, Figure 1A annotation p. 334, and DDI simulations p. 335",
    "(NOTE: Discussion p. 336 prints 0.33 uM, treated as a text slip; 0.25 uM",
    "matches the Dixon plot and the DDI input).",
    "Mechanism-based inactivation constants (KI = 7.299 uM, kinact = 0.238",
    "/min; kinact/KI = 32.6 mL/min/umol): Results p. 333, Figure 2A-B p. 334,",
    "DDI simulations p. 335, and Discussion p. 336. Hyperbolic inactivation",
    "form kobs = kinact * I / (KI + I): Materials and Method p. 332,",
    "Equation (1).",
    sep = " "
  )

  vignette <- "Zhang_2018_tacrolimus_wuzhi_cyp3a"

  units <- list(
    time = "min",
    dosing = "(none; the inhibitor concentration is held constant through the preincubation and is supplied as the covariate CP_STA_UM)",
    concentration = "(the state and output enzyme is pooled CYP3A4/5 catalytic activity as a fraction of the no-inhibitor control, dimensionless; the driving covariate CP_STA_UM is the schisantherin A concentration in the incubation, in uM)"
  )

  compartmentData <- list(
    enzyme = list(
      analyte = "Catalytically active pooled human liver microsomal CYP3A4/5, expressed as a fraction of the no-inhibitor control activity and read out as the rate of testosterone 6-beta-hydroxylation",
      units = "fraction of control (dimensionless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CP_STA_UM = list(
      description = "Concentration of schisantherin A (STA) in the incubation, supplied as a covariate. This is the quantity the source calls I, the inhibitor concentration, in both the Dixon-plot reversible-inhibition term 1 / (1 + CP_STA_UM / ki_3a) and the mechanism-based inactivation-rate term kinact_3a * CP_STA_UM / (ki_inact_3a + CP_STA_UM). In this in-vitro model the column carries an incubation-buffer concentration rather than a plasma concentration, but the quantity and units (uM) are identical; same reuse pattern as He_2021_schisantherinA_cyp3a.R.",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reversible inhibition assay (Methods p. 332, Figure 1A): STA at 0, 0.1, 0.2 uM with tacrolimus 0.1, 0.2, 0.4, 0.8 uM.",
        "Mechanism-based inactivation assay (Methods p. 332, Figure 2A): STA at 0, 1.5, 2, 3, 4 uM over 0-30 min preincubation.",
        "Held CONSTANT over the preincubation by the assay design (no depletion correction), so a static covariate value is the faithful encoding.",
        "Set to 0 for the no-inhibitor control, at which kobs_3a = 0, enzyme stays at 1 for all time, and riFactor_3a = 1.",
        "Units: uM."
      ),
      source_name = "I (inhibitor concentration)"
    )
  )

  population <- list(
    species = "in vitro (human liver microsomes)",
    n_subjects = 22L,
    n_studies = 1L,
    sex_female_pct = 31.8,
    system = "Pooled human liver microsomes (Corning lot 4133007, 22 donors: 7 females and 15 males). Reversible-inhibition assay at 0.2 mg/mL microsomal protein (10 min incubation); mechanism-based inactivation preincubation at 2.5 mg/mL microsomal protein (0-30 min, diluted 5-fold into secondary incubation with 80 uM testosterone for 3 min), in 0.1 M PBS pH 7.4 with 1 mM NADPH.",
    temperature = "37 C",
    probe_reaction = "Tacrolimus disappearance (Dixon plot, reversible inhibition) and testosterone 6-beta-hydroxylation (mechanism-based inactivation)",
    disease_state = "not applicable (in vitro)",
    notes = paste(
      "The 22 human liver donors (7 females, 15 males; 31.8% female) were pooled into a single commercial microsomal lot (Corning 4133007); all incubations were run in triplicate.",
      "Pooled CYP3A4/5 activity was assayed without CYP3A5 genotyping or CYP3cide isoform isolation; see He_2021_schisantherinA_cyp3a for the later isoform-resolved CYP3A4/CYP3A5 follow-up from the same group.",
      "No inter-individual variability or regression uncertainty is reported, so no omega is encoded.",
      "kinact is reported in per-minute units (Results p. 333, Figure 2B), consistent with the per-minute preincubation axis of the assay; the model time unit is minutes.",
      "The CYP3A4/5 degradation rate constant kdeg, which governs the in-vivo magnitude of MBI, is a Simcyp default and is not printed; no enzyme-turnover resynthesis term is carried, so the model describes the inactivation phase of the in-vitro assay only."
    )
  )

  ini({
    # =====================================================================
    # Reversible (competitive) inhibition of pooled CYP3A4/5, Ki = 0.25 uM
    # from the Dixon plot of Figure 1A (Results p. 333, Figure 1A p. 334,
    # DDI simulations p. 335). Discussion p. 336 prints 0.33 uM, treated as
    # a text slip because 0.25 uM appears in Results, the Dixon plot panel,
    # and the DDI simulation inputs. No uncertainty is reported.
    # =====================================================================
    ki_3a <- 0.25
    label("Schisantherin A equilibrium dissociation constant Ki for reversible pooled CYP3A4/5 inhibition (uM)") # Results p. 333, Figure 1A p. 334, and DDI simulations p. 335: Ki = 0.25 uM

    # =====================================================================
    # Mechanism-based (time-dependent) inactivation of pooled CYP3A4/5 from
    # Equation (1) and the double-reciprocal plot of Figure 2B:
    # KI = 7.299 uM, kinact = 0.238 /min (kinact/KI = 32.6 mL/min/umol).
    # =====================================================================
    ki_inact_3a <- 7.299
    label("Schisantherin A concentration at half-maximal pooled CYP3A4/5 inactivation rate KI (uM)") # Results p. 333, Figure 2B p. 334, and DDI simulations p. 335: KI = 7.299 uM

    kinact_3a <- 0.238
    label("Maximum rate constant of pooled CYP3A4/5 inactivation by schisantherin A kinact (1/min)") # Results p. 333, Figure 2B p. 334, and DDI simulations p. 335: kinact = 0.238 min-1

    # =====================================================================
    # Residual error is NOT reported (the source fits Dixon and
    # double-reciprocal regressions and reports only the constants).
    # Zeroed per unreported-RUV policy so the model returns the
    # deterministic published curve. Flagged in vignette Errata.
    # =====================================================================
    addSd <- fixed(0)
    label("Additive residual SD of the relative pooled CYP3A4/5 activity, ZERO because the source reports no residual-error model; fraction of control (fraction)") # Not reported in Zhang 2018; zeroed per unreported-RUV policy
  })

  model({
    # ===================================================================
    # Reversible-inhibition factor on pooled CYP3A4/5 (competitive,
    # 1 / (1 + I / Ki)), exposed as a derived output so downstream users
    # can evaluate fractional reversible loss at any STA concentration.
    # ===================================================================
    riFactor_3a <- 1 / (1 + CP_STA_UM / ki_3a)

    # ===================================================================
    # Mechanism-based inactivation of pooled CYP3A4/5 (Equation 1, p. 332).
    # The observed first-order inactivation rate constant kobs_3a is a
    # hyperbolic function of STA concentration (plateau kinact_3a, half-
    # maximal at CP_STA_UM = ki_inact_3a). The canonical enzyme state is
    # catalytic activity as a fraction of no-inhibitor control, enzyme(0) = 1.
    # ===================================================================
    kobs_3a <- kinact_3a * CP_STA_UM / (ki_inact_3a + CP_STA_UM)

    enzyme(0) <- 1
    d/dt(enzyme) <- -kobs_3a * enzyme

    # Figure 2A plots ln(% activity of control); expose percent activity
    # directly so the inactivation trajectories can be replicated cleanly.
    pctActivity_3a <- 100 * enzyme

    enzyme ~ add(addSd)
  })
}
