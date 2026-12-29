Spreitzer_2023_rmodafinil_rat <- function() {
  description <- paste0(
    "Preclinical (rat). Two-compartment plasma / brain neuro-pharmacokinetic ",
    "distribution model for R-modafinil (R-enantiomer of modafinil, 2-[(diphenyl",
    "methyl)sulfinyl]acetamide) in male Sprague-Dawley rats, built with the ",
    "Combinatory Mapping Approach (CMA) and simulated in Berkeley Madonna ",
    "(Spreitzer 2023, Supplementary Figure S5 and Table S4). A systemic plasma ",
    "compartment (total drug) exchanges with a brain compartment across the ",
    "blood-brain barrier via unbound-driven influx (CLin) and efflux (CLef) ",
    "clearances; only unbound plasma drug (fu x Cc) crosses the barrier, and the ",
    "brain state is scaled by the unbound volume of distribution in brain ",
    "(Vu,brain) so that brain / v_brain is the unbound brain interstitial-fluid ",
    "concentration. At steady state the unbound brain-to-plasma ratio ",
    "Kp,uu,brain = CLin / CLef = 0.097 (pronounced net active efflux). Determined ",
    "after a 4 h intravenous constant infusion of 20 mg/kg; parameters are fixed ",
    "inputs (no population estimation, no IIV, no residual error). R-modafinil is ",
    "unstable in rat plasma (hydrolysis to modafinic acid); the disposition model ",
    "describes the parent only."
  )
  reference <- paste(
    "Spreitzer I, Keife J, Strasser T, Kalaba P, Lubec J, Neuhaus W, Lubec G,",
    "Langer T, Wackerlig J, Loryan I. Pharmacokinetics of Novel Dopamine",
    "Transporter Inhibitor CE-123 and Modafinil with a Focus on Central Nervous",
    "System Distribution. Int J Mol Sci. 2023;24(23):16956.",
    "doi:10.3390/ijms242316956.",
    sep = " "
  )
  vignette <- "Spreitzer_2023_CE123_modafinil_cns_distribution"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  # Cc = central (mg) / vc (L) has units mg/L = ug/mL. The source reports
  # plasma concentrations in ng/mL (Table S2) and nM (Table 2); 1 ug/mL =
  # 1000 ng/mL, and nM = ug/mL / MW(g/mol) * 1e6 with MW = 273.4 g/mol
  # (Table S4). Unit conversions are done in the validation vignette; the
  # steady-state Kp,uu validation is a concentration ratio and unit-free.

  compartmentData <- list(
    central = list(analyte = "R-modafinil", units = "mg", specimen = "plasma", verified = TRUE),
    brain = list(analyte = "R-modafinil", units = "mg", specimen = "brain ISF", verified = TRUE)
  )

  covariateData <- list(
    # No covariate effects: the CMA parameters are single determined values for
    # the pooled male Sprague-Dawley cohort (n = 3 rats), not a covariate model.
  )

  population <- list(
    species = "rat (Sprague-Dawley, male)",
    n_subjects = 3L,
    sex_female_pct = 0,
    weight_range = "250-300 g",
    disease_state = "Healthy drug-naive male Sprague-Dawley rats.",
    dose_range = paste(
      "20 mg/kg R-modafinil as a 4 h intravenous constant infusion (10 min",
      "loading infusion followed by a constant infusion to 4 h) in 10%",
      "2-hydroxypropyl-beta-cyclodextrin in 0.9% saline via a femoral vein",
      "catheter, targeting a steady-state total plasma concentration of",
      "~1000 ng/mL."
    ),
    regions = "Sweden (Uppsala University).",
    notes = paste(
      "Neuro-pharmacokinetic parameters determined with the Combinatory Mapping",
      "Approach (CMA): systemic CL and apparent Vd from a pilot systemic PK",
      "study; CLin / CLef from in vitro blood-brain-barrier permeability and the",
      "unbound brain-to-plasma ratio; fu,plasma by equilibrium dialysis;",
      "Vu,brain by the in vitro brain-slice method; brain weight 1.8 g, rat",
      "weight 0.3 kg (Table S4). Structural clearances and volumes are absolute",
      "(L/h, L) for the 0.3 kg rat, not body-weight normalised. fu,brain = 0.23",
      "and Kp,uu,cell = Vu,brain * fu,brain = 0.85 (Table 2) describe intra-brain",
      "cell partitioning and are reported in the vignette; they are not part of",
      "the plasma-brain disposition ODE. R-modafinil is hydrolysed to modafinic",
      "acid in rat plasma (~50% in 4 h); 10% dimethylformamide was used to",
      "stabilise it in the in vitro binding assays. The S6 simulated profiles",
      "were produced in Berkeley Madonna v8.3.18."
    )
  )

  ini({
    # All parameters are fixed determined inputs (Spreitzer 2023 Table S4 and
    # Table 2): the model is a forward Berkeley Madonna simulation, not a
    # population fit, so nothing was estimated from the in-vivo infusion data.

    lcl <- fixed(log(1.498))
    label("Systemic (total) clearance CL (L/h)") # Table S4 'Systemic clearance, CL' = 1.498 L/h

    lvc <- fixed(log(1.022))
    label("Apparent (total) volume of distribution Vd (L)") # Table S4 'Apparent volume of distribution, Vd' = 1.022 L

    lcl_bbb_influx <- fixed(log(0.025))
    label("Blood-brain-barrier influx clearance CLin (L/h)") # Table S4 'Clin' = 0.025 L/h

    lcl_bbb_efflux <- fixed(log(0.261))
    label("Blood-brain-barrier efflux clearance CLef (L/h)") # Table S4 'Clout' = 0.261 L/h

    lv_brain <- fixed(log(0.006714))
    label("Unbound volume of distribution in brain Vu,brain (L)") # Table S4 'Vu,brain' = 0.006714 L (= 3.73 mL/g x 1.8 g brain)

    fu <- fixed(0.797)
    label("Fraction unbound in plasma fu,plasma (unitless)") # Table 2 / Table S4 'fu,plasma' = 0.797

    # No IIV reported (deterministic CMA simulation); residual error not
    # reported, fixed to 0 so the typical-value profile is returned exactly.
    propSd <- fixed(0)
    label("Proportional residual error on plasma concentration (fraction)") # not reported; deterministic simulation

    propSd_Cbrain <- fixed(0)
    label("Proportional residual error on brain ISF concentration (fraction)") # not reported; deterministic simulation
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    cl_bbb_influx <- exp(lcl_bbb_influx)
    cl_bbb_efflux <- exp(lcl_bbb_efflux)
    v_brain <- exp(lv_brain)

    # Observed concentrations: Cc is total plasma; Cbrain = brain / Vu,brain is
    # the unbound brain interstitial-fluid concentration (Cu,brain,ISF).
    Cc <- central / vc
    Cbrain <- brain / v_brain

    # Two-compartment plasma / brain exchange (Spreitzer 2023 Figure S5).
    # Plasma loses drug to systemic elimination and to unbound-driven BBB
    # influx, and regains drug by BBB efflux. The brain state has no metabolism
    # or other loss, only BBB exchange. Infusion (R0) enters central via the
    # event table.
    d/dt(central) <- -cl * Cc - cl_bbb_influx * fu * Cc + cl_bbb_efflux * Cbrain
    d/dt(brain) <- cl_bbb_influx * fu * Cc - cl_bbb_efflux * Cbrain

    Cc ~ prop(propSd)
    Cbrain ~ prop(propSd_Cbrain)
  })
}
