Ballard_2020_nav17_olfaction_rhesus <- function() {
  description <- paste(
    "Preclinical (rhesus macaque). Effect-compartment Emax PK-PD model",
    "relating the total plasma concentration of a small-molecule voltage-gated",
    "sodium-channel NaV1.7 inhibitor to the percent inhibition of the",
    "odor-evoked olfactory-bulb fMRI response (a non-invasive marker of NaV1.7",
    "target modulation) in anesthetized rhesus macaques, following an IV bolus",
    "plus 1-h IV infusion (Ballard 2020 Eqs. 6-7).",
    "A hypothetical effect compartment equilibrates with plasma at first-order",
    "rate ke0 to account for the counterclockwise hysteresis, and the effect",
    "compartment concentration drives a simple Emax relationship:",
    "dCe/dt = ke0 * (Cp - Ce); E = Emax * Ce / (EC50 + Ce), with Emax held at",
    "100 percent and the baseline E0 held at 0.",
    "Parameters default to the representative Compound 24 (Table II, the",
    "compound with the most complete PK and PD data, Figures 5-6); EC50 and ke0",
    "for the other nine compounds of Table II are listed in a comment in ini()",
    "for substitution.",
    "PD-only: the total plasma concentration CP_NAV17_INHIBITOR_UM (umol/L) is a",
    "required time-varying input, because the paper drove the fit with a",
    "two-compartment PK model fitted to satellite studies whose per-compound CL,",
    "CL2, V and V2 (and the compound molecular weights) are not reported.",
    "The sibling file Ballard_2020_nav17_pooled_rhesus carries the pooled",
    "cross-compound direct-Emax IVIVC model on the unbound-concentration-to-",
    "in-vitro-potency ratio."
  )
  reference <- paste(
    "Ballard JE, Pall P, Vardigan J, Zhao F, Holahan MA, Kraus R, Li Y,",
    "Henze D, Houghton A, Burgey CS, Gibson C. Application of",
    "Pharmacokinetic-Pharmacodynamic Modeling to Inform Translation of In Vitro",
    "NaV1.7 Inhibition to In Vivo Pharmacological Response in Non-human Primate.",
    "Pharm Res. 2020;37(10):181. doi:10.1007/s11095-020-02914-9"
  )
  vignette <- "Ballard_2020_nav17_olfaction"

  depends <- c("CP_NAV17_INHIBITOR_UM")

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external plasma-concentration covariate)",
    concentration = paste(
      "the driving covariate CP_NAV17_INHIBITOR_UM and the effect compartment are in",
      "umol/L; the output olfaction_inhibition is a percent inhibition"
    )
  )

  compartmentData <- list(
    effect = list(
      analyte = "NaV1.7 inhibitor (effect-site concentration)",
      units = "umol/L",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CP_NAV17_INHIBITOR_UM = list(
      description = paste(
        "Total (bound + unbound) plasma concentration of the NaV1.7 inhibitor",
        "at each record, supplied as a time-varying covariate that drives the",
        "effect compartment."
      ),
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Total, not unbound: the Table II EC50 estimates are on the total",
        "plasma scale. Set to 0 before the first dose. The paper generated this",
        "input by simulating a two-compartment PK model (Eq. 8) fitted to",
        "satellite rhesus PK data, whose per-compound CL, CL2, V and V2 are not",
        "reported; supply a measured or separately simulated trajectory. Use",
        "linear covariate interpolation",
        "(rxSolve(covsInterpolation = 'linear')) when the trajectory is on a",
        "coarse grid."
      ),
      source_name = "Cp (Ballard 2020 Eq. 6)"
    )
  )

  population <- list(
    species = "rhesus macaque",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_range = "4-12 kg (male and female rhesus macaques)",
    sex_female_pct = NA_real_,
    disease_state = paste(
      "healthy anesthetized rhesus macaques in a cerebral-blood-volume fMRI",
      "olfaction assay (isoflurane 0.25 percent plus dexmedetomidine infusion,",
      "Feraheme contrast)"
    ),
    dose_range = paste(
      "Compound 24: IV bolus / 1-h infusion of 0.03/0.03, 0.07/0.07, 0.15/0.15",
      "and 0.5/0.5 mg/kg (Online Resource 1, Table S1). Across the ten modeled",
      "compounds the fMRI olfaction doses spanned roughly 0.03 to 10 mg/kg",
      "bolus."
    ),
    notes = paste(
      "Effect-compartment PK-PD fitted per animal with a naive-pooled algorithm",
      "and additive residual error in Phoenix 64 (Ballard 2020 Modeling &",
      "Simulation). The residual-error magnitude and any between-animal",
      "variability are not reported, so no IIV or residual SD is encoded",
      "(additive residual held at 0). Species-specific inputs (intrinsic in",
      "vitro NaV1.7 potency, plasma fraction unbound, and plasma PK) were",
      "measured in rhesus; the effect compartment is empirical and has no",
      "directly measured concentration."
    )
  )

  ini({
    # Ballard 2020 Table II, effect-compartment Emax PK-PD model. Default
    # parameters are the representative Compound 24 (EC50 0.78 umol/L, ke0 1.65
    # per h), the compound with the richest PK/PD dataset (Figures 5-6). The
    # EC50 and ke0 of the other nine compounds can be substituted with ini():
    #
    #   Cpd   EC50 (umol/L)   ke0 (1/h)   in Figure-7 IVIVC?
    #     6   10.21           2.20        yes
    #    13   13.66           3.22        yes
    #    14   11.79           1.14        yes
    #    16    1.62           0.66        no  (EC50 CV 82 percent)
    #    18    5.97           1.39        yes
    #    21    1.25           0.62        no  (ke0 CV 67 percent)
    #    22    3.11           3.74        yes
    #    24    0.78           1.65        yes
    #    25    1.40           0.74        yes
    #    27    1.24           0.55        no  (EC50 CV 95, ke0 CV 93 percent)
    #
    # Only the seven compounds whose EC50 and ke0 both had CV below 50 percent
    # entered the in vitro to in vivo correlation (Figure 7).
    lec50 <- log(0.78)
    label("Effect-site concentration giving half-maximal inhibition, EC50 (umol/L)") # Table II, Compound 24 EC50 = 0.78 umol/L (SE 0.18, CV 23 percent)

    lke0 <- log(1.65)
    label("Effect-compartment equilibration rate constant ke0 (1/h)") # Table II, Compound 24 ke0 = 1.65 per h (SE 0.32, CV 20 percent)

    emax <- fixed(100)
    label("Maximum attainable inhibition Emax, held constant (%)") # Ballard 2020 Modeling & Simulation: Emax held at 100 percent

    e0 <- fixed(0)
    label("Baseline inhibition E0, held constant (%)") # Ballard 2020 Modeling & Simulation: E0 held at 0

    # Additive residual error: the paper used additive residual error but did
    # not report its magnitude, so it is held at 0 (no estimate to carry).
    addSd_olfaction_inhibition <- fixed(0)
    label("Additive residual SD on percent inhibition, not reported and held at 0 (%)") # Ballard 2020 Modeling & Simulation: additive residual error, magnitude not reported
  })

  model({
    ec50 <- exp(lec50)
    ke0 <- exp(lke0)

    # Effect compartment equilibrating with plasma (Ballard 2020 Eq. 6)
    d/dt(effect) <- ke0 * (CP_NAV17_INHIBITOR_UM - effect)

    # Emax relationship driven by the effect-compartment concentration
    # (Ballard 2020 Eq. 7)
    olfaction_inhibition <- e0 + emax * effect / (ec50 + effect)

    olfaction_inhibition ~ add(addSd_olfaction_inhibition)
  })
}
