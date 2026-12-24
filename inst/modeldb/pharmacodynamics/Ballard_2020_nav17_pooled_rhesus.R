Ballard_2020_nav17_pooled_rhesus <- function() {
  description <- paste(
    "Preclinical (rhesus macaque). Pooled cross-compound direct-Emax IVIVC",
    "model relating NaV1.7 target modulation to a dimensionless translational",
    "exposure metric, pooled across 27 small-molecule voltage-gated",
    "sodium-channel NaV1.7 inhibitors (Ballard 2020 Eq. 5, Figure 3b).",
    "The exposure driver x is the total plasma concentration corrected for the",
    "measured rhesus plasma fraction unbound and normalized to the intrinsic in",
    "vitro rhesus NaV1.7 potency: x = Cp * fu / IC50. A direct (no-hysteresis)",
    "Emax relationship then gives the percent inhibition of the odor-evoked",
    "olfactory-bulb fMRI response: E = Emax * x / (EC50 + x), with Emax held at",
    "100 percent and E0 held at 0. The single estimated EC50 is the fold over",
    "in vitro potency, on an unbound basis, needed for 50 percent effect, i.e.",
    "an in vitro to in vivo scaling factor (estimate 2.35, interpreted as the",
    "pooled 2.4-fold shift).",
    "PD-only and algebraic: the total plasma concentration CP_NAV17_INHIBITOR_UM",
    "(umol/L), the plasma fraction unbound FU, and the in vitro potency",
    "IC50_NAV17 (umol/L) are required per-record inputs; there is no PK time",
    "course and no dosing event.",
    "The sibling file Ballard_2020_nav17_olfaction_rhesus carries the",
    "compound-specific effect-compartment PK-PD model that accounts for",
    "hysteresis."
  )
  reference <- paste(
    "Ballard JE, Pall P, Vardigan J, Zhao F, Holahan MA, Kraus R, Li Y,",
    "Henze D, Houghton A, Burgey CS, Gibson C. Application of",
    "Pharmacokinetic-Pharmacodynamic Modeling to Inform Translation of In Vitro",
    "NaV1.7 Inhibition to In Vivo Pharmacological Response in Non-human Primate.",
    "Pharm Res. 2020;37(10):181. doi:10.1007/s11095-020-02914-9"
  )
  vignette <- "Ballard_2020_nav17_olfaction"

  depends <- c("CP_NAV17_INHIBITOR_UM", "FU", "IC50_NAV17")

  units <- list(
    time = "h",
    dosing = "(none; PD-only algebraic model fed by external covariates)",
    concentration = paste(
      "the covariate CP_NAV17_INHIBITOR_UM and the in vitro potency IC50_NAV17 are in",
      "umol/L; FU is a unitless fraction; the output olfaction_inhibition is a",
      "percent inhibition"
    )
  )

  covariateData <- list(
    CP_NAV17_INHIBITOR_UM = list(
      description = paste(
        "Total (bound + unbound) plasma concentration of the NaV1.7 inhibitor,",
        "supplied per record. In Ballard 2020 Figure 3b this was the average",
        "total plasma concentration at the end of the 1-h infusion for each",
        "dose group of each compound."
      ),
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Multiplied by FU and divided by IC50_NAV17 to form the dimensionless",
        "exposure driver x (Eq. 5). Set to 0 for the vehicle control."
      ),
      source_name = "Cp (Ballard 2020 Eq. 5)"
    ),
    FU = list(
      description = paste(
        "Measured fraction of the NaV1.7 inhibitor unbound in rhesus plasma",
        "(equilibrium dialysis), supplied per compound."
      ),
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Unitless fraction (Table I, range 0.001 to 0.341 across the 27",
        "compounds). Enters Eq. 5 multiplicatively to convert the total plasma",
        "concentration to an unbound one."
      ),
      source_name = "fu,p (Ballard 2020 Eq. 5, Table I)"
    ),
    IC50_NAV17 = list(
      description = paste(
        "Intrinsic in vitro half-maximal inhibitory concentration of the",
        "compound against recombinant rhesus NaV1.7 (QUBE patch clamp),",
        "supplied per compound."
      ),
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Table I, range 0.103 to 20.9 umol/L across the 27 compounds. The",
        "assay medium contained no plasma or serum, so the measured IC50 is",
        "treated as the free (unbound) potency and is used directly as the",
        "denominator of the exposure driver x (Eq. 5)."
      ),
      source_name = "in vitro IC50 (Ballard 2020 Eq. 5, Table I)"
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
      "olfaction assay"
    ),
    dose_range = paste(
      "27 compounds plus vehicle, typically 1 to 3 dose groups each (up to 7",
      "for Compound 6), roughly 3 animals per group; fMRI olfaction doses span",
      "about 0.03 to 10 mg/kg IV bolus plus 1-h infusion (Online Resource 1,",
      "Table S1)."
    ),
    notes = paste(
      "Pooled cross-compound exposure-response fitted with a naive-pooled",
      "algorithm and additive residual error in Phoenix 64 (Ballard 2020",
      "Modeling & Simulation). The residual-error magnitude is not reported, so",
      "no residual SD is encoded (additive residual held at 0). This direct",
      "Emax model does not account for compound-specific hysteresis; the",
      "companion effect-compartment model does."
    )
  )

  ini({
    # Ballard 2020 Figure 3b / Eq. 5. The exposure driver is dimensionless
    # (unbound plasma concentration normalized to in vitro potency), so the
    # estimated EC50 is a dimensionless in vitro to in vivo scaling factor.
    lec50 <- log(2.35)
    label("Scaling-factor EC50: fold over in vitro potency for half-maximal effect (unitless)") # Figure 3b / IVIVC Results: EC50 = 2.35 (SE 0.42)

    emax <- fixed(100)
    label("Maximum attainable inhibition Emax, held constant (%)") # Ballard 2020 Results: Emax held at 100 percent

    e0 <- fixed(0)
    label("Baseline inhibition E0, held constant (%)") # Ballard 2020 Results: E0 held at 0

    # Additive residual error: used in the fit but its magnitude is not
    # reported, so it is held at 0 (no estimate to carry).
    addSd_olfaction_inhibition <- fixed(0)
    label("Additive residual SD on percent inhibition, not reported and held at 0 (%)") # Ballard 2020 Modeling & Simulation: additive residual error, magnitude not reported
  })

  model({
    ec50 <- exp(lec50)

    # Dimensionless translational exposure: unbound plasma concentration
    # normalized to in vitro rhesus NaV1.7 potency (Ballard 2020 Eq. 5)
    x <- CP_NAV17_INHIBITOR_UM * FU / IC50_NAV17

    olfaction_inhibition <- e0 + emax * x / (ec50 + x)

    olfaction_inhibition ~ add(addSd_olfaction_inhibition)
  })
}
