Scharf_2022_vancomycin <- function() {
  description <- "One-compartment population PK model for continuously infused vancomycin in critically ill adults with sepsis or septic shock on continuous renal replacement therapy (CVVHD/CVVHDF), with a linear effluent-flow-rate effect on clearance and a saturable CytoSorb hemoadsorption clearance arm that decreases linearly with the drug amount already adsorbed on the cartridge (Scharf 2022)."
  reference <- "Scharf C, Weinelt F, Schroeder I, Paal M, Weigand M, Zoller M, Irlbeck M, Kloft C, Briegel J, Liebchen U. Does the cytokine adsorber CytoSorb reduce vancomycin exposure in critically ill patients with sepsis or septic shock? a prospective observational study. Ann Intensive Care. 2022;12:44. doi:10.1186/s13613-022-01017-5"
  vignette <- "Scharf_2022_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    RRT_CRRT_EFFLUENT_FLOW = list(
      description = "Total effluent flow rate of the continuous renal replacement circuit (CVVHD or CVVHDF)",
      units = "mL/h",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying within subject. Enters clearance linearly, centred on 2000 mL/h: cl = CL * (1 + 0.0003 * (RRT_CRRT_EFFLUENT_FLOW - 2000)) (Table 2 footnote a). The mL/h unit is confirmed by the Results statement that doubling the effluent flow from 2.0 to 4.0 L/h raises total CL by 60% (0.0003 * 2000 = 0.6). The Results paragraph on dosing recommendations writes the median as 'effluent flow rate=2000 mL/min', which is inconsistent with that statement and with the 2.0 L/h median dialysate flow of Table 1; the maintainers read it as mL/h. Every patient in the analysis was on CRRT throughout, so the model has no CRRT on/off gate.",
      source_name = "effluent flow rate"
    ),
    HEMOADSORB_ACTIVE = list(
      description = "Hemoadsorption-active indicator (1 while a CytoSorb cartridge is in the extracorporeal circuit, 0 otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no hemoadsorption cartridge in circuit)",
      notes = "Time-varying within subject. Gates the saturable CytoSorb adsorption clearance arm of Eq. 1. The model state 'adsorbed' is cumulative, so a simulation of a second session with a fresh cartridge must reset it to 0 at the cartridge change; the source analysis covered 20 CytoSorb treatments in 7 patients (Table 1).",
      source_name = "CytoSorb-treatment"
    )
  )

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE),
    adsorbed = list(analyte = "vancomycin", units = "mg", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 7L,
    n_studies = 1L,
    n_observations = 160L,
    age_range = "20-57 years (median 52)",
    weight_range = "56-130 kg (median 87)",
    sex_female_pct = 14,
    disease_state = "Critically ill adults with sepsis or septic shock (median SOFA 17, range 15-20) on continuous venovenous hemodialysis (CVVHD) or hemodiafiltration (CVVHDF), each receiving at least one CytoSorb hemoadsorption treatment. Low residual diuresis (median 0 mL/day, range 0-3550).",
    dose_range = "Continuous vancomycin infusion after a 2-h loading infusion (median loading dose 1500 mg, range 250-2000 mg); median maintenance infusion rate 58 mg/h (range 20-125 mg/h); median daily dose 1380 mg (range 240-3000 mg).",
    renal_function = "All on CRRT: dialysate flow median 2.0 L/h (1.5-3.0), substitution flow 1.5 L/h (1.5-3.0) when on CVVHDF, blood flow 6.0 L/h (4.8-12).",
    regions = "Single centre, University Hospital Munich (LMU), Germany (NCT03985605).",
    notes = "Table 1 of Scharf 2022: 7 patients (6 male), 160 vancomycin serum samples, 24 (15%) of them during 20 CytoSorb treatments (median treatment duration 6 h, range 1.7-27.9 h). Serum albumin median 2.4 g/dL (1.1-4.2). Total serum vancomycin measured by immunoassay (Roche Cobas 8000 c702)."
  )

  paper_specific_parameters <- c("lkmax_hemoadsorption")

  ini({
    lcl <- log(2.29); label("Typical clearance at 2000 mL/h effluent flow, without CytoSorb (L/h)") # Table 2, CL [L/h] = 2.29 (90% CI 1.97-2.64)
    lvc <- fixed(log(98.1)); label("Volume of distribution (L)") # Table 2, V [L] = 98.1, footnote a: fixed to previously estimated value
    cov_rrt_crrt_effluent_flow_cl <- fixed(0.0003); label("Linear effect of effluent flow rate on CL, per mL/h above 2000 mL/h (1/(mL/h))") # Table 2, COV effluent flow rate on CL = 0.0003, footnote a: fixed

    # CytoSorb saturable adsorption sub-model, linear-decrease form (Eq. 1):
    #   CL_Cytosorb(t) = V1 * kmax * (1 - A_Cytosorb(t) / Amax)
    lkmax_hemoadsorption <- log(0.068); label("Maximum CytoSorb adsorption rate constant at zero cartridge load (1/h)") # Table 2, kmax [h-1] = 0.068 (90% CI 0.0345-0.122)
    lamax_hemoadsorption <- log(572); label("Maximum vancomycin amount adsorbable by the CytoSorb cartridge (mg)") # Table 2, Amax [mg] = 572 (90% CI 305-1750)

    # Exponential IIV on CL reported as 14.4% CV: omega^2 = log(0.144^2 + 1) = 0.0205239
    etalcl ~ 0.0205239 # Table 2, IIV CL CV% = 14.4 (90% CI 0.8-29.9), shrinkage 6%

    addSd <- 3.55; label("Additive residual error (mg/L)") # Table 2, Additive error [mg/L] = 3.55 (90% CI 3.18-3.98)
  })
  model({
    vc <- exp(lvc)
    kmax_hemoadsorption <- exp(lkmax_hemoadsorption)
    amax_hemoadsorption <- exp(lamax_hemoadsorption)

    # Table 2 footnote a: individual CL = CL_typical * (1 + COV * (effluent - 2000))
    cl <- exp(lcl + etalcl) * (1 + cov_rrt_crrt_effluent_flow_cl * (RRT_CRRT_EFFLUENT_FLOW - 2000))

    # Eq. 1 (linear decrease of the adsorption clearance with cartridge load),
    # gated by the cartridge being in circuit. The arm is self-limiting: as
    # adsorbed approaches amax_hemoadsorption the clearance falls to zero.
    cl_hemoadsorption <- HEMOADSORB_ACTIVE * vc * kmax_hemoadsorption *
      (1 - adsorbed / amax_hemoadsorption)

    # Vancomycin is given by IV infusion into central. The adsorption arm is
    # added inside the derivative (not through a separate total-clearance
    # variable) so the explicit ODE is solved rather than a linear closed form.
    d/dt(central) <- -(cl + cl_hemoadsorption) * central / vc
    d/dt(adsorbed) <- cl_hemoadsorption * central / vc

    # Dose in mg and vc in L give mg/L, the unit of Table 2's additive error.
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
