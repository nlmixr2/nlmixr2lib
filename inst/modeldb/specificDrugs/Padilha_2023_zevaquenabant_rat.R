Padilha_2023_zevaquenabant_rat <- function() {
  description <- paste(
    "Preclinical (rat, male Sprague-Dawley). PBPK-derived reduced one-compartment",
    "intravenous disposition model for zevaquenabant (S-MRI-1867), a dual",
    "cannabinoid-receptor-1 / inducible-nitric-oxide-synthase inhibitor developed",
    "for Hermansky-Pudlak syndrome pulmonary fibrosis. The source paper built a",
    "whole-body PBPK model in GastroPlus 9.5 with an ACAT oral-absorption model,",
    "perfusion-limited tissue distribution and a permeability-limited brain with",
    "active efflux; that whole-body structure is a GastroPlus platform model whose",
    "ODEs, organ volumes, blood flows, tissue partition coefficients and",
    "dissolution parameters are NOT written out in the publication (they live in",
    "Supplementary Tables 1-3, not reproduced here) and are therefore not encoded.",
    "What IS fully reported is the distribution-and-elimination summary the PBPK",
    "produced per species (Table 5): systemic plasma clearance and steady-state",
    "volume of distribution, whose pair satisfies t(1/2) = ln2 * Vss / CL to within",
    "1.4% on every species row, i.e. the model's own plasma-level summary is",
    "mono-exponential. This file encodes that reduced intravenous disposition for",
    "the rat. Intravenous dosing; linear elimination; no absorption model (the",
    "oral ACAT layer is platform-internal and not reproducible). The paper reports",
    "no interindividual variance and no residual-error model, so all etas are",
    "omitted and both residual-error terms are fixed(0).",
    sep = " "
  )
  reference <- paste(
    "Padilha EC, Yang M, Shah R, Wang AQ, Duan D, Park JK, Zawatsky DE,",
    "Malicdan MCV, Kunos G, Iyer MR, Gaucher J, Ravenelle F, Cinar R, Xu X.",
    "In vitro and in vivo pharmacokinetic characterization, chiral conversion and",
    "PBPK scaling towards human PK simulation of S-MRI-1867, a drug candidate for",
    "Hermansky-Pudlak syndrome pulmonary fibrosis.",
    "Biomed Pharmacother. 2023;168:115178. doi:10.1016/j.biopha.2023.115178.",
    "PMCID PMC10715448.",
    "The PBPK-derived distribution and elimination parameters (CLp, Vdss, t1/2) per",
    "species are Table 5; the observed non-compartmental IV parameters used as the",
    "validation target are Table 2. Rat PK study design (single IV 2 and 3 mg/kg,",
    "body weight 300-330 g) is Methods 'Rat PK studies'.",
    sep = " "
  )
  vignette <- "Padilha_2023_zevaquenabant"
  # Table 2 reports plasma concentrations in ng/mL and AUC in ng*h/mL; this file
  # works in mg/L (numerically identical to ug/mL), so 1 mg/L = 1000 ng/mL. Dose
  # in mg with volume in L gives concentrations in mg/L.
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales both clearance and volume, which Table 5 reports per kg body weight",
        "(CLp in mL/min/kg, Vdss in L/kg). For a per-kg intravenous dose the weight",
        "cancels in the predicted concentration; it matters only when an absolute",
        "mg dose is given. The rat IV PK study used male Sprague-Dawley rats",
        "weighing 300-330 g (Methods 'Rat PK studies').",
        sep = " "
      ),
      source_name = "body weight"
    )
  )

  compartmentData <- list(
    central = list(analyte = "zevaquenabant", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "rat (male Sprague-Dawley)",
    n_subjects = 3,
    age_range = NA_character_,
    weight_range = "300-330 g",
    sex_female_pct = 0,
    disease_state = "Healthy male Sprague-Dawley rats",
    dose_range = "Single intravenous 2 or 3 mg/kg (Table 2)",
    regions = "Canada (IRIC, University of Montreal) and United States",
    notes = paste(
      "n = 3 per treatment group. The PBPK model (Table 5) gives a single rat CLp",
      "(9.67 mL/min/kg) and Vdss (4.48 L/kg); the two observed IV doses in Table 2",
      "(CLp 12.1 / 9.1 mL/min/kg, Vdss 4.2 / 3.7 L/kg at 2 / 3 mg/kg) bracket the",
      "model value.",
      sep = " "
    )
  )

  ini({
    lcl_per_kg <- fixed(log(0.5802))
    label("Clearance per kg body weight (L/h/kg)") # Table 5 rat CLp 9.67 mL/min/kg x 0.06 = 0.5802 L/h/kg
    lvc_per_kg <- fixed(log(4.48))
    label("Steady-state volume of distribution per kg body weight (L/kg)") # Table 5 rat Vdss 4.48 L/kg
    addSd <- fixed(0)
    label("Additive residual error; not published by Padilha 2023 (mg/L)")
    propSd <- fixed(0)
    label("Proportional residual error; not published by Padilha 2023 (fraction)")
  })

  model({
    # One-compartment intravenous disposition. zevaquenabant is given only
    # intravenously in this file; there is no absorption model and F = 1. For a
    # one-compartment reduction the steady-state volume equals the central volume,
    # so Vdss is used directly as Vc.
    cl <- exp(lcl_per_kg) * WT
    vc <- exp(lvc_per_kg) * WT
    kel <- cl / vc

    d/dt(central) <- -kel * central

    Cc <- central / vc

    Cc ~ add(addSd) + prop(propSd)
  })
}
