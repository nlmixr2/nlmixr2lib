DArcy_2012_amikacin <- function() {
  description <- paste(
    "One-compartment IV-infusion pharmacokinetic model for amikacin in",
    "critically ill adults with sepsis and acute renal failure during",
    "continuous venovenous haemodiafiltration (CVVHDF; D'Arcy 2012).",
    "Typical values are the means of five individual one-compartment",
    "WinNonlin fits (two-stage analysis) to multiple serum concentrations",
    "over one dosing interval; clearance is total body clearance while on",
    "CVVHDF. No between-subject or residual variability was estimated; the",
    "model is deterministic."
  )
  reference <- paste(
    "D'Arcy DM, Casey E, Gowing CM, Donnelly MB, Corrigan OI (2012).",
    "An open prospective study of amikacin pharmacokinetics in critically",
    "ill patients during treatment with continuous venovenous",
    "haemodiafiltration. BMC Pharmacol Toxicol 13:14.",
    "doi:10.1186/2050-6511-13-14."
  )
  vignette <- "DArcy_2012_amikacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "amikacin", units = "mg", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 5L,
    n_studies = 1L,
    age_range = "57-70 years (mean 63.4 +/- 5.6)",
    weight_range = "not reported",
    sex_female_pct = 40,
    disease_state = paste(
      "Critically ill ICU adults with acute renal failure requiring CVVHDF;",
      "four with sepsis (Pseudomonas aeruginosa, Acinetobacter baumannii,",
      "Klebsiella pneumoniae, or empiric cover); APACHE II 26.6 +/- 7.8;",
      "two with concomitant liver impairment"
    ),
    renal_function = paste(
      "Anuric at the start of CVVHDF; Jelliffe creatinine clearance 2-10",
      "mL/min (mean 6) on day 1 before CVVHDF"
    ),
    renal_replacement = paste(
      "CVVHDF with a 0.6 m^2 AN69HF filter (Prisma M100), blood flow",
      "200 mL/min, dialysate 1-2 L/h, ultrafiltration and predilution",
      "replacement 2 L/h each; measured effluent flow 3.5 +/- 0.6 L/h"
    ),
    dose_range = paste(
      "300-1500 mg IV over 30 min every 12-32 h (routine ICU practice);",
      "fitted intervals 600-1500 mg"
    ),
    regions = "Ireland (Dublin)",
    notes = paste(
      "Open prospective non-interventional study (Table 1). 68 serum",
      "concentrations by fluorescence polarisation immunoassay (TDx).",
      "At least seven samples (end of infusion and 1, 2, 5, 8, 12, 18 h)",
      "over one dosing interval per patient were fitted individually."
    )
  )

  ini({
    # Table 2, 'Mean' row of the five individual one-compartment WinNonlin
    # fits (profiles P1B, P2C, P3C, P4B, P5C). The means are self-consistent:
    # mean k 0.116 /h x 30.05 L = 3.49 L/h.
    lcl <- log(3.48); label("Total body clearance on CVVHDF (L/h)") # Table 2 'TBC (l h-1)' mean = 3.48
    lvc <- log(30.05); label("Volume of distribution (L)") # Table 2 'Vd(l)' mean = 30.05

    # Individual fits only (two-stage); no residual variance was reported.
    addSd <- fixed(0); label("Additive residual error; not estimated (mg/L)")
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)

    kel <- cl / vc

    d/dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
