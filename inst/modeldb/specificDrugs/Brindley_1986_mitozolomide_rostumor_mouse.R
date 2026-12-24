Brindley_1986_mitozolomide_rostumor_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). One-compartment pharmacokinetic model for",
    "mitozolomide after a single 10 mg/kg intraperitoneal dose in female AKR",
    "mice bearing a subcutaneous Ridgeway osteogenic sarcoma (ROS)",
    "(Brindley 1986). Same structure as the non-tumour-bearing model",
    "(Brindley_1986_mitozolomide_mouse) but with faster plasma elimination:",
    "the plasma half-life is significantly shorter in tumour-bearing mice",
    "(P < 0.02). Parameterised by apparent clearance (CL/F) and central",
    "volume (V/F), each scaled linearly by body weight; the i.p. dose is",
    "modelled as an input to the central compartment (rapid absorption, no",
    "absorption rate constant reported). CL/F and V/F are derived from the",
    "reported plasma half-life and area under the curve. Deterministic: no",
    "between-animal or residual variability was estimated."
  )
  reference <- paste(
    "Brindley CJ, Antoniw P, Newlands ES (1986). Plasma and tissue",
    "disposition of mitozolomide in mice. Br J Cancer 53(1):91-97.",
    "doi:10.1038/bjc.1986.13.",
    sep = " "
  )
  vignette <- "Brindley_1986_mitozolomide_mouse"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales clearance (cl = exp(lcl) * WT) and central volume",
        "(vc = exp(lvc) * WT), so lcl and lvc are the per-kg CL/F and V/F.",
        "A dose given in mg together with WT-proportional volume makes the",
        "predicted concentration independent of WT. Study mice weighed",
        "20-25 g (0.020-0.025 kg); the body weight of tumour-bearing mice",
        "did not appreciably differ from controls (no cachexia)."
      ),
      source_name = "body weight"
    )
  )

  compartmentData <- list(
    central = list(analyte = "mitozolomide", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "mouse (AKR, female)",
    n_subjects = NA_integer_,
    n_studies = 4L,
    age_range = "adult; not stated",
    weight_range = "20-25 g",
    sex_female_pct = 100,
    disease_state = "bearing a subcutaneous Ridgeway osteogenic sarcoma (ROS); tumour ~1 g at excision",
    dose_range = "10 mg/kg i.p. single dose (dissolved in dimethylsulphoxide/saline 1:5)",
    regions = "UK (Charing Cross Hospital, London)",
    notes = paste(
      "Mean concentration-time data from at least 4 independent experiments",
      "with replicate mice at each sampling time (0, 0.25, 0.5, 1.0, 2.0,",
      "3.0, 4.0 h); the total number of animals is not reported, so",
      "n_subjects is NA. Plasma mitozolomide followed a one-compartment",
      "model (r > 0.98) fitted with the STRIPE program (Methods). Plasma,",
      "liver, lung and kidney half-lives were significantly shorter than in",
      "non-tumour-bearing mice; the plasma AUC difference (16.7 vs 20.1",
      "ug.h/ml) was not significant. Tissue half-lives and AUCs are",
      "reproduced in the validation vignette rather than modelled here."
    )
  )

  ini({
    # CL/F = dose 10 mg/kg / plasma AUC(0-inf) 16.7 ug.h/ml (Results, p.94);
    # i.p. dose assumed fully absorbed (F = 1). The AUC difference from
    # control was not significant.
    lcl <- log(0.5988)
    label("Apparent clearance CL/F (L/h/kg)")
    # V/F = (CL/F) / ke, with ke = ln(2) / plasma t1/2 0.555 h
    # (Table I, tumour-bearing; P < 0.02 vs non-tumour-bearing).
    lvc <- log(0.4795)
    label("Apparent central volume V/F (L/kg)")
    # No residual-error model was reported; parameters came from log-linear
    # regression and trapezoidal AUC (STRIPE, Methods). Held at zero.
    propSd <- fixed(0)
    label("Proportional residual error (fraction)")
  })

  model({
    cl <- exp(lcl) * WT
    vc <- exp(lvc) * WT
    kel <- cl / vc
    d/dt(central) <- -kel * central
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
