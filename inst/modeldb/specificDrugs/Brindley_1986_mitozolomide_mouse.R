Brindley_1986_mitozolomide_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). One-compartment pharmacokinetic model for",
    "mitozolomide after a single 10 mg/kg intraperitoneal dose in",
    "non-tumour-bearing female AKR mice (Brindley 1986). Parameterised by",
    "apparent clearance (CL/F) and central volume (V/F), each scaled",
    "linearly by body weight. The i.p. dose is modelled as an input to the",
    "central compartment because absorption was rapid (plasma peak within",
    "~10 min) and no absorption rate constant was reported. CL/F and V/F are",
    "derived from the reported plasma elimination half-life and area under",
    "the curve. Deterministic: no between-animal or residual variability",
    "was estimated."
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
        "20-25 g (0.020-0.025 kg)."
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
    disease_state = "healthy (non-tumour-bearing)",
    dose_range = "10 mg/kg i.p. single dose (dissolved in dimethylsulphoxide/saline 1:5)",
    regions = "UK (Charing Cross Hospital, London)",
    notes = paste(
      "Mean concentration-time data from at least 4 independent experiments",
      "with replicate mice at each sampling time (0, 0.25, 0.5, 0.75, 1.0,",
      "1.5, 2.0, 2.5, 3.0, 4.0 h); the total number of animals is not",
      "reported, so n_subjects is NA. Plasma mitozolomide followed a",
      "one-compartment model (r > 0.98) fitted with the STRIPE program",
      "(Methods). Plasma protein binding was reported as 67.1 +/- 1.6%; the",
      "paper calls the drug 'moderately bound' but the stated formula",
      "(ultrafiltrate / whole-plasma concentration) computes the unbound",
      "fraction, so whether 67.1% is the bound or free fraction is ambiguous",
      "in the source. Protein binding is not used in this model. Tissue",
      "half-lives and AUCs (liver, lung, kidney, muscle, spleen, brain) and",
      "the phenobarbitone-pretreatment AUC comparison are reported in the",
      "paper and reproduced in the validation vignette rather than modelled",
      "here."
    )
  )

  ini({
    # CL/F = dose 10 mg/kg / plasma AUC(0-inf) 20.1 ug.h/ml (Results, p.93);
    # i.p. dose assumed fully absorbed (F = 1).
    lcl <- log(0.4975)
    label("Apparent clearance CL/F (L/h/kg)")
    # V/F = (CL/F) / ke, with ke = ln(2) / plasma t1/2 0.725 h
    # (Table I, non-tumour-bearing).
    lvc <- log(0.5204)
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
