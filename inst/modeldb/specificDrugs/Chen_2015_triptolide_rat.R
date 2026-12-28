Chen_2015_triptolide_rat <- function() {
  description <- paste(
    "Preclinical (rat, Sprague-Dawley male). One-compartment open model with",
    "first-order absorption for triptolide delivered transdermally as a",
    "triptolide-loaded liposome hydrogel patch (TP-LHP) applied under a 200 um",
    "microneedle array, in a rat model of collagen-induced arthritis. The paper",
    "fitted the transdermal plasma profile (DAS software) to the closed-form",
    "Bateman equation C = 303.59 * (exp(-0.064 t) - exp(-0.287 t)) ng/mL after a",
    "single 1.6 mg/kg transdermal dose, giving an absorption rate 0.287 1/h and",
    "an elimination rate 0.064 1/h. This file encodes that one-compartment",
    "first-order-absorption model with the apparent volume and apparent",
    "clearance back-solved from the fitted coefficient, absorption rate and",
    "elimination rate (CL/F and V/F are apparent because the absolute",
    "bioavailability of the patch is not identifiable). The intragastric (i.g.)",
    "comparator arm is summarised by non-compartmental parameters only (Table 4)",
    "and is not encoded, because the paper gives an explicit generative equation",
    "for the transdermal arm alone and its tabulated i.g. half-lives, Tmax and",
    "Cmax are not mutually consistent under a single Bateman model. The",
    "pharmacodynamic read-outs (joint swelling, serum IL-1beta and IL-6, organ",
    "coefficients, synovial Flk-1 / Flt-4 / HIF-1alpha expression) are reported",
    "as between-dose-group ANOVA comparisons, not an exposure-response model, so",
    "no PD layer is extracted. Typical-value model: the paper reports no",
    "interindividual or residual variability (a mean-profile fit, n = 6), so no",
    "etas are declared and the residual error terms are fixed at zero.",
    sep = " "
  )
  reference <- paste(
    "Chen Y, Zhu Q, Zhang W, et al. Pharmacokinetic and pharmacodynamic study of",
    "triptolide-loaded liposome hydrogel patch under microneedles on rats with",
    "collagen-induced arthritis. Acta Pharm Sin B. 2015;5(6):569-576.",
    "doi:10.1016/j.apsb.2015.09.006. PMCID PMC4675819. Transdermal model",
    "equation and parameters are in the Pharmacokinetic study results and",
    "Table 4 (transdermal column).",
    sep = " "
  )
  vignette <- "Chen_2015_triptolide_rat"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales the apparent volume and apparent clearance linearly (per kg):",
        "the structural values are stored per kg because the paper doses in",
        "mg/kg, so plasma concentrations do not depend on WT. Study rats weighed",
        "180-200 g.",
        sep = " "
      ),
      source_name = "body weight"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "triptolide", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "triptolide", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley, male)",
    n_subjects = 6,
    n_studies = 1,
    age_range = "8-9 weeks",
    weight_range = "180-200 g",
    sex_female_pct = 0,
    disease_state = "Collagen-induced arthritis (CIA)",
    dose_range = paste(
      "Triptolide 1.6 mg/kg transdermal as a liposome hydrogel patch (TP-LHP)",
      "under a 200 um microneedle array, single dose (modelled arm). The i.g.",
      "comparator arm received 0.4 mg/kg orally (not encoded).",
      sep = " "
    ),
    regions = "China",
    notes = paste(
      "Twelve CIA rats, six per PK arm (group A i.g., group B transdermal",
      "TP-LHP under microneedles). Mean plasma concentration-time profiles",
      "(n = 6) were fitted with DAS software; the transdermal profile is",
      "Figure 5B and the parameters are Table 4.",
      sep = " "
    )
  )

  ini({
    # Absorption rate. Transdermal column of Table 4 gives t1/2(Ka) = 2.410 h,
    # i.e. ka = ln(2)/2.410 = 0.287 1/h, the fast exponent of the fitted
    # equation C = 303.59 * (exp(-0.064 t) - exp(-0.287 t)).
    lka <- fixed(log(0.287))
    label("First-order (transdermal) absorption rate ka (1/h)") # Table 4 transdermal t1/2(Ka) = 2.410 h; eq exponent 0.287

    # Apparent volume of distribution V/F, per kg. Back-solved from the fitted
    # coefficient A = 303.59 ng/mL = Dose * ka / (V/F * (ka - kel)) with
    # Dose = 1.6 mg/kg, ka = 0.287, kel = 0.064: V/F = 1.6 * 0.287 /
    # (0.30359 mg/L * 0.223) = 6.783 L/kg.
    lvc <- fixed(log(6.783))
    label("Apparent volume of distribution V/F per kg (L/kg)") # derived from eq coefficient 303.59 ng/mL, dose 1.6 mg/kg, ka, kel

    # Apparent clearance CL/F, per kg = kel * (V/F). Transdermal column of
    # Table 4 gives t1/2(K) = 10.831 h, i.e. kel = ln(2)/10.831 = 0.064 1/h
    # (the slow exponent of the fitted equation); CL/F = 0.064 * 6.783 =
    # 0.4341 L/h/kg.
    lcl <- fixed(log(0.4341))
    label("Apparent clearance CL/F per kg (L/h/kg)") # Table 4 transdermal t1/2(K) = 10.831 h (kel 0.064) times V/F

    # Residual error. The paper reports a single mean-profile fit with no
    # residual error model; fixed at zero.
    propSd <- fixed(0)
    label("Proportional residual error; not reported (fraction)")
    addSd <- fixed(0)
    label("Additive residual error; not reported (ng/mL)")
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc) * WT
    cl <- exp(lcl) * WT
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Plasma concentration in ng/mL (central in mg, vc in L -> mg/L; x1000).
    Cc <- central / vc * 1000
    Cc ~ add(addSd) + prop(propSd)
  })
}
