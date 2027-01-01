Haraya_2021_genericMab_mbma <- function() {
  description <- paste0(
    "MBMA. Generic two-compartment linear intravenous PK model for human ",
    "therapeutic IgG monoclonal antibodies (IgG1, IgG2, and IgG4), built from ",
    "the geometric mean parameters of 147 mAbs (103 with linear PK and 44 with ",
    "nonlinear PK whose linear parameters were taken from published ",
    "Michaelis-Menten or TMDD models; Haraya and Tachibana 2021, Table 1). ",
    "Parameters are body-weight-normalized (CL 3.32 mL/day/kg, Q 8.77 mL/day/kg, ",
    "Vc 44.2 mL/kg, Vp 36.7 mL/kg; 75 kg reference applied when body weight was ",
    "unavailable in source data) and scale linearly with WT. Q, Vc, and Vp are ",
    "fixed to the 147-mAb geometric means (matching the authors' workflow for ",
    "estimating mAb-specific CL and F from subcutaneous data and simulating IV ",
    "profiles), while lcl is initialized at the 147-mAb geometric mean. ",
    "Deterministic typical-value model with no inter-individual variability and ",
    "a placeholder propSd = fixed(0) (mean profiles were fitted in SAAMII with ",
    "1/y^2 weighting and no RUV or IIV was reported; subcutaneous ka is not ",
    "reported in the paper, so only IV disposition is encoded)."
  )

  reference <- paste(
    "Haraya K, Tachibana T.",
    "Estimation of Clearance and Bioavailability of Therapeutic Monoclonal",
    "Antibodies from Only Subcutaneous Injection Data in Humans Based on",
    "Comprehensive Analysis of Clinical Data.",
    "Clin Pharmacokinet. 2021;60(10):1325-1334.",
    "doi:10.1007/s40262-021-01023-z.",
    "PMID: 33954956. PMCID: PMC8505369.",
    sep = " "
  )

  vignette <- "Haraya_2021_genericMab"

  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ug/mL"
  )

  dosing <- "central"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear body-weight scaling: Table 1 reports CL and Q in mL/day/kg and",
        "Vc and Vp in mL/kg, multiplied by WT / 1000 inside model() to yield",
        "L/day and L. Methods 'Data Collection' states that 75 kg was applied",
        "when body weight information was unavailable in a source study."
      ),
      source_name = "WT"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "genericMab",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "genericMab",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 147L,
    n_mabs = 147L,
    weight_range = "Not tabulated across the 147 mAbs; 75 kg was assumed when source body weight was unavailable (Methods 'Data Collection')",
    disease_state = paste(
      "Mixed adult human populations (healthy volunteers and patients across",
      "therapeutic areas) receiving therapeutic IgG monoclonal antibodies",
      "(101 IgG1, 24 IgG2, and 22 IgG4; 103 linear PK in Group A and 44",
      "nonlinear PK in Group B)."
    ),
    dose_range = "Single intravenous clinical doses across 147 mAbs (and single subcutaneous doses for the 25-mAb validation subset); individual source citations are listed in Electronic Supplementary Tables 1 and 2 and Table 2.",
    regions = "Global (literature, patents, conference presentations, PMDA, FDA, and EMA regulatory documents).",
    notes = paste(
      "Meta-analysis of mean linear two-compartment PK parameters across 147",
      "human IgG mAbs (Group A: 103 linear mAbs, reported directly or fitted",
      "by two-compartment IV nonlinear least squares in SAAMII with 1/y^2",
      "weighting to digitized mean curves; Group B: 44 nonlinear mAbs with",
      "linear parameters from published Michaelis-Menten or TMDD models).",
      "Serum and plasma concentrations were treated as equivalent (Methods",
      "'Data Collection'). No significant differences were found between Group A",
      "and Group B or across IgG1/IgG2/IgG4 subclasses (Table 1; Figures 1-2),",
      "so all 147 mAbs were pooled. Validation used 25 linear mAbs with both",
      "IV and SC profiles (Table 2; Figures 3-4; Electronic Supplementary",
      "Figure 1)."
    )
  )

  ini({
    # =====================================================================
    # Geometric mean linear two-compartment PK parameters across 147 human
    # therapeutic IgG mAbs (Haraya & Tachibana 2021, Table 1, Total row;
    # reproduced from Electronic Supplementary Tables 1 and 2).
    #
    # In the authors' SC-estimation and IV-simulation workflow (Methods),
    # Q, Vc, and Vp are held constant at the 147-mAb geometric means while
    # CL is estimated per mAb; lcl is initialized here at the 147-mAb
    # geometric mean (3.32 mL/day/kg) for typical-mAb IV simulation or as a
    # prior starting value for estimation.
    # =====================================================================
    lcl <- log(3.32);         label("Weight-normalized clearance CL (mL/day/kg)")                    # Haraya 2021 Table 1 Total (n = 147): GM 3.32 (range 1.11-12.6) mL/day/kg
    lq  <- fixed(log(8.77));  label("Weight-normalized intercompartmental clearance Q (mL/day/kg)")  # Haraya 2021 Table 1 Total (n = 147): GM 8.77 (range 1.26-86.3) mL/day/kg; held constant in Methods
    lvc <- fixed(log(44.2));  label("Weight-normalized central volume of distribution Vc (mL/kg)")   # Haraya 2021 Table 1 Total (n = 147): GM 44.2 (range 21.3-86.7) mL/kg; held constant in Methods
    lvp <- fixed(log(36.7));  label("Weight-normalized peripheral volume of distribution Vp (mL/kg)") # Haraya 2021 Table 1 Total (n = 147): GM 36.7 (range 15.6-113) mL/kg; held constant in Methods

    # Residual error: SAAMII fittings used relative weighting (1/y^2) on mean
    # profiles and no residual-error SD was reported. Placeholder fixed(0);
    # re-specify before fitting data.
    propSd <- fixed(0); label("Proportional residual error; not reported (fraction)") # Haraya 2021 Methods 'Analysis': relative weight 1/y^2 in SAAMII; RUV SD not reported
  })

  model({
    # Linear body-weight scaling from mL/day/kg (or mL/kg) to L/day (or L).
    # At the paper's 75 kg reference weight: CL = 0.249 L/day,
    # Q = 0.658 L/day, Vc = 3.315 L, Vp = 2.753 L.
    cl <- exp(lcl) * WT / 1000
    q  <- exp(lq)  * WT / 1000
    vc <- exp(lvc) * WT / 1000
    vp <- exp(lvp) * WT / 1000

    # Micro-constants (Electronic Supplementary Methods: CL = kel*Vc,
    # Q = k12*Vc, Vp = Vc*k12/k21).
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # Linear two-compartment IV disposition (Electronic Supplementary Methods).
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Central amount in mg divided by Vc in L gives mg/L = ug/mL (matching Fig. 4).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
