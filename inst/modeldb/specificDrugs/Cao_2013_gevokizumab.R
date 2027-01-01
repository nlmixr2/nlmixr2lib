Cao_2013_gevokizumab <- function() {
  description <- "Second-generation minimal physiologically-based PK (mPBPK) model for gevokizumab in adults (Cao 2013 Model A; clearance from plasma)"
  reference <- "Cao Y, Balthasar JP, Jusko WJ. Second-generation minimal physiologically-based pharmacokinetic model for monoclonal antibodies. J Pharmacokinet Pharmacodyn. 2013 Oct;40(5):597-607. doi:10.1007/s10928-013-9332-2. Gevokizumab plasma data digitized from Cavelti-Weder C et al. Diabetes Care. 2012;35(8):1654-1662 (PMID 22699287)."
  vignette <- "Cao_2013_gevokizumab"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")
  dosing <- "plasma"

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  compartmentData <- list(
    plasma = list(analyte = "gevokizumab", units = "mg", specimen = "plasma", verified = FALSE),
    tight = list(analyte = "gevokizumab", units = "mg", specimen = "tissue", verified = FALSE),
    leaky = list(analyte = "gevokizumab", units = "mg", specimen = "tissue", verified = FALSE),
    lymph = list(analyte = "gevokizumab", units = "mg", specimen = "lymph", verified = FALSE)
  )

  covariateData <- list()

  population <- list(
    n_subjects = NA_integer_,
    n_studies = 1,
    age_range = "adults (per Cavelti-Weder 2012 source study)",
    weight_range = "70 kg reference body weight (Cao 2013 Table 2 footnote)",
    sex_female_pct = NA_real_,
    race_ethnicity = NA,
    disease_state = "Type 2 diabetes mellitus (gevokizumab anti-IL-1beta humanized IgG2).",
    dose_range = "0.01, 0.03, 0.1, 0.3, 1, 3 mg/kg IV (Cao 2013 Figure 5 gevokizumab panel)",
    regions = NA,
    notes = "Cao 2013 Table 2, Model A. Parameters fit by Cao et al. to plasma concentration profiles digitized from Cavelti-Weder C et al. Diabetes Care 2012;35:1654-1662 (PMID 22699287). The fit used a typical-value structural mPBPK model in ADAPT 5; no IIV or covariate effects were estimated."
  )

  ini({
    reflection_vascular_tight <- 0.931; label("Vascular reflection coefficient for tight tissues (unitless)")  # Cao 2013 Table 2 (Model A): 0.931 (CV 2.58%)
    reflection_vascular_leaky <- 0.837; label("Vascular reflection coefficient for leaky tissues (unitless)")  # Cao 2013 Table 2 (Model A): 0.837 (CV 2.63%)
    lcl   <- log(0.16032); label("Plasma clearance (L/day)")                          # Cao 2013 Table 2 (Model A): CLp = 0.00668 L/h (CV 1.87%) = 0.16032 L/day
  })

  model({
    sigmal     <- 0.2
    kp         <- 0.8
    vplasma    <- 2.6
    visf       <- 15.6
    lymphflow  <- 2.9

    vtight  <- 0.65 * visf * kp
    vleaky  <- 0.35 * visf * kp
    l1      <- 0.33 * lymphflow
    l2      <- 0.67 * lymphflow
    # Cao 2013 p. 3 (below Eqs 1-4): "The Vlymph is lymph volume, assumed
    # equal to blood volume [21]"; no number is printed. 5.2 L is the 70 kg
    # blood volume and the lymph volume VL that Mavroudis, Ayyar & Jusko 2019
    # (CPT Pharmacometrics Syst Pharmacol 8:557, Table 1, p. 560) list for
    # this model.
    vlymph  <- 5.2

    cl <- exp(lcl)

    cp     <- plasma / vplasma
    ctight <- tight  / vtight
    cleaky <- leaky  / vleaky
    clymph <- lymph  / vlymph

    d/dt(plasma) <- clymph * lymphflow -
                    cp * l1 * (1 - reflection_vascular_tight) -
                    cp * l2 * (1 - reflection_vascular_leaky) -
                    cl * cp
    d/dt(tight)  <- l1 * (1 - reflection_vascular_tight) * cp -
                    l1 * (1 - sigmal) * ctight
    d/dt(leaky)  <- l2 * (1 - reflection_vascular_leaky) * cp -
                    l2 * (1 - sigmal) * cleaky
    d/dt(lymph)  <- l1 * (1 - sigmal) * ctight +
                    l2 * (1 - sigmal) * cleaky -
                    clymph * lymphflow

    Cc <- cp
  })
}
