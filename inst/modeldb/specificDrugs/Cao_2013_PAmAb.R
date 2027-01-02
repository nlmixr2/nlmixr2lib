Cao_2013_PAmAb <- function() {
  description <- "Second-generation minimal physiologically-based PK (mPBPK) model for PAmAb in adults (Cao 2013 Model A; clearance from plasma)"
  reference <- "Cao Y, Balthasar JP, Jusko WJ. Second-generation minimal physiologically-based pharmacokinetic model for monoclonal antibodies. J Pharmacokinet Pharmacodyn. 2013 Oct;40(5):597-607. doi:10.1007/s10928-013-9332-2. PAmAb plasma data digitized from Subramanian GM et al. Clin Infect Dis. 2005;41(1):12-20 (PMID 15937757)."
  vignette <- "Cao_2013_PAmAb"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")
  dosing <- "plasma"

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  compartmentData <- list(
    plasma = list(analyte = "PAmAb", units = "mg", specimen = "plasma", verified = FALSE),
    tight = list(analyte = "PAmAb", units = "mg", specimen = "tissue", verified = FALSE),
    leaky = list(analyte = "PAmAb", units = "mg", specimen = "tissue", verified = FALSE),
    lymph = list(analyte = "PAmAb", units = "mg", specimen = "lymph", verified = FALSE)
  )

  covariateData <- list()

  population <- list(
    n_subjects = NA_integer_,
    n_studies = 1,
    age_range = "healthy adult volunteers (per Subramanian 2005 source study)",
    weight_range = "70 kg reference body weight (Cao 2013 Table 2 footnote)",
    sex_female_pct = NA_real_,
    race_ethnicity = NA,
    disease_state = "Phase 1 single-dose study of PAmAb (a fully human monoclonal antibody against Bacillus anthracis protective antigen) in healthy volunteers (Subramanian 2005).",
    dose_range = "1, 3, 10, 20, 40 mg/kg IV (Cao 2013 Figure 5 PAmAb panel)",
    regions = NA,
    notes = "Cao 2013 Table 2, Model A. Parameters fit by Cao et al. to plasma concentration profiles digitized from Subramanian GM et al. Clin Infect Dis 2005;41:12-20 (PMID 15937757). sigma_tight was fixed at 0.950 in Cao 2013 (not estimated; CV reported as not applicable in Table 2)."
  )

  ini({
    reflection_vascular_tight <- fixed(0.950); label("Vascular reflection coefficient for tight tissues; from Cao 2013 (unitless)")  # Cao 2013 Table 2 (Model A): 0.950, fixed (footnote c "Not applicable")
    reflection_vascular_leaky <- 0.779; label("Vascular reflection coefficient for leaky tissues (unitless)")                                # Cao 2013 Table 2 (Model A): 0.779 (CV 5.24%)
    lcl   <- log(0.20808); label("Plasma clearance (L/day)")                                                        # Cao 2013 Table 2 (Model A): CLp = 0.00867 L/h (CV 2.29%) = 0.20808 L/day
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
