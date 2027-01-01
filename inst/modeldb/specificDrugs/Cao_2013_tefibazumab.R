Cao_2013_tefibazumab <- function() {
  description <- "Second-generation minimal physiologically-based PK (mPBPK) model for tefibazumab in adults (Cao 2013 Model A; clearance from plasma)"
  reference <- "Cao Y, Balthasar JP, Jusko WJ. Second-generation minimal physiologically-based pharmacokinetic model for monoclonal antibodies. J Pharmacokinet Pharmacodyn. 2013 Oct;40(5):597-607. doi:10.1007/s10928-013-9332-2. Tefibazumab plasma data digitized from Hetherington S et al. Antimicrob Agents Chemother. 2006;50(10):3499-3500 (PMID 17005843)."
  vignette <- "Cao_2013_tefibazumab"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")
  dosing <- "plasma"

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  compartmentData <- list(
    plasma = list(analyte = "tefibazumab", units = "mg", specimen = "plasma", verified = FALSE),
    tight = list(analyte = "tefibazumab", units = "mg", specimen = "tissue", verified = FALSE),
    leaky = list(analyte = "tefibazumab", units = "mg", specimen = "tissue", verified = FALSE),
    lymph = list(analyte = "tefibazumab", units = "mg", specimen = "lymph", verified = FALSE)
  )

  covariateData <- list()

  population <- list(
    n_subjects = NA_integer_,
    n_studies = 1,
    age_range = "adults (per Hetherington 2006 source study)",
    weight_range = "70 kg reference body weight (Cao 2013 Table 2 footnote)",
    sex_female_pct = NA_real_,
    race_ethnicity = NA,
    disease_state = "End-stage renal disease requiring hemodialysis (tefibazumab humanized IgG1 anti-clumping factor A from Staphylococcus aureus).",
    dose_range = "10, 20 mg/kg IV (Cao 2013 Figure 5 tefibazumab panel)",
    regions = NA,
    notes = "Cao 2013 Table 2, Model A. Parameters fit by Cao et al. to plasma concentration profiles digitized from Hetherington S et al. Antimicrob Agents Chemother 2006;50:3499-3500 (PMID 17005843). Cao 2013 notes that Model A is preferred for tefibazumab on the basis of the latent constraint sigma_tight > sigma_leaky, even though Model B has a slightly lower objective function value."
  )

  ini({
    reflection_vascular_tight <- 0.902; label("Vascular reflection coefficient for tight tissues (unitless)")  # Cao 2013 Table 2 (Model A): 0.902 (CV 7.37%)
    reflection_vascular_leaky <- 0.815; label("Vascular reflection coefficient for leaky tissues (unitless)")  # Cao 2013 Table 2 (Model A): 0.815 (CV 7.56%)
    lcl   <- log(0.22392); label("Plasma clearance (L/day)")                          # Cao 2013 Table 2 (Model A): CLp = 0.00933 L/h (CV 4.19%) = 0.22392 L/day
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
