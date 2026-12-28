Goddard_1985_mitozolomide_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). One-compartment pharmacokinetic model for the",
    "antitumour imidazotetrazine mitozolomide in male BALB/c mice, with",
    "first-order elimination and an instantaneous (intraperitoneal reference)",
    "input into the central compartment (Goddard 1985). Mice were dosed i.p.",
    "at 0.25, 1, 5, 10 and 20 mg/kg; each dose level was fitted separately as",
    "a simple open one-compartment model (Kel from the log-linear regression",
    "slope, Vd = CL/Kel, CL = Dose/AUC(0-8 h)). The ini() values are the",
    "arithmetic means of the five i.p. dose-escalation fits in Table I,",
    "reflecting the paper's finding of no apparent dose dependency over this",
    "range. The oral and transdermal routes were studied only at 20 mg/kg and",
    "are not separate models; their systemic availability relative to the i.p.",
    "reference (oral F = 0.66 in 10% DMSO/saline and 0.81 in 10% DMSO/arachis",
    "oil; transdermal F = 0.47 in DMSO) is reproduced in the vignette by",
    "scaling the dose. No between-subject variability or residual error was",
    "reported because each dose level was fitted from pooled individual",
    "measurements, so both are encoded as fixed(0).",
    sep = " "
  )
  reference <- paste(
    "Goddard C, Slack JA, Stevens MFG.",
    "Antitumour imidazotetrazines, Part IX. The pharmacokinetics of",
    "mitozolomide in mice. Br J Cancer. 1985;52(1):37-41.",
    "doi:10.1038/bjc.1985.145.",
    "Murine i.p. PK parameters from Table I; bioavailability and study design",
    "from Results and discussion and Materials and methods.",
    sep = " "
  )
  vignette <- "Goddard_1985_mitozolomide_mouse"
  units <- list(time = "h", dosing = "mg/kg", concentration = "mg/L")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. The amount is per kilogram of body weight because the
  # doses are weight-normalised (mg/kg) and the fitted volume is expressed per
  # kilogram (L/kg), so the amount / volume quotient is still mg/L.
  compartmentData <- list(
    central = list(
      analyte = "mitozolomide",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (male BALB/c)",
    n_subjects = NA_integer_,
    n_studies = 1,
    weight_range = "~25 g",
    sex_female_pct = 0,
    disease_state = "healthy (non-tumour-bearing) mice; animal PK study supporting a Phase I trial",
    dose_range = paste(
      "mitozolomide 0.25, 1, 5, 10 and 20 mg/kg intraperitoneally (dose",
      "escalation); 20 mg/kg orally and transdermally (bioavailability study)"
    ),
    regions = "United Kingdom (Aston University, Birmingham)",
    notes = paste(
      "Materials and methods: male BALB/c mice weighing ~25 g, 4-7 mice per",
      "time point, blood sampled by cardiac puncture at 0.25, 0.5, 0.75, 1,",
      "1.5, 2, 3, 4 and 6 h post-dose (additional 5 and 10 min points in the",
      "20 mg/kg bioavailability study). Mitozolomide in plasma by HPLC",
      "(detection limit 10 ng/mL). Vd was evaluated on a mean mouse weight of",
      "25 g (Table I footnote b). No covariates were assessed."
    )
  )

  ini({
    # Structural parameters -- arithmetic means of the five i.p. dose-escalation
    # fits in Table I (0.25, 1, 5, 10 and 20 mg/kg), expressed per kilogram of
    # body weight. The paper reports Vd in litres for a 25 g (0.025 kg) mouse
    # (Table I footnote b) and defines CL = Dose/AUC(0-8 h); both are converted
    # to a weight-normalised basis here so the model is dose- and weight-free.

    lcl <- log(0.722)
    label("Clearance (L/h/kg)")
    # CL = Dose / AUC(0-8 h), per kg (Table I AUC column; "Clearance = Dose/AUC"):
    #   0.25 mg/kg / 0.439 = 0.5695; 1 / 1.201 = 0.8326; 5 / 7.083 = 0.7059;
    #   10 / 11.618 = 0.8607; 20 / 31.174 = 0.6416 L/h/kg
    #   -> mean = (0.5695 + 0.8326 + 0.7059 + 0.8607 + 0.6416) / 5 = 0.722 L/h/kg

    lvc <- log(0.830)
    label("Central volume of distribution (L/kg)")
    # Vd (Table I, L for a 25 g mouse) / 0.025 kg:
    #   0.0176 -> 0.704; 0.0204 -> 0.816; 0.0210 -> 0.840; 0.0274 -> 1.096;
    #   0.0173 -> 0.692 L/kg
    #   -> mean = (0.704 + 0.816 + 0.840 + 1.096 + 0.692) / 5 = 0.830 L/kg
    # Derived kel = cl/vc = 0.870 /h -> t1/2 = 0.693/0.870 = 0.80 h, within the
    # reported range of 0.68-0.88 h (Table I t1/2 column; mean 0.80 h).

    # Residual error was not reported: each dose level was fitted from pooled
    # individual measurements (Figure 1 legend) and the paper gives no error
    # model. Fixed at zero per the standing policy for unreported RUV; see the
    # vignette Errata.
    propSd <- fixed(0)
    label("Proportional residual error; ZERO - not reported in source (fraction)")
  })

  model({
    # 1. Individual parameters. The study used pooled individual measurements,
    #    so no between-subject variability is estimable and no etas are declared.
    cl <- exp(lcl)
    vc <- exp(lvc)

    # 2. Micro-constant.
    kel <- cl / vc

    # 3. ODE system. The i.p. route is the reference against which oral and
    #    transdermal F were defined (F = AUC(route)/AUC(i.p.)); the paper fitted
    #    its disposition as a one-compartment model with instantaneous input and
    #    first-order elimination, so the dose enters `central` directly.
    d/dt(central) <- -kel * central

    # 4. Observation.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
