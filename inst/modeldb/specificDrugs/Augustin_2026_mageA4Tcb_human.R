Augustin_2026_mageA4Tcb_human <- function() {
  description <- "Two-compartment linear PK model for the TCR-like T cell bispecific antibody MAGE-A4-TCB in adult humans: a first-in-human PROJECTION, not a fit to human data. Clearances were scaled allometrically (exponent 0.98, 0.02 kg mouse to 70 kg human) from a hFcRn tg32 transgenic mouse fit; central and peripheral volumes were fixed to generic human antibody values. Deterministic typical-value simulator used to derive the MABEL starting dose (0.175 mg), pharmacologically active dose (1 mg) and anticipated therapeutic dose range (5-18 mg Q3W IV); no IIV and no residual error."
  reference <- "Augustin A, Avignon B, Boetsch C, Breous-Nystrom E, Broders O, Cabon L, Dernick K, Durr E, Eigenmann MJ, Fischer S, Flinn N, Gerard R, Giusti AM, Gjorevski N, Grote HJ, Hausermann F, Hobi N, Husar E, Juglair L, Keiser SP, Keshelava N, Kustermann S, Marban-Doran C, Marrer-Berger E, Quetglas IM, Micallef V, Matheis R, Ortiz Franyuti D, Polonchuk L, Raggi G, Roller A, Ruffiner P, Sadok S, Saylan T, Schaub N, Schubert D, Shetage S, Stokar-Regenscheit N, Walz AC, Weinzierl T, Wolowski V, Zihlmann C. Translational strategy to support the first-in-human study of a TCR-like T cell bispecific with an in vitro-based safety approach. Front Immunol. 2026;17:1736584. doi:10.3389/fimmu.2026.1736584"
  vignette <- "Augustin_2026_mageA4Tcb"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "MAGE-A4-TCB", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "MAGE-A4-TCB", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 0L,
    n_studies = 0L,
    disease_state = "Projected adult patients with MAGE-A4-positive, HLA-A*02:01-positive solid tumours (the first-in-human population of NCT05129280); no human data were fitted.",
    weight_range = "70 kg reference body weight (allometric scaling target).",
    dose_range = "Projected IV doses 0.175 mg (MABEL), 1 mg (PAD) and 5-18 mg Q3W (ATD).",
    notes = "Human PROJECTION. Clearances come from a standard two-compartment linear PK fit (Monolix 2018R1, proportional error) of human FcRn tg32 transgenic mice after a single 5 mg/kg IV dose, scaled to a 70 kg human with exponent 0.98 from a 0.02 kg mouse; volumes were not scaled but fixed to generic antibody values (3.1 L central, 4.1 L peripheral; Table 2 prints 3100 and 4070 mL). The mouse model has no MAGE-A4 cross-reactivity, so target-mediated disposition is absent by construction. In the Phase I study (22 patients) persistent anti-drug antibodies reduced exposure in most patients; no human PK parameters are reported."
  )

  ini({
    # All four values are projections (Table 2, column 'Projected to human'),
    # not estimates, so all are fixed. Table 2 footnote: 'Fixed to generic
    # human values for volumes, scaled according to material and methods for
    # clearances.'
    lcl <- fixed(log(0.420))
    label("Clearance (L/day)") # Table 2 'CL (mL/day)' projected to human = 420
    lvc <- fixed(log(3.100))
    label("Central volume of distribution (L)") # Table 2 'Vc (mL)' projected to human = 3100; Methods: 3.1 L generic
    lq <- fixed(log(1.510))
    label("Intercompartmental clearance (L/day)") # Table 2 'CLd (mL/day)' projected to human = 1510
    lvp <- fixed(log(4.070))
    label("Peripheral volume of distribution (L)") # Table 2 'Vp (mL)' projected to human = 4070; Methods: 4.1 L generic
  })
  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
  })
}
