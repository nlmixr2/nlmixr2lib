Linninger_2023_aso_monkey <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). QSP / distributed mechanistic PK",
    "(DMPK) model of an intrathecally (IT) infused 2'-MOE",
    "phosphorothioate gapmer antisense oligonucleotide (ASO) (Linninger",
    "2023). Spinal CSF is a 1-D advection-dispersion channel (sacral end",
    "closed, cervical end open to cranial CSF) and the spinal cord a rod of",
    "the same length, each discretised by finite volumes into 100",
    "equal cells along the neuraxis (`brain_csf_sas_spinal_slab<n>`,",
    "`spinal_cord_slab<n>`, numbered sacral to cervical). The infusion",
    "drives a rostral bulk flow from a lumbar injection site spread over a",
    "raised-cosine point-spread function. These couple to lumped cranial",
    "CSF, brain (split into pons, hippocampus, cerebellum and cortex by",
    "volumetric partition coefficients), blood and peripheral compartments",
    "through mass-transfer fluxes U * A * (C_from - beta * C_to). Dose the",
    "ASO amount (mg, with its infusion rate) into `depot` and the infusate",
    "fluid volume (mL, same duration) into `infusate_volume`; a drug-free",
    "flush is a volume-only dose. Deterministic: no IIV or residual error.",
    "Time in minutes."
  )
  reference <- paste(
    "Linninger AA, Barua D, Hang Y, Iadevaia S, Vakilynejad M. A",
    "mechanistic pharmacokinetic model for intrathecal",
    "administration of antisense oligonucleotides. Front Physiol.",
    "2023;14:1130925. doi:10.3389/fphys.2023.1130925"
  )
  vignette <- "Linninger_2023_aso_monkey"
  units <- list(time = "min", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot", "infusate_volume")

  paper_specific_parameters <- c(
    "stickiness_csf_spinal_spinal_cord",
    "stickiness_csf_spinal_blood",
    "stickiness_spinal_cord_blood",
    "stickiness_csf_cranial_brain",
    "stickiness_brain_blood",
    "stickiness_blood_peripheral",
    "dispersion_csf",
    "hw_psf",
    "length_spinal_cord",
    "f_brain_amount_cerebellum",
    "f_brain_amount_hippocampus",
    "f_brain_amount_pons",
    "mass_transfer_csf_spinal_spinal_cord",
    "mass_transfer_csf_spinal_csf_cranial",
    "mass_transfer_csf_spinal_blood",
    "mass_transfer_spinal_cord_blood",
    "mass_transfer_csf_cranial_brain",
    "mass_transfer_brain_blood",
    "mass_transfer_blood_peripheral",
    "x_inj",
    "lk_depot_csf"
  )

  compartmentData <- list(
    brain_csf_sas_spinal_slab1 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab2 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab3 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab4 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab5 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab6 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab7 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab8 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab9 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab10 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab11 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab12 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab13 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab14 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab15 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab16 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab17 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab18 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab19 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab20 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab21 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab22 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab23 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab24 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab25 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab26 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab27 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab28 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab29 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab30 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab31 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab32 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab33 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab34 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab35 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab36 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab37 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab38 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab39 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab40 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab41 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab42 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab43 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab44 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab45 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab46 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab47 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab48 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab49 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab50 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab51 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab52 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab53 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab54 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab55 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab56 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab57 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab58 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab59 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab60 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab61 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab62 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab63 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab64 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab65 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab66 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab67 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab68 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab69 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab70 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab71 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab72 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab73 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab74 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab75 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab76 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab77 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab78 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab79 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab80 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab81 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab82 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab83 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab84 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab85 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab86 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab87 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab88 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab89 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab90 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab91 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab92 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab93 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab94 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab95 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab96 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab97 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab98 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab99 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal_slab100 = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    spinal_cord_slab1 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab2 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab3 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab4 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab5 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab6 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab7 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab8 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab9 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab10 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab11 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab12 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab13 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab14 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab15 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab16 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab17 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab18 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab19 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab20 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab21 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab22 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab23 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab24 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab25 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab26 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab27 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab28 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab29 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab30 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab31 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab32 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab33 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab34 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab35 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab36 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab37 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab38 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab39 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab40 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab41 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab42 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab43 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab44 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab45 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab46 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab47 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab48 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab49 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab50 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab51 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab52 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab53 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab54 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab55 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab56 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab57 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab58 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab59 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab60 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab61 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab62 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab63 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab64 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab65 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab66 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab67 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab68 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab69 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab70 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab71 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab72 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab73 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab74 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab75 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab76 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab77 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab78 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab79 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab80 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab81 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab82 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab83 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab84 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab85 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab86 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab87 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab88 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab89 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab90 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab91 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab92 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab93 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab94 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab95 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab96 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab97 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab98 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab99 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    spinal_cord_slab100 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    depot = list(analyte = "ASO", units = "mg", specimen = "administration site", verified = TRUE),
    infusate_volume = list(
      analyte = "infusate volume",
      units = "mL",
      specimen = "administration site",
      verified = TRUE
    ),
    brain_csf = list(analyte = "ASO", units = "mg", specimen = "CSF", verified = TRUE),
    brain = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE),
    central = list(analyte = "ASO", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ASO", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "cynomolgus monkey",
    n_subjects = NA,
    disease_state = "healthy (nonclinical biodistribution study)",
    dose_range = paste(
      "12 mg IT bolus in 1 mL over 1 min, single dose or three doses",
      "2 weeks apart (calibration data); 1-5 mL over 0.1-100 min in the",
      "infusion-design simulations"
    ),
    notes = paste(
      "Calibration data were digitised by the authors from Monine et al.",
      "2021 (J Pharmacokinet Pharmacodyn) for the class of 2'-MOE / PS",
      "gapmer ASOs in cynomolgus monkeys: plasma and lumbar CSF, spinal",
      "tissue (lumbar, thoracic, cervical) and four brain regions. The",
      "number of animals is not reported. Physiology is that of a typical",
      "adult monkey (Table S1)."
    )
  )

  paper_specific_compartments <- c("infusate_volume")

  ini({
    # Anatomy (Supplementary Table S1; literature-derived, not calibrated)
    lv_csf_spinal <- fixed(log(8)); label("Spinal CSF volume, V1 (mL)") # Table S1 V1 = 8 cm3
    lv_spinal_cord <- fixed(log(8)); label("Spinal tissue volume, V2 (mL)") # Table S1 V2 = 8 cm3
    lv_brain_csf <- fixed(log(3)); label("Cranial CSF volume, V3 (mL)") # Table S1 V3 = 3 cm3
    lv_brain <- fixed(log(65)); label("Cranial tissue (brain) volume, V4 (mL)") # Table S1 V4 = 65 cm3
    lvc <- fixed(log(180)); label("Blood (systemic circulation) volume, V5 (mL)") # Table S1 V5 = 180 cm3
    lvp <- log(73); label("Peripheral compartment volume, V6 (mL)") # Table S1 V6 = 73 cm3 (This work)
    lv_brain_pons <- fixed(log(1.5)); label("Pons volume, Vpons (mL)") # Table S1 Vpons = 1.5 cm3
    lv_brain_hippocampus <- fixed(log(1.5)); label("Hippocampus volume, Vhipp (mL)") # Table S1 Vhipp = 1.5 cm3
    lv_brain_cerebellum <- fixed(log(8)); label("Cerebellum volume, Vcerb (mL)") # Table S1 Vcerb = 8 cm3
    length_spinal_cord <- fixed(20); label("Length of the spinal CSF channel and spinal-cord rod (cm)") # Table S1 L = 20 cm

    # First-order clearance rate constants (Table S1, calibrated)
    kel_brain_csf_sas_spinal <- 1e-9; label("First-order clearance in spinal CSF, k1 (1/min)") # Table S1 k1 = 10-9 min-1
    kel_spinal_cord <- 8e-6; label("First-order clearance in spinal tissue, k2 (1/min)") # Table S1 k2 = 8x10-6 min-1
    kel_brain_csf <- 1e-9; label("First-order clearance in cranial CSF, k3 (1/min)") # Table S1 k3 = 10-9 min-1
    kel_brain <- 1.3e-5; label("First-order clearance in cranial tissue, k4 (1/min)") # Table S1 k4 = 1.3x10-5 min-1
    kel_central <- 1.5e-2; label("First-order clearance in blood, k5 (1/min)") # Table S1 k5 = 1.5x10-2 min-1
    kel_peripheral1 <- 1e-9; label("First-order clearance in peripheral tissue, k6 (1/min)") # Table S1 k6 = 10-9 min-1

    # Mass-transfer coefficients (Table S1, calibrated). A34 = A45 = A56 = 1 cm2
    # (Table S1 footnote g: area lumped into U).
    mass_transfer_csf_spinal_spinal_cord <- 1e-5; label("Mass-transfer coefficient spinal CSF to spinal tissue, U12 (cm/min)") # Table S1 U12 = 10-5 cm/min
    mass_transfer_csf_spinal_csf_cranial <- 1; label("Mass-transfer coefficient spinal CSF to cranial CSF, U13 (cm/min)") # Table S1 U13 = 1 cm/min
    mass_transfer_csf_spinal_blood <- 8e-4; label("Mass-transfer coefficient spinal CSF to blood, U15 (cm/min)") # Table S1 U15 = 8x10-4 cm/min
    mass_transfer_spinal_cord_blood <- 1e-9; label("Mass-transfer coefficient spinal tissue to blood, U25 (cm/min)") # Table S1 U25 = 10-9 cm/min
    mass_transfer_csf_cranial_brain <- 0.01; label("Mass-transfer coefficient cranial CSF to brain, U34 (cm/min)") # Table S1 U34 = 0.01 cm/min
    mass_transfer_brain_blood <- 1e-5; label("Mass-transfer coefficient brain to blood, U45 (cm/min)") # Table S1 U45 = 10-5 cm/min
    mass_transfer_blood_peripheral <- 0.5; label("Mass-transfer coefficient blood to peripheral, U56 (cm/min)") # Table S1 U56 = 0.5 cm/min

    # Stickiness (trapping) constants (Table S1, calibrated; 0 <= beta <= 1)
    stickiness_csf_spinal_spinal_cord <- 0.004; label("Stickiness constant spinal CSF / spinal tissue, beta12 (unitless)") # Table S1 beta12 = 0.004
    stickiness_spinal_cord_blood <- 1e-9; label("Stickiness constant spinal tissue / blood, beta25 (unitless)") # Table S1 beta25 = 10-9
    stickiness_brain_blood <- 1; label("Stickiness constant brain / blood, beta45 (unitless)") # Table S1 beta45 = 1
    stickiness_blood_peripheral <- 2e-3; label("Stickiness constant blood / peripheral, beta56 (unitless)") # Table S1 beta56 = 2x10-3
    stickiness_csf_spinal_blood <- fixed(1); label("Stickiness constant spinal CSF / blood, beta15 (unitless)") # not in Table S1; maintainers' value, see vignette (Fig 2B CSF plateau)
    stickiness_csf_cranial_brain <- fixed(0); label("Stickiness constant cranial CSF / brain, beta34 (unitless)") # not in Table S1; maintainers' value, see vignette (Figs 4 and 6B)

    # Brain sub-region partition coefficients (Table S1, calibrated);
    # phi_cort = 1 - (phi_pons + phi_hipp + phi_cerb) is derived in model()
    f_brain_amount_pons <- 0.008; label("Brain partition coefficient for pons (fraction)") # Table S1 phi_pons = 0.008
    f_brain_amount_hippocampus <- 0.01; label("Brain partition coefficient for hippocampus (fraction)") # Table S1 phi_hipp = 0.01
    f_brain_amount_cerebellum <- 0.123; label("Brain partition coefficient for cerebellum (fraction)") # Table S1 phi_cerb = 0.123

    # Transport in spinal CSF
    dispersion_csf <- 0.1; label("Effective ASO dispersion coefficient in spinal CSF (cm^2/min)") # Table S1 D = 0.1 cm2/min; Results 'D ~ 0.1 cm2/min'

    # Injection: position and point-spread function (not reported numerically)
    x_inj <- fixed(5); label("Injection-site position from the sacral end (cm)") # maintainers' value: 'lumbar region' (Results); peak of Fig 6A
    hw_psf <- fixed(1); label("Half-width of the raised-cosine injection point-spread function (cm)") # maintainers' value: '2 cm' region (Table S1, f(t,x))
    lk_depot_csf <- fixed(log(100)); label("Pass-through rate from the dosing depots into spinal CSF (1/min)") # numerical device, not a model parameter; see vignette
  })

  model({
    # Geometry (Table S1): cross-section A = V1 / L, lateral areas of the
    # cylinders 2 * sqrt(pi * L * V), A13 = A; N = 100 cells of width dx
    v_csf_spinal <- exp(lv_csf_spinal)
    v_spinal_cord <- exp(lv_spinal_cord)
    v_brain_csf <- exp(lv_brain_csf)
    v_brain <- exp(lv_brain)
    vc <- exp(lvc)
    vp <- exp(lvp)
    v_brain_pons <- exp(lv_brain_pons)
    v_brain_hippocampus <- exp(lv_brain_hippocampus)
    v_brain_cerebellum <- exp(lv_brain_cerebellum)
    v_brain_cortex <- v_brain - v_brain_pons - v_brain_hippocampus - v_brain_cerebellum
    phi_cort <- 1 - (f_brain_amount_pons + f_brain_amount_hippocampus + f_brain_amount_cerebellum)
    k_depot_csf <- exp(lk_depot_csf)

    ncell <- 100
    dx <- length_spinal_cord / ncell
    area_csf <- v_csf_spinal / length_spinal_cord
    a12 <- 2 * sqrt(pi * length_spinal_cord * v_spinal_cord)
    a15 <- 2 * sqrt(pi * length_spinal_cord * v_csf_spinal)
    a25 <- 2 * sqrt(pi * length_spinal_cord * v_spinal_cord)
    a13 <- area_csf
    vcell_csf <- v_csf_spinal / ncell
    vcell_sc <- v_spinal_cord / ncell
    # Per-cell exchange conductances (mL/min): each cell owns 1/N of the area
    g12 <- mass_transfer_csf_spinal_spinal_cord * a12 / ncell
    g15 <- mass_transfer_csf_spinal_blood * a15 / ncell
    g25 <- mass_transfer_spinal_cord_blood * a25 / ncell
    gdisp <- dispersion_csf * area_csf / dx

    # Lumped-compartment concentrations (mg/mL)
    cbrain_csf <- brain_csf / v_brain_csf
    cbrain <- brain / v_brain
    cblood <- central / vc
    cperiph <- peripheral1 / vp

    # Infusion: drug and fluid leave their depots together at rate ka. The
    # fluid flow Q (mL/min) enters the spinal CSF through the point-spread
    # function w(x); the bulk flow across the rostral face of cell i is
    # Q * cw_i / wsum, with cw_i the cumulative weight (Eq. 2).
    qinf <- k_depot_csf * infusate_volume
    rdrug <- k_depot_csf * depot
    w1 <- (abs((1 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((1 - 0.5) * dx - x_inj) / hw_psf))
    w2 <- (abs((2 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((2 - 0.5) * dx - x_inj) / hw_psf))
    w3 <- (abs((3 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((3 - 0.5) * dx - x_inj) / hw_psf))
    w4 <- (abs((4 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((4 - 0.5) * dx - x_inj) / hw_psf))
    w5 <- (abs((5 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((5 - 0.5) * dx - x_inj) / hw_psf))
    w6 <- (abs((6 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((6 - 0.5) * dx - x_inj) / hw_psf))
    w7 <- (abs((7 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((7 - 0.5) * dx - x_inj) / hw_psf))
    w8 <- (abs((8 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((8 - 0.5) * dx - x_inj) / hw_psf))
    w9 <- (abs((9 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((9 - 0.5) * dx - x_inj) / hw_psf))
    w10 <- (abs((10 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((10 - 0.5) * dx - x_inj) / hw_psf))
    w11 <- (abs((11 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((11 - 0.5) * dx - x_inj) / hw_psf))
    w12 <- (abs((12 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((12 - 0.5) * dx - x_inj) / hw_psf))
    w13 <- (abs((13 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((13 - 0.5) * dx - x_inj) / hw_psf))
    w14 <- (abs((14 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((14 - 0.5) * dx - x_inj) / hw_psf))
    w15 <- (abs((15 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((15 - 0.5) * dx - x_inj) / hw_psf))
    w16 <- (abs((16 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((16 - 0.5) * dx - x_inj) / hw_psf))
    w17 <- (abs((17 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((17 - 0.5) * dx - x_inj) / hw_psf))
    w18 <- (abs((18 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((18 - 0.5) * dx - x_inj) / hw_psf))
    w19 <- (abs((19 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((19 - 0.5) * dx - x_inj) / hw_psf))
    w20 <- (abs((20 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((20 - 0.5) * dx - x_inj) / hw_psf))
    w21 <- (abs((21 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((21 - 0.5) * dx - x_inj) / hw_psf))
    w22 <- (abs((22 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((22 - 0.5) * dx - x_inj) / hw_psf))
    w23 <- (abs((23 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((23 - 0.5) * dx - x_inj) / hw_psf))
    w24 <- (abs((24 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((24 - 0.5) * dx - x_inj) / hw_psf))
    w25 <- (abs((25 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((25 - 0.5) * dx - x_inj) / hw_psf))
    w26 <- (abs((26 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((26 - 0.5) * dx - x_inj) / hw_psf))
    w27 <- (abs((27 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((27 - 0.5) * dx - x_inj) / hw_psf))
    w28 <- (abs((28 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((28 - 0.5) * dx - x_inj) / hw_psf))
    w29 <- (abs((29 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((29 - 0.5) * dx - x_inj) / hw_psf))
    w30 <- (abs((30 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((30 - 0.5) * dx - x_inj) / hw_psf))
    w31 <- (abs((31 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((31 - 0.5) * dx - x_inj) / hw_psf))
    w32 <- (abs((32 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((32 - 0.5) * dx - x_inj) / hw_psf))
    w33 <- (abs((33 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((33 - 0.5) * dx - x_inj) / hw_psf))
    w34 <- (abs((34 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((34 - 0.5) * dx - x_inj) / hw_psf))
    w35 <- (abs((35 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((35 - 0.5) * dx - x_inj) / hw_psf))
    w36 <- (abs((36 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((36 - 0.5) * dx - x_inj) / hw_psf))
    w37 <- (abs((37 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((37 - 0.5) * dx - x_inj) / hw_psf))
    w38 <- (abs((38 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((38 - 0.5) * dx - x_inj) / hw_psf))
    w39 <- (abs((39 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((39 - 0.5) * dx - x_inj) / hw_psf))
    w40 <- (abs((40 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((40 - 0.5) * dx - x_inj) / hw_psf))
    w41 <- (abs((41 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((41 - 0.5) * dx - x_inj) / hw_psf))
    w42 <- (abs((42 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((42 - 0.5) * dx - x_inj) / hw_psf))
    w43 <- (abs((43 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((43 - 0.5) * dx - x_inj) / hw_psf))
    w44 <- (abs((44 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((44 - 0.5) * dx - x_inj) / hw_psf))
    w45 <- (abs((45 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((45 - 0.5) * dx - x_inj) / hw_psf))
    w46 <- (abs((46 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((46 - 0.5) * dx - x_inj) / hw_psf))
    w47 <- (abs((47 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((47 - 0.5) * dx - x_inj) / hw_psf))
    w48 <- (abs((48 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((48 - 0.5) * dx - x_inj) / hw_psf))
    w49 <- (abs((49 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((49 - 0.5) * dx - x_inj) / hw_psf))
    w50 <- (abs((50 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((50 - 0.5) * dx - x_inj) / hw_psf))
    w51 <- (abs((51 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((51 - 0.5) * dx - x_inj) / hw_psf))
    w52 <- (abs((52 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((52 - 0.5) * dx - x_inj) / hw_psf))
    w53 <- (abs((53 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((53 - 0.5) * dx - x_inj) / hw_psf))
    w54 <- (abs((54 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((54 - 0.5) * dx - x_inj) / hw_psf))
    w55 <- (abs((55 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((55 - 0.5) * dx - x_inj) / hw_psf))
    w56 <- (abs((56 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((56 - 0.5) * dx - x_inj) / hw_psf))
    w57 <- (abs((57 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((57 - 0.5) * dx - x_inj) / hw_psf))
    w58 <- (abs((58 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((58 - 0.5) * dx - x_inj) / hw_psf))
    w59 <- (abs((59 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((59 - 0.5) * dx - x_inj) / hw_psf))
    w60 <- (abs((60 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((60 - 0.5) * dx - x_inj) / hw_psf))
    w61 <- (abs((61 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((61 - 0.5) * dx - x_inj) / hw_psf))
    w62 <- (abs((62 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((62 - 0.5) * dx - x_inj) / hw_psf))
    w63 <- (abs((63 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((63 - 0.5) * dx - x_inj) / hw_psf))
    w64 <- (abs((64 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((64 - 0.5) * dx - x_inj) / hw_psf))
    w65 <- (abs((65 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((65 - 0.5) * dx - x_inj) / hw_psf))
    w66 <- (abs((66 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((66 - 0.5) * dx - x_inj) / hw_psf))
    w67 <- (abs((67 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((67 - 0.5) * dx - x_inj) / hw_psf))
    w68 <- (abs((68 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((68 - 0.5) * dx - x_inj) / hw_psf))
    w69 <- (abs((69 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((69 - 0.5) * dx - x_inj) / hw_psf))
    w70 <- (abs((70 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((70 - 0.5) * dx - x_inj) / hw_psf))
    w71 <- (abs((71 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((71 - 0.5) * dx - x_inj) / hw_psf))
    w72 <- (abs((72 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((72 - 0.5) * dx - x_inj) / hw_psf))
    w73 <- (abs((73 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((73 - 0.5) * dx - x_inj) / hw_psf))
    w74 <- (abs((74 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((74 - 0.5) * dx - x_inj) / hw_psf))
    w75 <- (abs((75 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((75 - 0.5) * dx - x_inj) / hw_psf))
    w76 <- (abs((76 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((76 - 0.5) * dx - x_inj) / hw_psf))
    w77 <- (abs((77 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((77 - 0.5) * dx - x_inj) / hw_psf))
    w78 <- (abs((78 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((78 - 0.5) * dx - x_inj) / hw_psf))
    w79 <- (abs((79 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((79 - 0.5) * dx - x_inj) / hw_psf))
    w80 <- (abs((80 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((80 - 0.5) * dx - x_inj) / hw_psf))
    w81 <- (abs((81 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((81 - 0.5) * dx - x_inj) / hw_psf))
    w82 <- (abs((82 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((82 - 0.5) * dx - x_inj) / hw_psf))
    w83 <- (abs((83 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((83 - 0.5) * dx - x_inj) / hw_psf))
    w84 <- (abs((84 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((84 - 0.5) * dx - x_inj) / hw_psf))
    w85 <- (abs((85 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((85 - 0.5) * dx - x_inj) / hw_psf))
    w86 <- (abs((86 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((86 - 0.5) * dx - x_inj) / hw_psf))
    w87 <- (abs((87 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((87 - 0.5) * dx - x_inj) / hw_psf))
    w88 <- (abs((88 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((88 - 0.5) * dx - x_inj) / hw_psf))
    w89 <- (abs((89 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((89 - 0.5) * dx - x_inj) / hw_psf))
    w90 <- (abs((90 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((90 - 0.5) * dx - x_inj) / hw_psf))
    w91 <- (abs((91 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((91 - 0.5) * dx - x_inj) / hw_psf))
    w92 <- (abs((92 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((92 - 0.5) * dx - x_inj) / hw_psf))
    w93 <- (abs((93 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((93 - 0.5) * dx - x_inj) / hw_psf))
    w94 <- (abs((94 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((94 - 0.5) * dx - x_inj) / hw_psf))
    w95 <- (abs((95 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((95 - 0.5) * dx - x_inj) / hw_psf))
    w96 <- (abs((96 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((96 - 0.5) * dx - x_inj) / hw_psf))
    w97 <- (abs((97 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((97 - 0.5) * dx - x_inj) / hw_psf))
    w98 <- (abs((98 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((98 - 0.5) * dx - x_inj) / hw_psf))
    w99 <- (abs((99 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((99 - 0.5) * dx - x_inj) / hw_psf))
    w100 <- (abs((100 - 0.5) * dx - x_inj) < hw_psf) * 0.5 * (1 + cos(pi * ((100 - 0.5) * dx - x_inj) / hw_psf))
    cw1 <- w1
    cw2 <- cw1 + w2
    cw3 <- cw2 + w3
    cw4 <- cw3 + w4
    cw5 <- cw4 + w5
    cw6 <- cw5 + w6
    cw7 <- cw6 + w7
    cw8 <- cw7 + w8
    cw9 <- cw8 + w9
    cw10 <- cw9 + w10
    cw11 <- cw10 + w11
    cw12 <- cw11 + w12
    cw13 <- cw12 + w13
    cw14 <- cw13 + w14
    cw15 <- cw14 + w15
    cw16 <- cw15 + w16
    cw17 <- cw16 + w17
    cw18 <- cw17 + w18
    cw19 <- cw18 + w19
    cw20 <- cw19 + w20
    cw21 <- cw20 + w21
    cw22 <- cw21 + w22
    cw23 <- cw22 + w23
    cw24 <- cw23 + w24
    cw25 <- cw24 + w25
    cw26 <- cw25 + w26
    cw27 <- cw26 + w27
    cw28 <- cw27 + w28
    cw29 <- cw28 + w29
    cw30 <- cw29 + w30
    cw31 <- cw30 + w31
    cw32 <- cw31 + w32
    cw33 <- cw32 + w33
    cw34 <- cw33 + w34
    cw35 <- cw34 + w35
    cw36 <- cw35 + w36
    cw37 <- cw36 + w37
    cw38 <- cw37 + w38
    cw39 <- cw38 + w39
    cw40 <- cw39 + w40
    cw41 <- cw40 + w41
    cw42 <- cw41 + w42
    cw43 <- cw42 + w43
    cw44 <- cw43 + w44
    cw45 <- cw44 + w45
    cw46 <- cw45 + w46
    cw47 <- cw46 + w47
    cw48 <- cw47 + w48
    cw49 <- cw48 + w49
    cw50 <- cw49 + w50
    cw51 <- cw50 + w51
    cw52 <- cw51 + w52
    cw53 <- cw52 + w53
    cw54 <- cw53 + w54
    cw55 <- cw54 + w55
    cw56 <- cw55 + w56
    cw57 <- cw56 + w57
    cw58 <- cw57 + w58
    cw59 <- cw58 + w59
    cw60 <- cw59 + w60
    cw61 <- cw60 + w61
    cw62 <- cw61 + w62
    cw63 <- cw62 + w63
    cw64 <- cw63 + w64
    cw65 <- cw64 + w65
    cw66 <- cw65 + w66
    cw67 <- cw66 + w67
    cw68 <- cw67 + w68
    cw69 <- cw68 + w69
    cw70 <- cw69 + w70
    cw71 <- cw70 + w71
    cw72 <- cw71 + w72
    cw73 <- cw72 + w73
    cw74 <- cw73 + w74
    cw75 <- cw74 + w75
    cw76 <- cw75 + w76
    cw77 <- cw76 + w77
    cw78 <- cw77 + w78
    cw79 <- cw78 + w79
    cw80 <- cw79 + w80
    cw81 <- cw80 + w81
    cw82 <- cw81 + w82
    cw83 <- cw82 + w83
    cw84 <- cw83 + w84
    cw85 <- cw84 + w85
    cw86 <- cw85 + w86
    cw87 <- cw86 + w87
    cw88 <- cw87 + w88
    cw89 <- cw88 + w89
    cw90 <- cw89 + w90
    cw91 <- cw90 + w91
    cw92 <- cw91 + w92
    cw93 <- cw92 + w93
    cw94 <- cw93 + w94
    cw95 <- cw94 + w95
    cw96 <- cw95 + w96
    cw97 <- cw96 + w97
    cw98 <- cw97 + w98
    cw99 <- cw98 + w99
    cw100 <- cw99 + w100
    wsum <- cw100
    qn <- qinf / wsum
    rn <- rdrug / wsum

    # Cell concentrations (mg/mL)
    c_csf1 <- brain_csf_sas_spinal_slab1 / vcell_csf
    c_csf2 <- brain_csf_sas_spinal_slab2 / vcell_csf
    c_csf3 <- brain_csf_sas_spinal_slab3 / vcell_csf
    c_csf4 <- brain_csf_sas_spinal_slab4 / vcell_csf
    c_csf5 <- brain_csf_sas_spinal_slab5 / vcell_csf
    c_csf6 <- brain_csf_sas_spinal_slab6 / vcell_csf
    c_csf7 <- brain_csf_sas_spinal_slab7 / vcell_csf
    c_csf8 <- brain_csf_sas_spinal_slab8 / vcell_csf
    c_csf9 <- brain_csf_sas_spinal_slab9 / vcell_csf
    c_csf10 <- brain_csf_sas_spinal_slab10 / vcell_csf
    c_csf11 <- brain_csf_sas_spinal_slab11 / vcell_csf
    c_csf12 <- brain_csf_sas_spinal_slab12 / vcell_csf
    c_csf13 <- brain_csf_sas_spinal_slab13 / vcell_csf
    c_csf14 <- brain_csf_sas_spinal_slab14 / vcell_csf
    c_csf15 <- brain_csf_sas_spinal_slab15 / vcell_csf
    c_csf16 <- brain_csf_sas_spinal_slab16 / vcell_csf
    c_csf17 <- brain_csf_sas_spinal_slab17 / vcell_csf
    c_csf18 <- brain_csf_sas_spinal_slab18 / vcell_csf
    c_csf19 <- brain_csf_sas_spinal_slab19 / vcell_csf
    c_csf20 <- brain_csf_sas_spinal_slab20 / vcell_csf
    c_csf21 <- brain_csf_sas_spinal_slab21 / vcell_csf
    c_csf22 <- brain_csf_sas_spinal_slab22 / vcell_csf
    c_csf23 <- brain_csf_sas_spinal_slab23 / vcell_csf
    c_csf24 <- brain_csf_sas_spinal_slab24 / vcell_csf
    c_csf25 <- brain_csf_sas_spinal_slab25 / vcell_csf
    c_csf26 <- brain_csf_sas_spinal_slab26 / vcell_csf
    c_csf27 <- brain_csf_sas_spinal_slab27 / vcell_csf
    c_csf28 <- brain_csf_sas_spinal_slab28 / vcell_csf
    c_csf29 <- brain_csf_sas_spinal_slab29 / vcell_csf
    c_csf30 <- brain_csf_sas_spinal_slab30 / vcell_csf
    c_csf31 <- brain_csf_sas_spinal_slab31 / vcell_csf
    c_csf32 <- brain_csf_sas_spinal_slab32 / vcell_csf
    c_csf33 <- brain_csf_sas_spinal_slab33 / vcell_csf
    c_csf34 <- brain_csf_sas_spinal_slab34 / vcell_csf
    c_csf35 <- brain_csf_sas_spinal_slab35 / vcell_csf
    c_csf36 <- brain_csf_sas_spinal_slab36 / vcell_csf
    c_csf37 <- brain_csf_sas_spinal_slab37 / vcell_csf
    c_csf38 <- brain_csf_sas_spinal_slab38 / vcell_csf
    c_csf39 <- brain_csf_sas_spinal_slab39 / vcell_csf
    c_csf40 <- brain_csf_sas_spinal_slab40 / vcell_csf
    c_csf41 <- brain_csf_sas_spinal_slab41 / vcell_csf
    c_csf42 <- brain_csf_sas_spinal_slab42 / vcell_csf
    c_csf43 <- brain_csf_sas_spinal_slab43 / vcell_csf
    c_csf44 <- brain_csf_sas_spinal_slab44 / vcell_csf
    c_csf45 <- brain_csf_sas_spinal_slab45 / vcell_csf
    c_csf46 <- brain_csf_sas_spinal_slab46 / vcell_csf
    c_csf47 <- brain_csf_sas_spinal_slab47 / vcell_csf
    c_csf48 <- brain_csf_sas_spinal_slab48 / vcell_csf
    c_csf49 <- brain_csf_sas_spinal_slab49 / vcell_csf
    c_csf50 <- brain_csf_sas_spinal_slab50 / vcell_csf
    c_csf51 <- brain_csf_sas_spinal_slab51 / vcell_csf
    c_csf52 <- brain_csf_sas_spinal_slab52 / vcell_csf
    c_csf53 <- brain_csf_sas_spinal_slab53 / vcell_csf
    c_csf54 <- brain_csf_sas_spinal_slab54 / vcell_csf
    c_csf55 <- brain_csf_sas_spinal_slab55 / vcell_csf
    c_csf56 <- brain_csf_sas_spinal_slab56 / vcell_csf
    c_csf57 <- brain_csf_sas_spinal_slab57 / vcell_csf
    c_csf58 <- brain_csf_sas_spinal_slab58 / vcell_csf
    c_csf59 <- brain_csf_sas_spinal_slab59 / vcell_csf
    c_csf60 <- brain_csf_sas_spinal_slab60 / vcell_csf
    c_csf61 <- brain_csf_sas_spinal_slab61 / vcell_csf
    c_csf62 <- brain_csf_sas_spinal_slab62 / vcell_csf
    c_csf63 <- brain_csf_sas_spinal_slab63 / vcell_csf
    c_csf64 <- brain_csf_sas_spinal_slab64 / vcell_csf
    c_csf65 <- brain_csf_sas_spinal_slab65 / vcell_csf
    c_csf66 <- brain_csf_sas_spinal_slab66 / vcell_csf
    c_csf67 <- brain_csf_sas_spinal_slab67 / vcell_csf
    c_csf68 <- brain_csf_sas_spinal_slab68 / vcell_csf
    c_csf69 <- brain_csf_sas_spinal_slab69 / vcell_csf
    c_csf70 <- brain_csf_sas_spinal_slab70 / vcell_csf
    c_csf71 <- brain_csf_sas_spinal_slab71 / vcell_csf
    c_csf72 <- brain_csf_sas_spinal_slab72 / vcell_csf
    c_csf73 <- brain_csf_sas_spinal_slab73 / vcell_csf
    c_csf74 <- brain_csf_sas_spinal_slab74 / vcell_csf
    c_csf75 <- brain_csf_sas_spinal_slab75 / vcell_csf
    c_csf76 <- brain_csf_sas_spinal_slab76 / vcell_csf
    c_csf77 <- brain_csf_sas_spinal_slab77 / vcell_csf
    c_csf78 <- brain_csf_sas_spinal_slab78 / vcell_csf
    c_csf79 <- brain_csf_sas_spinal_slab79 / vcell_csf
    c_csf80 <- brain_csf_sas_spinal_slab80 / vcell_csf
    c_csf81 <- brain_csf_sas_spinal_slab81 / vcell_csf
    c_csf82 <- brain_csf_sas_spinal_slab82 / vcell_csf
    c_csf83 <- brain_csf_sas_spinal_slab83 / vcell_csf
    c_csf84 <- brain_csf_sas_spinal_slab84 / vcell_csf
    c_csf85 <- brain_csf_sas_spinal_slab85 / vcell_csf
    c_csf86 <- brain_csf_sas_spinal_slab86 / vcell_csf
    c_csf87 <- brain_csf_sas_spinal_slab87 / vcell_csf
    c_csf88 <- brain_csf_sas_spinal_slab88 / vcell_csf
    c_csf89 <- brain_csf_sas_spinal_slab89 / vcell_csf
    c_csf90 <- brain_csf_sas_spinal_slab90 / vcell_csf
    c_csf91 <- brain_csf_sas_spinal_slab91 / vcell_csf
    c_csf92 <- brain_csf_sas_spinal_slab92 / vcell_csf
    c_csf93 <- brain_csf_sas_spinal_slab93 / vcell_csf
    c_csf94 <- brain_csf_sas_spinal_slab94 / vcell_csf
    c_csf95 <- brain_csf_sas_spinal_slab95 / vcell_csf
    c_csf96 <- brain_csf_sas_spinal_slab96 / vcell_csf
    c_csf97 <- brain_csf_sas_spinal_slab97 / vcell_csf
    c_csf98 <- brain_csf_sas_spinal_slab98 / vcell_csf
    c_csf99 <- brain_csf_sas_spinal_slab99 / vcell_csf
    c_csf100 <- brain_csf_sas_spinal_slab100 / vcell_csf
    c_sc1 <- spinal_cord_slab1 / vcell_sc
    c_sc2 <- spinal_cord_slab2 / vcell_sc
    c_sc3 <- spinal_cord_slab3 / vcell_sc
    c_sc4 <- spinal_cord_slab4 / vcell_sc
    c_sc5 <- spinal_cord_slab5 / vcell_sc
    c_sc6 <- spinal_cord_slab6 / vcell_sc
    c_sc7 <- spinal_cord_slab7 / vcell_sc
    c_sc8 <- spinal_cord_slab8 / vcell_sc
    c_sc9 <- spinal_cord_slab9 / vcell_sc
    c_sc10 <- spinal_cord_slab10 / vcell_sc
    c_sc11 <- spinal_cord_slab11 / vcell_sc
    c_sc12 <- spinal_cord_slab12 / vcell_sc
    c_sc13 <- spinal_cord_slab13 / vcell_sc
    c_sc14 <- spinal_cord_slab14 / vcell_sc
    c_sc15 <- spinal_cord_slab15 / vcell_sc
    c_sc16 <- spinal_cord_slab16 / vcell_sc
    c_sc17 <- spinal_cord_slab17 / vcell_sc
    c_sc18 <- spinal_cord_slab18 / vcell_sc
    c_sc19 <- spinal_cord_slab19 / vcell_sc
    c_sc20 <- spinal_cord_slab20 / vcell_sc
    c_sc21 <- spinal_cord_slab21 / vcell_sc
    c_sc22 <- spinal_cord_slab22 / vcell_sc
    c_sc23 <- spinal_cord_slab23 / vcell_sc
    c_sc24 <- spinal_cord_slab24 / vcell_sc
    c_sc25 <- spinal_cord_slab25 / vcell_sc
    c_sc26 <- spinal_cord_slab26 / vcell_sc
    c_sc27 <- spinal_cord_slab27 / vcell_sc
    c_sc28 <- spinal_cord_slab28 / vcell_sc
    c_sc29 <- spinal_cord_slab29 / vcell_sc
    c_sc30 <- spinal_cord_slab30 / vcell_sc
    c_sc31 <- spinal_cord_slab31 / vcell_sc
    c_sc32 <- spinal_cord_slab32 / vcell_sc
    c_sc33 <- spinal_cord_slab33 / vcell_sc
    c_sc34 <- spinal_cord_slab34 / vcell_sc
    c_sc35 <- spinal_cord_slab35 / vcell_sc
    c_sc36 <- spinal_cord_slab36 / vcell_sc
    c_sc37 <- spinal_cord_slab37 / vcell_sc
    c_sc38 <- spinal_cord_slab38 / vcell_sc
    c_sc39 <- spinal_cord_slab39 / vcell_sc
    c_sc40 <- spinal_cord_slab40 / vcell_sc
    c_sc41 <- spinal_cord_slab41 / vcell_sc
    c_sc42 <- spinal_cord_slab42 / vcell_sc
    c_sc43 <- spinal_cord_slab43 / vcell_sc
    c_sc44 <- spinal_cord_slab44 / vcell_sc
    c_sc45 <- spinal_cord_slab45 / vcell_sc
    c_sc46 <- spinal_cord_slab46 / vcell_sc
    c_sc47 <- spinal_cord_slab47 / vcell_sc
    c_sc48 <- spinal_cord_slab48 / vcell_sc
    c_sc49 <- spinal_cord_slab49 / vcell_sc
    c_sc50 <- spinal_cord_slab50 / vcell_sc
    c_sc51 <- spinal_cord_slab51 / vcell_sc
    c_sc52 <- spinal_cord_slab52 / vcell_sc
    c_sc53 <- spinal_cord_slab53 / vcell_sc
    c_sc54 <- spinal_cord_slab54 / vcell_sc
    c_sc55 <- spinal_cord_slab55 / vcell_sc
    c_sc56 <- spinal_cord_slab56 / vcell_sc
    c_sc57 <- spinal_cord_slab57 / vcell_sc
    c_sc58 <- spinal_cord_slab58 / vcell_sc
    c_sc59 <- spinal_cord_slab59 / vcell_sc
    c_sc60 <- spinal_cord_slab60 / vcell_sc
    c_sc61 <- spinal_cord_slab61 / vcell_sc
    c_sc62 <- spinal_cord_slab62 / vcell_sc
    c_sc63 <- spinal_cord_slab63 / vcell_sc
    c_sc64 <- spinal_cord_slab64 / vcell_sc
    c_sc65 <- spinal_cord_slab65 / vcell_sc
    c_sc66 <- spinal_cord_slab66 / vcell_sc
    c_sc67 <- spinal_cord_slab67 / vcell_sc
    c_sc68 <- spinal_cord_slab68 / vcell_sc
    c_sc69 <- spinal_cord_slab69 / vcell_sc
    c_sc70 <- spinal_cord_slab70 / vcell_sc
    c_sc71 <- spinal_cord_slab71 / vcell_sc
    c_sc72 <- spinal_cord_slab72 / vcell_sc
    c_sc73 <- spinal_cord_slab73 / vcell_sc
    c_sc74 <- spinal_cord_slab74 / vcell_sc
    c_sc75 <- spinal_cord_slab75 / vcell_sc
    c_sc76 <- spinal_cord_slab76 / vcell_sc
    c_sc77 <- spinal_cord_slab77 / vcell_sc
    c_sc78 <- spinal_cord_slab78 / vcell_sc
    c_sc79 <- spinal_cord_slab79 / vcell_sc
    c_sc80 <- spinal_cord_slab80 / vcell_sc
    c_sc81 <- spinal_cord_slab81 / vcell_sc
    c_sc82 <- spinal_cord_slab82 / vcell_sc
    c_sc83 <- spinal_cord_slab83 / vcell_sc
    c_sc84 <- spinal_cord_slab84 / vcell_sc
    c_sc85 <- spinal_cord_slab85 / vcell_sc
    c_sc86 <- spinal_cord_slab86 / vcell_sc
    c_sc87 <- spinal_cord_slab87 / vcell_sc
    c_sc88 <- spinal_cord_slab88 / vcell_sc
    c_sc89 <- spinal_cord_slab89 / vcell_sc
    c_sc90 <- spinal_cord_slab90 / vcell_sc
    c_sc91 <- spinal_cord_slab91 / vcell_sc
    c_sc92 <- spinal_cord_slab92 / vcell_sc
    c_sc93 <- spinal_cord_slab93 / vcell_sc
    c_sc94 <- spinal_cord_slab94 / vcell_sc
    c_sc95 <- spinal_cord_slab95 / vcell_sc
    c_sc96 <- spinal_cord_slab96 / vcell_sc
    c_sc97 <- spinal_cord_slab97 / vcell_sc
    c_sc98 <- spinal_cord_slab98 / vcell_sc
    c_sc99 <- spinal_cord_slab99 / vcell_sc
    c_sc100 <- spinal_cord_slab100 / vcell_sc
    # Cervical cell to cranial CSF exchange (m13, Eq. 4)
    m13 <- mass_transfer_csf_spinal_csf_cranial * a13 * (c_csf100 - cbrain_csf)

    # Spinal CSF (Eq. 1): upwind advection, dispersion, first-order loss,
    # exchange with spinal tissue (m12) and blood (m15); the cervical cell
    # also exchanges with cranial CSF (m13) and carries the bulk flow into it
    d/dt(brain_csf_sas_spinal_slab1) <- - qn * cw1 * c_csf1 + gdisp * (c_csf2 - c_csf1) + rn * w1 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab1 - g12 * (c_csf1 - stickiness_csf_spinal_spinal_cord * c_sc1) - g15 * (c_csf1 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab2) <- qn * cw1 * c_csf1 - qn * cw2 * c_csf2 + gdisp * (c_csf1 - c_csf2) + gdisp * (c_csf3 - c_csf2) + rn * w2 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab2 - g12 * (c_csf2 - stickiness_csf_spinal_spinal_cord * c_sc2) - g15 * (c_csf2 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab3) <- qn * cw2 * c_csf2 - qn * cw3 * c_csf3 + gdisp * (c_csf2 - c_csf3) + gdisp * (c_csf4 - c_csf3) + rn * w3 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab3 - g12 * (c_csf3 - stickiness_csf_spinal_spinal_cord * c_sc3) - g15 * (c_csf3 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab4) <- qn * cw3 * c_csf3 - qn * cw4 * c_csf4 + gdisp * (c_csf3 - c_csf4) + gdisp * (c_csf5 - c_csf4) + rn * w4 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab4 - g12 * (c_csf4 - stickiness_csf_spinal_spinal_cord * c_sc4) - g15 * (c_csf4 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab5) <- qn * cw4 * c_csf4 - qn * cw5 * c_csf5 + gdisp * (c_csf4 - c_csf5) + gdisp * (c_csf6 - c_csf5) + rn * w5 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab5 - g12 * (c_csf5 - stickiness_csf_spinal_spinal_cord * c_sc5) - g15 * (c_csf5 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab6) <- qn * cw5 * c_csf5 - qn * cw6 * c_csf6 + gdisp * (c_csf5 - c_csf6) + gdisp * (c_csf7 - c_csf6) + rn * w6 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab6 - g12 * (c_csf6 - stickiness_csf_spinal_spinal_cord * c_sc6) - g15 * (c_csf6 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab7) <- qn * cw6 * c_csf6 - qn * cw7 * c_csf7 + gdisp * (c_csf6 - c_csf7) + gdisp * (c_csf8 - c_csf7) + rn * w7 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab7 - g12 * (c_csf7 - stickiness_csf_spinal_spinal_cord * c_sc7) - g15 * (c_csf7 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab8) <- qn * cw7 * c_csf7 - qn * cw8 * c_csf8 + gdisp * (c_csf7 - c_csf8) + gdisp * (c_csf9 - c_csf8) + rn * w8 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab8 - g12 * (c_csf8 - stickiness_csf_spinal_spinal_cord * c_sc8) - g15 * (c_csf8 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab9) <- qn * cw8 * c_csf8 - qn * cw9 * c_csf9 + gdisp * (c_csf8 - c_csf9) + gdisp * (c_csf10 - c_csf9) + rn * w9 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab9 - g12 * (c_csf9 - stickiness_csf_spinal_spinal_cord * c_sc9) - g15 * (c_csf9 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab10) <- qn * cw9 * c_csf9 - qn * cw10 * c_csf10 + gdisp * (c_csf9 - c_csf10) + gdisp * (c_csf11 - c_csf10) + rn * w10 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab10 - g12 * (c_csf10 - stickiness_csf_spinal_spinal_cord * c_sc10) - g15 * (c_csf10 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab11) <- qn * cw10 * c_csf10 - qn * cw11 * c_csf11 + gdisp * (c_csf10 - c_csf11) + gdisp * (c_csf12 - c_csf11) + rn * w11 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab11 - g12 * (c_csf11 - stickiness_csf_spinal_spinal_cord * c_sc11) - g15 * (c_csf11 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab12) <- qn * cw11 * c_csf11 - qn * cw12 * c_csf12 + gdisp * (c_csf11 - c_csf12) + gdisp * (c_csf13 - c_csf12) + rn * w12 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab12 - g12 * (c_csf12 - stickiness_csf_spinal_spinal_cord * c_sc12) - g15 * (c_csf12 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab13) <- qn * cw12 * c_csf12 - qn * cw13 * c_csf13 + gdisp * (c_csf12 - c_csf13) + gdisp * (c_csf14 - c_csf13) + rn * w13 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab13 - g12 * (c_csf13 - stickiness_csf_spinal_spinal_cord * c_sc13) - g15 * (c_csf13 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab14) <- qn * cw13 * c_csf13 - qn * cw14 * c_csf14 + gdisp * (c_csf13 - c_csf14) + gdisp * (c_csf15 - c_csf14) + rn * w14 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab14 - g12 * (c_csf14 - stickiness_csf_spinal_spinal_cord * c_sc14) - g15 * (c_csf14 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab15) <- qn * cw14 * c_csf14 - qn * cw15 * c_csf15 + gdisp * (c_csf14 - c_csf15) + gdisp * (c_csf16 - c_csf15) + rn * w15 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab15 - g12 * (c_csf15 - stickiness_csf_spinal_spinal_cord * c_sc15) - g15 * (c_csf15 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab16) <- qn * cw15 * c_csf15 - qn * cw16 * c_csf16 + gdisp * (c_csf15 - c_csf16) + gdisp * (c_csf17 - c_csf16) + rn * w16 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab16 - g12 * (c_csf16 - stickiness_csf_spinal_spinal_cord * c_sc16) - g15 * (c_csf16 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab17) <- qn * cw16 * c_csf16 - qn * cw17 * c_csf17 + gdisp * (c_csf16 - c_csf17) + gdisp * (c_csf18 - c_csf17) + rn * w17 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab17 - g12 * (c_csf17 - stickiness_csf_spinal_spinal_cord * c_sc17) - g15 * (c_csf17 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab18) <- qn * cw17 * c_csf17 - qn * cw18 * c_csf18 + gdisp * (c_csf17 - c_csf18) + gdisp * (c_csf19 - c_csf18) + rn * w18 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab18 - g12 * (c_csf18 - stickiness_csf_spinal_spinal_cord * c_sc18) - g15 * (c_csf18 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab19) <- qn * cw18 * c_csf18 - qn * cw19 * c_csf19 + gdisp * (c_csf18 - c_csf19) + gdisp * (c_csf20 - c_csf19) + rn * w19 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab19 - g12 * (c_csf19 - stickiness_csf_spinal_spinal_cord * c_sc19) - g15 * (c_csf19 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab20) <- qn * cw19 * c_csf19 - qn * cw20 * c_csf20 + gdisp * (c_csf19 - c_csf20) + gdisp * (c_csf21 - c_csf20) + rn * w20 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab20 - g12 * (c_csf20 - stickiness_csf_spinal_spinal_cord * c_sc20) - g15 * (c_csf20 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab21) <- qn * cw20 * c_csf20 - qn * cw21 * c_csf21 + gdisp * (c_csf20 - c_csf21) + gdisp * (c_csf22 - c_csf21) + rn * w21 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab21 - g12 * (c_csf21 - stickiness_csf_spinal_spinal_cord * c_sc21) - g15 * (c_csf21 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab22) <- qn * cw21 * c_csf21 - qn * cw22 * c_csf22 + gdisp * (c_csf21 - c_csf22) + gdisp * (c_csf23 - c_csf22) + rn * w22 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab22 - g12 * (c_csf22 - stickiness_csf_spinal_spinal_cord * c_sc22) - g15 * (c_csf22 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab23) <- qn * cw22 * c_csf22 - qn * cw23 * c_csf23 + gdisp * (c_csf22 - c_csf23) + gdisp * (c_csf24 - c_csf23) + rn * w23 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab23 - g12 * (c_csf23 - stickiness_csf_spinal_spinal_cord * c_sc23) - g15 * (c_csf23 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab24) <- qn * cw23 * c_csf23 - qn * cw24 * c_csf24 + gdisp * (c_csf23 - c_csf24) + gdisp * (c_csf25 - c_csf24) + rn * w24 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab24 - g12 * (c_csf24 - stickiness_csf_spinal_spinal_cord * c_sc24) - g15 * (c_csf24 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab25) <- qn * cw24 * c_csf24 - qn * cw25 * c_csf25 + gdisp * (c_csf24 - c_csf25) + gdisp * (c_csf26 - c_csf25) + rn * w25 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab25 - g12 * (c_csf25 - stickiness_csf_spinal_spinal_cord * c_sc25) - g15 * (c_csf25 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab26) <- qn * cw25 * c_csf25 - qn * cw26 * c_csf26 + gdisp * (c_csf25 - c_csf26) + gdisp * (c_csf27 - c_csf26) + rn * w26 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab26 - g12 * (c_csf26 - stickiness_csf_spinal_spinal_cord * c_sc26) - g15 * (c_csf26 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab27) <- qn * cw26 * c_csf26 - qn * cw27 * c_csf27 + gdisp * (c_csf26 - c_csf27) + gdisp * (c_csf28 - c_csf27) + rn * w27 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab27 - g12 * (c_csf27 - stickiness_csf_spinal_spinal_cord * c_sc27) - g15 * (c_csf27 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab28) <- qn * cw27 * c_csf27 - qn * cw28 * c_csf28 + gdisp * (c_csf27 - c_csf28) + gdisp * (c_csf29 - c_csf28) + rn * w28 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab28 - g12 * (c_csf28 - stickiness_csf_spinal_spinal_cord * c_sc28) - g15 * (c_csf28 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab29) <- qn * cw28 * c_csf28 - qn * cw29 * c_csf29 + gdisp * (c_csf28 - c_csf29) + gdisp * (c_csf30 - c_csf29) + rn * w29 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab29 - g12 * (c_csf29 - stickiness_csf_spinal_spinal_cord * c_sc29) - g15 * (c_csf29 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab30) <- qn * cw29 * c_csf29 - qn * cw30 * c_csf30 + gdisp * (c_csf29 - c_csf30) + gdisp * (c_csf31 - c_csf30) + rn * w30 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab30 - g12 * (c_csf30 - stickiness_csf_spinal_spinal_cord * c_sc30) - g15 * (c_csf30 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab31) <- qn * cw30 * c_csf30 - qn * cw31 * c_csf31 + gdisp * (c_csf30 - c_csf31) + gdisp * (c_csf32 - c_csf31) + rn * w31 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab31 - g12 * (c_csf31 - stickiness_csf_spinal_spinal_cord * c_sc31) - g15 * (c_csf31 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab32) <- qn * cw31 * c_csf31 - qn * cw32 * c_csf32 + gdisp * (c_csf31 - c_csf32) + gdisp * (c_csf33 - c_csf32) + rn * w32 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab32 - g12 * (c_csf32 - stickiness_csf_spinal_spinal_cord * c_sc32) - g15 * (c_csf32 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab33) <- qn * cw32 * c_csf32 - qn * cw33 * c_csf33 + gdisp * (c_csf32 - c_csf33) + gdisp * (c_csf34 - c_csf33) + rn * w33 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab33 - g12 * (c_csf33 - stickiness_csf_spinal_spinal_cord * c_sc33) - g15 * (c_csf33 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab34) <- qn * cw33 * c_csf33 - qn * cw34 * c_csf34 + gdisp * (c_csf33 - c_csf34) + gdisp * (c_csf35 - c_csf34) + rn * w34 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab34 - g12 * (c_csf34 - stickiness_csf_spinal_spinal_cord * c_sc34) - g15 * (c_csf34 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab35) <- qn * cw34 * c_csf34 - qn * cw35 * c_csf35 + gdisp * (c_csf34 - c_csf35) + gdisp * (c_csf36 - c_csf35) + rn * w35 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab35 - g12 * (c_csf35 - stickiness_csf_spinal_spinal_cord * c_sc35) - g15 * (c_csf35 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab36) <- qn * cw35 * c_csf35 - qn * cw36 * c_csf36 + gdisp * (c_csf35 - c_csf36) + gdisp * (c_csf37 - c_csf36) + rn * w36 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab36 - g12 * (c_csf36 - stickiness_csf_spinal_spinal_cord * c_sc36) - g15 * (c_csf36 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab37) <- qn * cw36 * c_csf36 - qn * cw37 * c_csf37 + gdisp * (c_csf36 - c_csf37) + gdisp * (c_csf38 - c_csf37) + rn * w37 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab37 - g12 * (c_csf37 - stickiness_csf_spinal_spinal_cord * c_sc37) - g15 * (c_csf37 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab38) <- qn * cw37 * c_csf37 - qn * cw38 * c_csf38 + gdisp * (c_csf37 - c_csf38) + gdisp * (c_csf39 - c_csf38) + rn * w38 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab38 - g12 * (c_csf38 - stickiness_csf_spinal_spinal_cord * c_sc38) - g15 * (c_csf38 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab39) <- qn * cw38 * c_csf38 - qn * cw39 * c_csf39 + gdisp * (c_csf38 - c_csf39) + gdisp * (c_csf40 - c_csf39) + rn * w39 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab39 - g12 * (c_csf39 - stickiness_csf_spinal_spinal_cord * c_sc39) - g15 * (c_csf39 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab40) <- qn * cw39 * c_csf39 - qn * cw40 * c_csf40 + gdisp * (c_csf39 - c_csf40) + gdisp * (c_csf41 - c_csf40) + rn * w40 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab40 - g12 * (c_csf40 - stickiness_csf_spinal_spinal_cord * c_sc40) - g15 * (c_csf40 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab41) <- qn * cw40 * c_csf40 - qn * cw41 * c_csf41 + gdisp * (c_csf40 - c_csf41) + gdisp * (c_csf42 - c_csf41) + rn * w41 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab41 - g12 * (c_csf41 - stickiness_csf_spinal_spinal_cord * c_sc41) - g15 * (c_csf41 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab42) <- qn * cw41 * c_csf41 - qn * cw42 * c_csf42 + gdisp * (c_csf41 - c_csf42) + gdisp * (c_csf43 - c_csf42) + rn * w42 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab42 - g12 * (c_csf42 - stickiness_csf_spinal_spinal_cord * c_sc42) - g15 * (c_csf42 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab43) <- qn * cw42 * c_csf42 - qn * cw43 * c_csf43 + gdisp * (c_csf42 - c_csf43) + gdisp * (c_csf44 - c_csf43) + rn * w43 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab43 - g12 * (c_csf43 - stickiness_csf_spinal_spinal_cord * c_sc43) - g15 * (c_csf43 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab44) <- qn * cw43 * c_csf43 - qn * cw44 * c_csf44 + gdisp * (c_csf43 - c_csf44) + gdisp * (c_csf45 - c_csf44) + rn * w44 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab44 - g12 * (c_csf44 - stickiness_csf_spinal_spinal_cord * c_sc44) - g15 * (c_csf44 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab45) <- qn * cw44 * c_csf44 - qn * cw45 * c_csf45 + gdisp * (c_csf44 - c_csf45) + gdisp * (c_csf46 - c_csf45) + rn * w45 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab45 - g12 * (c_csf45 - stickiness_csf_spinal_spinal_cord * c_sc45) - g15 * (c_csf45 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab46) <- qn * cw45 * c_csf45 - qn * cw46 * c_csf46 + gdisp * (c_csf45 - c_csf46) + gdisp * (c_csf47 - c_csf46) + rn * w46 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab46 - g12 * (c_csf46 - stickiness_csf_spinal_spinal_cord * c_sc46) - g15 * (c_csf46 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab47) <- qn * cw46 * c_csf46 - qn * cw47 * c_csf47 + gdisp * (c_csf46 - c_csf47) + gdisp * (c_csf48 - c_csf47) + rn * w47 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab47 - g12 * (c_csf47 - stickiness_csf_spinal_spinal_cord * c_sc47) - g15 * (c_csf47 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab48) <- qn * cw47 * c_csf47 - qn * cw48 * c_csf48 + gdisp * (c_csf47 - c_csf48) + gdisp * (c_csf49 - c_csf48) + rn * w48 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab48 - g12 * (c_csf48 - stickiness_csf_spinal_spinal_cord * c_sc48) - g15 * (c_csf48 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab49) <- qn * cw48 * c_csf48 - qn * cw49 * c_csf49 + gdisp * (c_csf48 - c_csf49) + gdisp * (c_csf50 - c_csf49) + rn * w49 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab49 - g12 * (c_csf49 - stickiness_csf_spinal_spinal_cord * c_sc49) - g15 * (c_csf49 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab50) <- qn * cw49 * c_csf49 - qn * cw50 * c_csf50 + gdisp * (c_csf49 - c_csf50) + gdisp * (c_csf51 - c_csf50) + rn * w50 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab50 - g12 * (c_csf50 - stickiness_csf_spinal_spinal_cord * c_sc50) - g15 * (c_csf50 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab51) <- qn * cw50 * c_csf50 - qn * cw51 * c_csf51 + gdisp * (c_csf50 - c_csf51) + gdisp * (c_csf52 - c_csf51) + rn * w51 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab51 - g12 * (c_csf51 - stickiness_csf_spinal_spinal_cord * c_sc51) - g15 * (c_csf51 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab52) <- qn * cw51 * c_csf51 - qn * cw52 * c_csf52 + gdisp * (c_csf51 - c_csf52) + gdisp * (c_csf53 - c_csf52) + rn * w52 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab52 - g12 * (c_csf52 - stickiness_csf_spinal_spinal_cord * c_sc52) - g15 * (c_csf52 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab53) <- qn * cw52 * c_csf52 - qn * cw53 * c_csf53 + gdisp * (c_csf52 - c_csf53) + gdisp * (c_csf54 - c_csf53) + rn * w53 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab53 - g12 * (c_csf53 - stickiness_csf_spinal_spinal_cord * c_sc53) - g15 * (c_csf53 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab54) <- qn * cw53 * c_csf53 - qn * cw54 * c_csf54 + gdisp * (c_csf53 - c_csf54) + gdisp * (c_csf55 - c_csf54) + rn * w54 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab54 - g12 * (c_csf54 - stickiness_csf_spinal_spinal_cord * c_sc54) - g15 * (c_csf54 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab55) <- qn * cw54 * c_csf54 - qn * cw55 * c_csf55 + gdisp * (c_csf54 - c_csf55) + gdisp * (c_csf56 - c_csf55) + rn * w55 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab55 - g12 * (c_csf55 - stickiness_csf_spinal_spinal_cord * c_sc55) - g15 * (c_csf55 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab56) <- qn * cw55 * c_csf55 - qn * cw56 * c_csf56 + gdisp * (c_csf55 - c_csf56) + gdisp * (c_csf57 - c_csf56) + rn * w56 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab56 - g12 * (c_csf56 - stickiness_csf_spinal_spinal_cord * c_sc56) - g15 * (c_csf56 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab57) <- qn * cw56 * c_csf56 - qn * cw57 * c_csf57 + gdisp * (c_csf56 - c_csf57) + gdisp * (c_csf58 - c_csf57) + rn * w57 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab57 - g12 * (c_csf57 - stickiness_csf_spinal_spinal_cord * c_sc57) - g15 * (c_csf57 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab58) <- qn * cw57 * c_csf57 - qn * cw58 * c_csf58 + gdisp * (c_csf57 - c_csf58) + gdisp * (c_csf59 - c_csf58) + rn * w58 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab58 - g12 * (c_csf58 - stickiness_csf_spinal_spinal_cord * c_sc58) - g15 * (c_csf58 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab59) <- qn * cw58 * c_csf58 - qn * cw59 * c_csf59 + gdisp * (c_csf58 - c_csf59) + gdisp * (c_csf60 - c_csf59) + rn * w59 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab59 - g12 * (c_csf59 - stickiness_csf_spinal_spinal_cord * c_sc59) - g15 * (c_csf59 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab60) <- qn * cw59 * c_csf59 - qn * cw60 * c_csf60 + gdisp * (c_csf59 - c_csf60) + gdisp * (c_csf61 - c_csf60) + rn * w60 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab60 - g12 * (c_csf60 - stickiness_csf_spinal_spinal_cord * c_sc60) - g15 * (c_csf60 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab61) <- qn * cw60 * c_csf60 - qn * cw61 * c_csf61 + gdisp * (c_csf60 - c_csf61) + gdisp * (c_csf62 - c_csf61) + rn * w61 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab61 - g12 * (c_csf61 - stickiness_csf_spinal_spinal_cord * c_sc61) - g15 * (c_csf61 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab62) <- qn * cw61 * c_csf61 - qn * cw62 * c_csf62 + gdisp * (c_csf61 - c_csf62) + gdisp * (c_csf63 - c_csf62) + rn * w62 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab62 - g12 * (c_csf62 - stickiness_csf_spinal_spinal_cord * c_sc62) - g15 * (c_csf62 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab63) <- qn * cw62 * c_csf62 - qn * cw63 * c_csf63 + gdisp * (c_csf62 - c_csf63) + gdisp * (c_csf64 - c_csf63) + rn * w63 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab63 - g12 * (c_csf63 - stickiness_csf_spinal_spinal_cord * c_sc63) - g15 * (c_csf63 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab64) <- qn * cw63 * c_csf63 - qn * cw64 * c_csf64 + gdisp * (c_csf63 - c_csf64) + gdisp * (c_csf65 - c_csf64) + rn * w64 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab64 - g12 * (c_csf64 - stickiness_csf_spinal_spinal_cord * c_sc64) - g15 * (c_csf64 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab65) <- qn * cw64 * c_csf64 - qn * cw65 * c_csf65 + gdisp * (c_csf64 - c_csf65) + gdisp * (c_csf66 - c_csf65) + rn * w65 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab65 - g12 * (c_csf65 - stickiness_csf_spinal_spinal_cord * c_sc65) - g15 * (c_csf65 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab66) <- qn * cw65 * c_csf65 - qn * cw66 * c_csf66 + gdisp * (c_csf65 - c_csf66) + gdisp * (c_csf67 - c_csf66) + rn * w66 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab66 - g12 * (c_csf66 - stickiness_csf_spinal_spinal_cord * c_sc66) - g15 * (c_csf66 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab67) <- qn * cw66 * c_csf66 - qn * cw67 * c_csf67 + gdisp * (c_csf66 - c_csf67) + gdisp * (c_csf68 - c_csf67) + rn * w67 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab67 - g12 * (c_csf67 - stickiness_csf_spinal_spinal_cord * c_sc67) - g15 * (c_csf67 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab68) <- qn * cw67 * c_csf67 - qn * cw68 * c_csf68 + gdisp * (c_csf67 - c_csf68) + gdisp * (c_csf69 - c_csf68) + rn * w68 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab68 - g12 * (c_csf68 - stickiness_csf_spinal_spinal_cord * c_sc68) - g15 * (c_csf68 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab69) <- qn * cw68 * c_csf68 - qn * cw69 * c_csf69 + gdisp * (c_csf68 - c_csf69) + gdisp * (c_csf70 - c_csf69) + rn * w69 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab69 - g12 * (c_csf69 - stickiness_csf_spinal_spinal_cord * c_sc69) - g15 * (c_csf69 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab70) <- qn * cw69 * c_csf69 - qn * cw70 * c_csf70 + gdisp * (c_csf69 - c_csf70) + gdisp * (c_csf71 - c_csf70) + rn * w70 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab70 - g12 * (c_csf70 - stickiness_csf_spinal_spinal_cord * c_sc70) - g15 * (c_csf70 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab71) <- qn * cw70 * c_csf70 - qn * cw71 * c_csf71 + gdisp * (c_csf70 - c_csf71) + gdisp * (c_csf72 - c_csf71) + rn * w71 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab71 - g12 * (c_csf71 - stickiness_csf_spinal_spinal_cord * c_sc71) - g15 * (c_csf71 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab72) <- qn * cw71 * c_csf71 - qn * cw72 * c_csf72 + gdisp * (c_csf71 - c_csf72) + gdisp * (c_csf73 - c_csf72) + rn * w72 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab72 - g12 * (c_csf72 - stickiness_csf_spinal_spinal_cord * c_sc72) - g15 * (c_csf72 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab73) <- qn * cw72 * c_csf72 - qn * cw73 * c_csf73 + gdisp * (c_csf72 - c_csf73) + gdisp * (c_csf74 - c_csf73) + rn * w73 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab73 - g12 * (c_csf73 - stickiness_csf_spinal_spinal_cord * c_sc73) - g15 * (c_csf73 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab74) <- qn * cw73 * c_csf73 - qn * cw74 * c_csf74 + gdisp * (c_csf73 - c_csf74) + gdisp * (c_csf75 - c_csf74) + rn * w74 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab74 - g12 * (c_csf74 - stickiness_csf_spinal_spinal_cord * c_sc74) - g15 * (c_csf74 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab75) <- qn * cw74 * c_csf74 - qn * cw75 * c_csf75 + gdisp * (c_csf74 - c_csf75) + gdisp * (c_csf76 - c_csf75) + rn * w75 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab75 - g12 * (c_csf75 - stickiness_csf_spinal_spinal_cord * c_sc75) - g15 * (c_csf75 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab76) <- qn * cw75 * c_csf75 - qn * cw76 * c_csf76 + gdisp * (c_csf75 - c_csf76) + gdisp * (c_csf77 - c_csf76) + rn * w76 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab76 - g12 * (c_csf76 - stickiness_csf_spinal_spinal_cord * c_sc76) - g15 * (c_csf76 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab77) <- qn * cw76 * c_csf76 - qn * cw77 * c_csf77 + gdisp * (c_csf76 - c_csf77) + gdisp * (c_csf78 - c_csf77) + rn * w77 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab77 - g12 * (c_csf77 - stickiness_csf_spinal_spinal_cord * c_sc77) - g15 * (c_csf77 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab78) <- qn * cw77 * c_csf77 - qn * cw78 * c_csf78 + gdisp * (c_csf77 - c_csf78) + gdisp * (c_csf79 - c_csf78) + rn * w78 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab78 - g12 * (c_csf78 - stickiness_csf_spinal_spinal_cord * c_sc78) - g15 * (c_csf78 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab79) <- qn * cw78 * c_csf78 - qn * cw79 * c_csf79 + gdisp * (c_csf78 - c_csf79) + gdisp * (c_csf80 - c_csf79) + rn * w79 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab79 - g12 * (c_csf79 - stickiness_csf_spinal_spinal_cord * c_sc79) - g15 * (c_csf79 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab80) <- qn * cw79 * c_csf79 - qn * cw80 * c_csf80 + gdisp * (c_csf79 - c_csf80) + gdisp * (c_csf81 - c_csf80) + rn * w80 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab80 - g12 * (c_csf80 - stickiness_csf_spinal_spinal_cord * c_sc80) - g15 * (c_csf80 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab81) <- qn * cw80 * c_csf80 - qn * cw81 * c_csf81 + gdisp * (c_csf80 - c_csf81) + gdisp * (c_csf82 - c_csf81) + rn * w81 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab81 - g12 * (c_csf81 - stickiness_csf_spinal_spinal_cord * c_sc81) - g15 * (c_csf81 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab82) <- qn * cw81 * c_csf81 - qn * cw82 * c_csf82 + gdisp * (c_csf81 - c_csf82) + gdisp * (c_csf83 - c_csf82) + rn * w82 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab82 - g12 * (c_csf82 - stickiness_csf_spinal_spinal_cord * c_sc82) - g15 * (c_csf82 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab83) <- qn * cw82 * c_csf82 - qn * cw83 * c_csf83 + gdisp * (c_csf82 - c_csf83) + gdisp * (c_csf84 - c_csf83) + rn * w83 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab83 - g12 * (c_csf83 - stickiness_csf_spinal_spinal_cord * c_sc83) - g15 * (c_csf83 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab84) <- qn * cw83 * c_csf83 - qn * cw84 * c_csf84 + gdisp * (c_csf83 - c_csf84) + gdisp * (c_csf85 - c_csf84) + rn * w84 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab84 - g12 * (c_csf84 - stickiness_csf_spinal_spinal_cord * c_sc84) - g15 * (c_csf84 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab85) <- qn * cw84 * c_csf84 - qn * cw85 * c_csf85 + gdisp * (c_csf84 - c_csf85) + gdisp * (c_csf86 - c_csf85) + rn * w85 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab85 - g12 * (c_csf85 - stickiness_csf_spinal_spinal_cord * c_sc85) - g15 * (c_csf85 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab86) <- qn * cw85 * c_csf85 - qn * cw86 * c_csf86 + gdisp * (c_csf85 - c_csf86) + gdisp * (c_csf87 - c_csf86) + rn * w86 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab86 - g12 * (c_csf86 - stickiness_csf_spinal_spinal_cord * c_sc86) - g15 * (c_csf86 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab87) <- qn * cw86 * c_csf86 - qn * cw87 * c_csf87 + gdisp * (c_csf86 - c_csf87) + gdisp * (c_csf88 - c_csf87) + rn * w87 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab87 - g12 * (c_csf87 - stickiness_csf_spinal_spinal_cord * c_sc87) - g15 * (c_csf87 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab88) <- qn * cw87 * c_csf87 - qn * cw88 * c_csf88 + gdisp * (c_csf87 - c_csf88) + gdisp * (c_csf89 - c_csf88) + rn * w88 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab88 - g12 * (c_csf88 - stickiness_csf_spinal_spinal_cord * c_sc88) - g15 * (c_csf88 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab89) <- qn * cw88 * c_csf88 - qn * cw89 * c_csf89 + gdisp * (c_csf88 - c_csf89) + gdisp * (c_csf90 - c_csf89) + rn * w89 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab89 - g12 * (c_csf89 - stickiness_csf_spinal_spinal_cord * c_sc89) - g15 * (c_csf89 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab90) <- qn * cw89 * c_csf89 - qn * cw90 * c_csf90 + gdisp * (c_csf89 - c_csf90) + gdisp * (c_csf91 - c_csf90) + rn * w90 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab90 - g12 * (c_csf90 - stickiness_csf_spinal_spinal_cord * c_sc90) - g15 * (c_csf90 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab91) <- qn * cw90 * c_csf90 - qn * cw91 * c_csf91 + gdisp * (c_csf90 - c_csf91) + gdisp * (c_csf92 - c_csf91) + rn * w91 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab91 - g12 * (c_csf91 - stickiness_csf_spinal_spinal_cord * c_sc91) - g15 * (c_csf91 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab92) <- qn * cw91 * c_csf91 - qn * cw92 * c_csf92 + gdisp * (c_csf91 - c_csf92) + gdisp * (c_csf93 - c_csf92) + rn * w92 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab92 - g12 * (c_csf92 - stickiness_csf_spinal_spinal_cord * c_sc92) - g15 * (c_csf92 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab93) <- qn * cw92 * c_csf92 - qn * cw93 * c_csf93 + gdisp * (c_csf92 - c_csf93) + gdisp * (c_csf94 - c_csf93) + rn * w93 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab93 - g12 * (c_csf93 - stickiness_csf_spinal_spinal_cord * c_sc93) - g15 * (c_csf93 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab94) <- qn * cw93 * c_csf93 - qn * cw94 * c_csf94 + gdisp * (c_csf93 - c_csf94) + gdisp * (c_csf95 - c_csf94) + rn * w94 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab94 - g12 * (c_csf94 - stickiness_csf_spinal_spinal_cord * c_sc94) - g15 * (c_csf94 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab95) <- qn * cw94 * c_csf94 - qn * cw95 * c_csf95 + gdisp * (c_csf94 - c_csf95) + gdisp * (c_csf96 - c_csf95) + rn * w95 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab95 - g12 * (c_csf95 - stickiness_csf_spinal_spinal_cord * c_sc95) - g15 * (c_csf95 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab96) <- qn * cw95 * c_csf95 - qn * cw96 * c_csf96 + gdisp * (c_csf95 - c_csf96) + gdisp * (c_csf97 - c_csf96) + rn * w96 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab96 - g12 * (c_csf96 - stickiness_csf_spinal_spinal_cord * c_sc96) - g15 * (c_csf96 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab97) <- qn * cw96 * c_csf96 - qn * cw97 * c_csf97 + gdisp * (c_csf96 - c_csf97) + gdisp * (c_csf98 - c_csf97) + rn * w97 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab97 - g12 * (c_csf97 - stickiness_csf_spinal_spinal_cord * c_sc97) - g15 * (c_csf97 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab98) <- qn * cw97 * c_csf97 - qn * cw98 * c_csf98 + gdisp * (c_csf97 - c_csf98) + gdisp * (c_csf99 - c_csf98) + rn * w98 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab98 - g12 * (c_csf98 - stickiness_csf_spinal_spinal_cord * c_sc98) - g15 * (c_csf98 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab99) <- qn * cw98 * c_csf98 - qn * cw99 * c_csf99 + gdisp * (c_csf98 - c_csf99) + gdisp * (c_csf100 - c_csf99) + rn * w99 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab99 - g12 * (c_csf99 - stickiness_csf_spinal_spinal_cord * c_sc99) - g15 * (c_csf99 - stickiness_csf_spinal_blood * cblood)
    d/dt(brain_csf_sas_spinal_slab100) <- qn * cw99 * c_csf99 - qn * cw100 * c_csf100 + gdisp * (c_csf99 - c_csf100) - m13 + rn * w100 - kel_brain_csf_sas_spinal * brain_csf_sas_spinal_slab100 - g12 * (c_csf100 - stickiness_csf_spinal_spinal_cord * c_sc100) - g15 * (c_csf100 - stickiness_csf_spinal_blood * cblood)

    # Spinal tissue (Eq. 3)
    d/dt(spinal_cord_slab1) <- -kel_spinal_cord * spinal_cord_slab1 + g12 * (c_csf1 - stickiness_csf_spinal_spinal_cord * c_sc1) - g25 * (c_sc1 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab2) <- -kel_spinal_cord * spinal_cord_slab2 + g12 * (c_csf2 - stickiness_csf_spinal_spinal_cord * c_sc2) - g25 * (c_sc2 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab3) <- -kel_spinal_cord * spinal_cord_slab3 + g12 * (c_csf3 - stickiness_csf_spinal_spinal_cord * c_sc3) - g25 * (c_sc3 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab4) <- -kel_spinal_cord * spinal_cord_slab4 + g12 * (c_csf4 - stickiness_csf_spinal_spinal_cord * c_sc4) - g25 * (c_sc4 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab5) <- -kel_spinal_cord * spinal_cord_slab5 + g12 * (c_csf5 - stickiness_csf_spinal_spinal_cord * c_sc5) - g25 * (c_sc5 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab6) <- -kel_spinal_cord * spinal_cord_slab6 + g12 * (c_csf6 - stickiness_csf_spinal_spinal_cord * c_sc6) - g25 * (c_sc6 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab7) <- -kel_spinal_cord * spinal_cord_slab7 + g12 * (c_csf7 - stickiness_csf_spinal_spinal_cord * c_sc7) - g25 * (c_sc7 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab8) <- -kel_spinal_cord * spinal_cord_slab8 + g12 * (c_csf8 - stickiness_csf_spinal_spinal_cord * c_sc8) - g25 * (c_sc8 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab9) <- -kel_spinal_cord * spinal_cord_slab9 + g12 * (c_csf9 - stickiness_csf_spinal_spinal_cord * c_sc9) - g25 * (c_sc9 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab10) <- -kel_spinal_cord * spinal_cord_slab10 + g12 * (c_csf10 - stickiness_csf_spinal_spinal_cord * c_sc10) - g25 * (c_sc10 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab11) <- -kel_spinal_cord * spinal_cord_slab11 + g12 * (c_csf11 - stickiness_csf_spinal_spinal_cord * c_sc11) - g25 * (c_sc11 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab12) <- -kel_spinal_cord * spinal_cord_slab12 + g12 * (c_csf12 - stickiness_csf_spinal_spinal_cord * c_sc12) - g25 * (c_sc12 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab13) <- -kel_spinal_cord * spinal_cord_slab13 + g12 * (c_csf13 - stickiness_csf_spinal_spinal_cord * c_sc13) - g25 * (c_sc13 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab14) <- -kel_spinal_cord * spinal_cord_slab14 + g12 * (c_csf14 - stickiness_csf_spinal_spinal_cord * c_sc14) - g25 * (c_sc14 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab15) <- -kel_spinal_cord * spinal_cord_slab15 + g12 * (c_csf15 - stickiness_csf_spinal_spinal_cord * c_sc15) - g25 * (c_sc15 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab16) <- -kel_spinal_cord * spinal_cord_slab16 + g12 * (c_csf16 - stickiness_csf_spinal_spinal_cord * c_sc16) - g25 * (c_sc16 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab17) <- -kel_spinal_cord * spinal_cord_slab17 + g12 * (c_csf17 - stickiness_csf_spinal_spinal_cord * c_sc17) - g25 * (c_sc17 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab18) <- -kel_spinal_cord * spinal_cord_slab18 + g12 * (c_csf18 - stickiness_csf_spinal_spinal_cord * c_sc18) - g25 * (c_sc18 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab19) <- -kel_spinal_cord * spinal_cord_slab19 + g12 * (c_csf19 - stickiness_csf_spinal_spinal_cord * c_sc19) - g25 * (c_sc19 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab20) <- -kel_spinal_cord * spinal_cord_slab20 + g12 * (c_csf20 - stickiness_csf_spinal_spinal_cord * c_sc20) - g25 * (c_sc20 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab21) <- -kel_spinal_cord * spinal_cord_slab21 + g12 * (c_csf21 - stickiness_csf_spinal_spinal_cord * c_sc21) - g25 * (c_sc21 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab22) <- -kel_spinal_cord * spinal_cord_slab22 + g12 * (c_csf22 - stickiness_csf_spinal_spinal_cord * c_sc22) - g25 * (c_sc22 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab23) <- -kel_spinal_cord * spinal_cord_slab23 + g12 * (c_csf23 - stickiness_csf_spinal_spinal_cord * c_sc23) - g25 * (c_sc23 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab24) <- -kel_spinal_cord * spinal_cord_slab24 + g12 * (c_csf24 - stickiness_csf_spinal_spinal_cord * c_sc24) - g25 * (c_sc24 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab25) <- -kel_spinal_cord * spinal_cord_slab25 + g12 * (c_csf25 - stickiness_csf_spinal_spinal_cord * c_sc25) - g25 * (c_sc25 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab26) <- -kel_spinal_cord * spinal_cord_slab26 + g12 * (c_csf26 - stickiness_csf_spinal_spinal_cord * c_sc26) - g25 * (c_sc26 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab27) <- -kel_spinal_cord * spinal_cord_slab27 + g12 * (c_csf27 - stickiness_csf_spinal_spinal_cord * c_sc27) - g25 * (c_sc27 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab28) <- -kel_spinal_cord * spinal_cord_slab28 + g12 * (c_csf28 - stickiness_csf_spinal_spinal_cord * c_sc28) - g25 * (c_sc28 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab29) <- -kel_spinal_cord * spinal_cord_slab29 + g12 * (c_csf29 - stickiness_csf_spinal_spinal_cord * c_sc29) - g25 * (c_sc29 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab30) <- -kel_spinal_cord * spinal_cord_slab30 + g12 * (c_csf30 - stickiness_csf_spinal_spinal_cord * c_sc30) - g25 * (c_sc30 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab31) <- -kel_spinal_cord * spinal_cord_slab31 + g12 * (c_csf31 - stickiness_csf_spinal_spinal_cord * c_sc31) - g25 * (c_sc31 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab32) <- -kel_spinal_cord * spinal_cord_slab32 + g12 * (c_csf32 - stickiness_csf_spinal_spinal_cord * c_sc32) - g25 * (c_sc32 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab33) <- -kel_spinal_cord * spinal_cord_slab33 + g12 * (c_csf33 - stickiness_csf_spinal_spinal_cord * c_sc33) - g25 * (c_sc33 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab34) <- -kel_spinal_cord * spinal_cord_slab34 + g12 * (c_csf34 - stickiness_csf_spinal_spinal_cord * c_sc34) - g25 * (c_sc34 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab35) <- -kel_spinal_cord * spinal_cord_slab35 + g12 * (c_csf35 - stickiness_csf_spinal_spinal_cord * c_sc35) - g25 * (c_sc35 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab36) <- -kel_spinal_cord * spinal_cord_slab36 + g12 * (c_csf36 - stickiness_csf_spinal_spinal_cord * c_sc36) - g25 * (c_sc36 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab37) <- -kel_spinal_cord * spinal_cord_slab37 + g12 * (c_csf37 - stickiness_csf_spinal_spinal_cord * c_sc37) - g25 * (c_sc37 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab38) <- -kel_spinal_cord * spinal_cord_slab38 + g12 * (c_csf38 - stickiness_csf_spinal_spinal_cord * c_sc38) - g25 * (c_sc38 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab39) <- -kel_spinal_cord * spinal_cord_slab39 + g12 * (c_csf39 - stickiness_csf_spinal_spinal_cord * c_sc39) - g25 * (c_sc39 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab40) <- -kel_spinal_cord * spinal_cord_slab40 + g12 * (c_csf40 - stickiness_csf_spinal_spinal_cord * c_sc40) - g25 * (c_sc40 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab41) <- -kel_spinal_cord * spinal_cord_slab41 + g12 * (c_csf41 - stickiness_csf_spinal_spinal_cord * c_sc41) - g25 * (c_sc41 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab42) <- -kel_spinal_cord * spinal_cord_slab42 + g12 * (c_csf42 - stickiness_csf_spinal_spinal_cord * c_sc42) - g25 * (c_sc42 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab43) <- -kel_spinal_cord * spinal_cord_slab43 + g12 * (c_csf43 - stickiness_csf_spinal_spinal_cord * c_sc43) - g25 * (c_sc43 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab44) <- -kel_spinal_cord * spinal_cord_slab44 + g12 * (c_csf44 - stickiness_csf_spinal_spinal_cord * c_sc44) - g25 * (c_sc44 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab45) <- -kel_spinal_cord * spinal_cord_slab45 + g12 * (c_csf45 - stickiness_csf_spinal_spinal_cord * c_sc45) - g25 * (c_sc45 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab46) <- -kel_spinal_cord * spinal_cord_slab46 + g12 * (c_csf46 - stickiness_csf_spinal_spinal_cord * c_sc46) - g25 * (c_sc46 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab47) <- -kel_spinal_cord * spinal_cord_slab47 + g12 * (c_csf47 - stickiness_csf_spinal_spinal_cord * c_sc47) - g25 * (c_sc47 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab48) <- -kel_spinal_cord * spinal_cord_slab48 + g12 * (c_csf48 - stickiness_csf_spinal_spinal_cord * c_sc48) - g25 * (c_sc48 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab49) <- -kel_spinal_cord * spinal_cord_slab49 + g12 * (c_csf49 - stickiness_csf_spinal_spinal_cord * c_sc49) - g25 * (c_sc49 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab50) <- -kel_spinal_cord * spinal_cord_slab50 + g12 * (c_csf50 - stickiness_csf_spinal_spinal_cord * c_sc50) - g25 * (c_sc50 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab51) <- -kel_spinal_cord * spinal_cord_slab51 + g12 * (c_csf51 - stickiness_csf_spinal_spinal_cord * c_sc51) - g25 * (c_sc51 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab52) <- -kel_spinal_cord * spinal_cord_slab52 + g12 * (c_csf52 - stickiness_csf_spinal_spinal_cord * c_sc52) - g25 * (c_sc52 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab53) <- -kel_spinal_cord * spinal_cord_slab53 + g12 * (c_csf53 - stickiness_csf_spinal_spinal_cord * c_sc53) - g25 * (c_sc53 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab54) <- -kel_spinal_cord * spinal_cord_slab54 + g12 * (c_csf54 - stickiness_csf_spinal_spinal_cord * c_sc54) - g25 * (c_sc54 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab55) <- -kel_spinal_cord * spinal_cord_slab55 + g12 * (c_csf55 - stickiness_csf_spinal_spinal_cord * c_sc55) - g25 * (c_sc55 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab56) <- -kel_spinal_cord * spinal_cord_slab56 + g12 * (c_csf56 - stickiness_csf_spinal_spinal_cord * c_sc56) - g25 * (c_sc56 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab57) <- -kel_spinal_cord * spinal_cord_slab57 + g12 * (c_csf57 - stickiness_csf_spinal_spinal_cord * c_sc57) - g25 * (c_sc57 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab58) <- -kel_spinal_cord * spinal_cord_slab58 + g12 * (c_csf58 - stickiness_csf_spinal_spinal_cord * c_sc58) - g25 * (c_sc58 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab59) <- -kel_spinal_cord * spinal_cord_slab59 + g12 * (c_csf59 - stickiness_csf_spinal_spinal_cord * c_sc59) - g25 * (c_sc59 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab60) <- -kel_spinal_cord * spinal_cord_slab60 + g12 * (c_csf60 - stickiness_csf_spinal_spinal_cord * c_sc60) - g25 * (c_sc60 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab61) <- -kel_spinal_cord * spinal_cord_slab61 + g12 * (c_csf61 - stickiness_csf_spinal_spinal_cord * c_sc61) - g25 * (c_sc61 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab62) <- -kel_spinal_cord * spinal_cord_slab62 + g12 * (c_csf62 - stickiness_csf_spinal_spinal_cord * c_sc62) - g25 * (c_sc62 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab63) <- -kel_spinal_cord * spinal_cord_slab63 + g12 * (c_csf63 - stickiness_csf_spinal_spinal_cord * c_sc63) - g25 * (c_sc63 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab64) <- -kel_spinal_cord * spinal_cord_slab64 + g12 * (c_csf64 - stickiness_csf_spinal_spinal_cord * c_sc64) - g25 * (c_sc64 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab65) <- -kel_spinal_cord * spinal_cord_slab65 + g12 * (c_csf65 - stickiness_csf_spinal_spinal_cord * c_sc65) - g25 * (c_sc65 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab66) <- -kel_spinal_cord * spinal_cord_slab66 + g12 * (c_csf66 - stickiness_csf_spinal_spinal_cord * c_sc66) - g25 * (c_sc66 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab67) <- -kel_spinal_cord * spinal_cord_slab67 + g12 * (c_csf67 - stickiness_csf_spinal_spinal_cord * c_sc67) - g25 * (c_sc67 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab68) <- -kel_spinal_cord * spinal_cord_slab68 + g12 * (c_csf68 - stickiness_csf_spinal_spinal_cord * c_sc68) - g25 * (c_sc68 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab69) <- -kel_spinal_cord * spinal_cord_slab69 + g12 * (c_csf69 - stickiness_csf_spinal_spinal_cord * c_sc69) - g25 * (c_sc69 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab70) <- -kel_spinal_cord * spinal_cord_slab70 + g12 * (c_csf70 - stickiness_csf_spinal_spinal_cord * c_sc70) - g25 * (c_sc70 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab71) <- -kel_spinal_cord * spinal_cord_slab71 + g12 * (c_csf71 - stickiness_csf_spinal_spinal_cord * c_sc71) - g25 * (c_sc71 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab72) <- -kel_spinal_cord * spinal_cord_slab72 + g12 * (c_csf72 - stickiness_csf_spinal_spinal_cord * c_sc72) - g25 * (c_sc72 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab73) <- -kel_spinal_cord * spinal_cord_slab73 + g12 * (c_csf73 - stickiness_csf_spinal_spinal_cord * c_sc73) - g25 * (c_sc73 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab74) <- -kel_spinal_cord * spinal_cord_slab74 + g12 * (c_csf74 - stickiness_csf_spinal_spinal_cord * c_sc74) - g25 * (c_sc74 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab75) <- -kel_spinal_cord * spinal_cord_slab75 + g12 * (c_csf75 - stickiness_csf_spinal_spinal_cord * c_sc75) - g25 * (c_sc75 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab76) <- -kel_spinal_cord * spinal_cord_slab76 + g12 * (c_csf76 - stickiness_csf_spinal_spinal_cord * c_sc76) - g25 * (c_sc76 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab77) <- -kel_spinal_cord * spinal_cord_slab77 + g12 * (c_csf77 - stickiness_csf_spinal_spinal_cord * c_sc77) - g25 * (c_sc77 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab78) <- -kel_spinal_cord * spinal_cord_slab78 + g12 * (c_csf78 - stickiness_csf_spinal_spinal_cord * c_sc78) - g25 * (c_sc78 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab79) <- -kel_spinal_cord * spinal_cord_slab79 + g12 * (c_csf79 - stickiness_csf_spinal_spinal_cord * c_sc79) - g25 * (c_sc79 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab80) <- -kel_spinal_cord * spinal_cord_slab80 + g12 * (c_csf80 - stickiness_csf_spinal_spinal_cord * c_sc80) - g25 * (c_sc80 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab81) <- -kel_spinal_cord * spinal_cord_slab81 + g12 * (c_csf81 - stickiness_csf_spinal_spinal_cord * c_sc81) - g25 * (c_sc81 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab82) <- -kel_spinal_cord * spinal_cord_slab82 + g12 * (c_csf82 - stickiness_csf_spinal_spinal_cord * c_sc82) - g25 * (c_sc82 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab83) <- -kel_spinal_cord * spinal_cord_slab83 + g12 * (c_csf83 - stickiness_csf_spinal_spinal_cord * c_sc83) - g25 * (c_sc83 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab84) <- -kel_spinal_cord * spinal_cord_slab84 + g12 * (c_csf84 - stickiness_csf_spinal_spinal_cord * c_sc84) - g25 * (c_sc84 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab85) <- -kel_spinal_cord * spinal_cord_slab85 + g12 * (c_csf85 - stickiness_csf_spinal_spinal_cord * c_sc85) - g25 * (c_sc85 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab86) <- -kel_spinal_cord * spinal_cord_slab86 + g12 * (c_csf86 - stickiness_csf_spinal_spinal_cord * c_sc86) - g25 * (c_sc86 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab87) <- -kel_spinal_cord * spinal_cord_slab87 + g12 * (c_csf87 - stickiness_csf_spinal_spinal_cord * c_sc87) - g25 * (c_sc87 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab88) <- -kel_spinal_cord * spinal_cord_slab88 + g12 * (c_csf88 - stickiness_csf_spinal_spinal_cord * c_sc88) - g25 * (c_sc88 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab89) <- -kel_spinal_cord * spinal_cord_slab89 + g12 * (c_csf89 - stickiness_csf_spinal_spinal_cord * c_sc89) - g25 * (c_sc89 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab90) <- -kel_spinal_cord * spinal_cord_slab90 + g12 * (c_csf90 - stickiness_csf_spinal_spinal_cord * c_sc90) - g25 * (c_sc90 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab91) <- -kel_spinal_cord * spinal_cord_slab91 + g12 * (c_csf91 - stickiness_csf_spinal_spinal_cord * c_sc91) - g25 * (c_sc91 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab92) <- -kel_spinal_cord * spinal_cord_slab92 + g12 * (c_csf92 - stickiness_csf_spinal_spinal_cord * c_sc92) - g25 * (c_sc92 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab93) <- -kel_spinal_cord * spinal_cord_slab93 + g12 * (c_csf93 - stickiness_csf_spinal_spinal_cord * c_sc93) - g25 * (c_sc93 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab94) <- -kel_spinal_cord * spinal_cord_slab94 + g12 * (c_csf94 - stickiness_csf_spinal_spinal_cord * c_sc94) - g25 * (c_sc94 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab95) <- -kel_spinal_cord * spinal_cord_slab95 + g12 * (c_csf95 - stickiness_csf_spinal_spinal_cord * c_sc95) - g25 * (c_sc95 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab96) <- -kel_spinal_cord * spinal_cord_slab96 + g12 * (c_csf96 - stickiness_csf_spinal_spinal_cord * c_sc96) - g25 * (c_sc96 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab97) <- -kel_spinal_cord * spinal_cord_slab97 + g12 * (c_csf97 - stickiness_csf_spinal_spinal_cord * c_sc97) - g25 * (c_sc97 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab98) <- -kel_spinal_cord * spinal_cord_slab98 + g12 * (c_csf98 - stickiness_csf_spinal_spinal_cord * c_sc98) - g25 * (c_sc98 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab99) <- -kel_spinal_cord * spinal_cord_slab99 + g12 * (c_csf99 - stickiness_csf_spinal_spinal_cord * c_sc99) - g25 * (c_sc99 - stickiness_spinal_cord_blood * cblood)
    d/dt(spinal_cord_slab100) <- -kel_spinal_cord * spinal_cord_slab100 + g12 * (c_csf100 - stickiness_csf_spinal_spinal_cord * c_sc100) - g25 * (c_sc100 - stickiness_spinal_cord_blood * cblood)

    # Fluxes from the spatial chains into blood (sum over cells)
    sum_csf <- c_csf1 + c_csf2 + c_csf3 + c_csf4 + c_csf5
    sum_csf <- sum_csf + c_csf6 + c_csf7 + c_csf8 + c_csf9 + c_csf10
    sum_csf <- sum_csf + c_csf11 + c_csf12 + c_csf13 + c_csf14 + c_csf15
    sum_csf <- sum_csf + c_csf16 + c_csf17 + c_csf18 + c_csf19 + c_csf20
    sum_csf <- sum_csf + c_csf21 + c_csf22 + c_csf23 + c_csf24 + c_csf25
    sum_csf <- sum_csf + c_csf26 + c_csf27 + c_csf28 + c_csf29 + c_csf30
    sum_csf <- sum_csf + c_csf31 + c_csf32 + c_csf33 + c_csf34 + c_csf35
    sum_csf <- sum_csf + c_csf36 + c_csf37 + c_csf38 + c_csf39 + c_csf40
    sum_csf <- sum_csf + c_csf41 + c_csf42 + c_csf43 + c_csf44 + c_csf45
    sum_csf <- sum_csf + c_csf46 + c_csf47 + c_csf48 + c_csf49 + c_csf50
    sum_csf <- sum_csf + c_csf51 + c_csf52 + c_csf53 + c_csf54 + c_csf55
    sum_csf <- sum_csf + c_csf56 + c_csf57 + c_csf58 + c_csf59 + c_csf60
    sum_csf <- sum_csf + c_csf61 + c_csf62 + c_csf63 + c_csf64 + c_csf65
    sum_csf <- sum_csf + c_csf66 + c_csf67 + c_csf68 + c_csf69 + c_csf70
    sum_csf <- sum_csf + c_csf71 + c_csf72 + c_csf73 + c_csf74 + c_csf75
    sum_csf <- sum_csf + c_csf76 + c_csf77 + c_csf78 + c_csf79 + c_csf80
    sum_csf <- sum_csf + c_csf81 + c_csf82 + c_csf83 + c_csf84 + c_csf85
    sum_csf <- sum_csf + c_csf86 + c_csf87 + c_csf88 + c_csf89 + c_csf90
    sum_csf <- sum_csf + c_csf91 + c_csf92 + c_csf93 + c_csf94 + c_csf95
    sum_csf <- sum_csf + c_csf96 + c_csf97 + c_csf98 + c_csf99 + c_csf100
    sum_sc <- c_sc1 + c_sc2 + c_sc3 + c_sc4 + c_sc5
    sum_sc <- sum_sc + c_sc6 + c_sc7 + c_sc8 + c_sc9 + c_sc10
    sum_sc <- sum_sc + c_sc11 + c_sc12 + c_sc13 + c_sc14 + c_sc15
    sum_sc <- sum_sc + c_sc16 + c_sc17 + c_sc18 + c_sc19 + c_sc20
    sum_sc <- sum_sc + c_sc21 + c_sc22 + c_sc23 + c_sc24 + c_sc25
    sum_sc <- sum_sc + c_sc26 + c_sc27 + c_sc28 + c_sc29 + c_sc30
    sum_sc <- sum_sc + c_sc31 + c_sc32 + c_sc33 + c_sc34 + c_sc35
    sum_sc <- sum_sc + c_sc36 + c_sc37 + c_sc38 + c_sc39 + c_sc40
    sum_sc <- sum_sc + c_sc41 + c_sc42 + c_sc43 + c_sc44 + c_sc45
    sum_sc <- sum_sc + c_sc46 + c_sc47 + c_sc48 + c_sc49 + c_sc50
    sum_sc <- sum_sc + c_sc51 + c_sc52 + c_sc53 + c_sc54 + c_sc55
    sum_sc <- sum_sc + c_sc56 + c_sc57 + c_sc58 + c_sc59 + c_sc60
    sum_sc <- sum_sc + c_sc61 + c_sc62 + c_sc63 + c_sc64 + c_sc65
    sum_sc <- sum_sc + c_sc66 + c_sc67 + c_sc68 + c_sc69 + c_sc70
    sum_sc <- sum_sc + c_sc71 + c_sc72 + c_sc73 + c_sc74 + c_sc75
    sum_sc <- sum_sc + c_sc76 + c_sc77 + c_sc78 + c_sc79 + c_sc80
    sum_sc <- sum_sc + c_sc81 + c_sc82 + c_sc83 + c_sc84 + c_sc85
    sum_sc <- sum_sc + c_sc86 + c_sc87 + c_sc88 + c_sc89 + c_sc90
    sum_sc <- sum_sc + c_sc91 + c_sc92 + c_sc93 + c_sc94 + c_sc95
    sum_sc <- sum_sc + c_sc96 + c_sc97 + c_sc98 + c_sc99 + c_sc100
    m15 <- g15 * (sum_csf - ncell * stickiness_csf_spinal_blood * cblood)
    m25 <- g25 * (sum_sc - ncell * stickiness_spinal_cord_blood * cblood)
    m34 <- mass_transfer_csf_cranial_brain * (cbrain_csf - stickiness_csf_cranial_brain * cbrain)
    m45 <- mass_transfer_brain_blood * (stickiness_brain_blood * cbrain - cblood)
    m56 <- mass_transfer_blood_peripheral * (cblood - stickiness_blood_peripheral * cperiph)

    d/dt(depot) <- -rdrug
    d/dt(infusate_volume) <- -qinf
    # Cranial CSF (Eq. 4), brain (Eq. 5), blood (Eq. 6), peripheral (Eq. 7)
    d/dt(brain_csf) <- -kel_brain_csf * brain_csf + m13 + qn * cw100 * c_csf100 - m34
    d/dt(brain) <- -kel_brain * brain + m34 - m45
    d/dt(central) <- -kel_central * central + m15 + m25 + m45 - m56
    d/dt(peripheral1) <- -kel_peripheral1 * peripheral1 + m56

    # Outputs (ng/mL = 1e6 * mg/mL)
    Cc <- 1e6 * cblood
    Cbrain_csf <- 1e6 * cbrain_csf
    Cbrain <- 1e6 * cbrain
    # Brain sub-regions (Eq. 8): C_i = phi_i * V4 * C4 / V_i
    Cbrain_pons <- f_brain_amount_pons * v_brain / v_brain_pons * Cbrain
    Cbrain_hippocampus <- f_brain_amount_hippocampus * v_brain / v_brain_hippocampus * Cbrain
    Cbrain_cerebellum <- f_brain_amount_cerebellum * v_brain / v_brain_cerebellum * Cbrain
    Cbrain_cortex <- phi_cort * v_brain / v_brain_cortex * Cbrain
    # Segment means over equal thirds of the neuraxis (cells 1-33, 34-67, 68-100)
    s_csf_lumbar <- c_csf1 + c_csf2 + c_csf3 + c_csf4 + c_csf5
    s_csf_lumbar <- s_csf_lumbar + c_csf6 + c_csf7 + c_csf8 + c_csf9 + c_csf10
    s_csf_lumbar <- s_csf_lumbar + c_csf11 + c_csf12 + c_csf13 + c_csf14 + c_csf15
    s_csf_lumbar <- s_csf_lumbar + c_csf16 + c_csf17 + c_csf18 + c_csf19 + c_csf20
    s_csf_lumbar <- s_csf_lumbar + c_csf21 + c_csf22 + c_csf23 + c_csf24 + c_csf25
    s_csf_lumbar <- s_csf_lumbar + c_csf26 + c_csf27 + c_csf28 + c_csf29 + c_csf30
    s_csf_lumbar <- s_csf_lumbar + c_csf31 + c_csf32 + c_csf33
    s_sc_lumbar <- c_sc1 + c_sc2 + c_sc3 + c_sc4 + c_sc5
    s_sc_lumbar <- s_sc_lumbar + c_sc6 + c_sc7 + c_sc8 + c_sc9 + c_sc10
    s_sc_lumbar <- s_sc_lumbar + c_sc11 + c_sc12 + c_sc13 + c_sc14 + c_sc15
    s_sc_lumbar <- s_sc_lumbar + c_sc16 + c_sc17 + c_sc18 + c_sc19 + c_sc20
    s_sc_lumbar <- s_sc_lumbar + c_sc21 + c_sc22 + c_sc23 + c_sc24 + c_sc25
    s_sc_lumbar <- s_sc_lumbar + c_sc26 + c_sc27 + c_sc28 + c_sc29 + c_sc30
    s_sc_lumbar <- s_sc_lumbar + c_sc31 + c_sc32 + c_sc33
    s_csf_thoracic <- c_csf34 + c_csf35 + c_csf36 + c_csf37 + c_csf38
    s_csf_thoracic <- s_csf_thoracic + c_csf39 + c_csf40 + c_csf41 + c_csf42 + c_csf43
    s_csf_thoracic <- s_csf_thoracic + c_csf44 + c_csf45 + c_csf46 + c_csf47 + c_csf48
    s_csf_thoracic <- s_csf_thoracic + c_csf49 + c_csf50 + c_csf51 + c_csf52 + c_csf53
    s_csf_thoracic <- s_csf_thoracic + c_csf54 + c_csf55 + c_csf56 + c_csf57 + c_csf58
    s_csf_thoracic <- s_csf_thoracic + c_csf59 + c_csf60 + c_csf61 + c_csf62 + c_csf63
    s_csf_thoracic <- s_csf_thoracic + c_csf64 + c_csf65 + c_csf66 + c_csf67
    s_sc_thoracic <- c_sc34 + c_sc35 + c_sc36 + c_sc37 + c_sc38
    s_sc_thoracic <- s_sc_thoracic + c_sc39 + c_sc40 + c_sc41 + c_sc42 + c_sc43
    s_sc_thoracic <- s_sc_thoracic + c_sc44 + c_sc45 + c_sc46 + c_sc47 + c_sc48
    s_sc_thoracic <- s_sc_thoracic + c_sc49 + c_sc50 + c_sc51 + c_sc52 + c_sc53
    s_sc_thoracic <- s_sc_thoracic + c_sc54 + c_sc55 + c_sc56 + c_sc57 + c_sc58
    s_sc_thoracic <- s_sc_thoracic + c_sc59 + c_sc60 + c_sc61 + c_sc62 + c_sc63
    s_sc_thoracic <- s_sc_thoracic + c_sc64 + c_sc65 + c_sc66 + c_sc67
    s_csf_cervical <- c_csf68 + c_csf69 + c_csf70 + c_csf71 + c_csf72
    s_csf_cervical <- s_csf_cervical + c_csf73 + c_csf74 + c_csf75 + c_csf76 + c_csf77
    s_csf_cervical <- s_csf_cervical + c_csf78 + c_csf79 + c_csf80 + c_csf81 + c_csf82
    s_csf_cervical <- s_csf_cervical + c_csf83 + c_csf84 + c_csf85 + c_csf86 + c_csf87
    s_csf_cervical <- s_csf_cervical + c_csf88 + c_csf89 + c_csf90 + c_csf91 + c_csf92
    s_csf_cervical <- s_csf_cervical + c_csf93 + c_csf94 + c_csf95 + c_csf96 + c_csf97
    s_csf_cervical <- s_csf_cervical + c_csf98 + c_csf99 + c_csf100
    s_sc_cervical <- c_sc68 + c_sc69 + c_sc70 + c_sc71 + c_sc72
    s_sc_cervical <- s_sc_cervical + c_sc73 + c_sc74 + c_sc75 + c_sc76 + c_sc77
    s_sc_cervical <- s_sc_cervical + c_sc78 + c_sc79 + c_sc80 + c_sc81 + c_sc82
    s_sc_cervical <- s_sc_cervical + c_sc83 + c_sc84 + c_sc85 + c_sc86 + c_sc87
    s_sc_cervical <- s_sc_cervical + c_sc88 + c_sc89 + c_sc90 + c_sc91 + c_sc92
    s_sc_cervical <- s_sc_cervical + c_sc93 + c_sc94 + c_sc95 + c_sc96 + c_sc97
    s_sc_cervical <- s_sc_cervical + c_sc98 + c_sc99 + c_sc100
    Ccsf_lumbar <- 1e6 * s_csf_lumbar / 33
    Ccsf_thoracic <- 1e6 * s_csf_thoracic / 34
    Ccsf_cervical <- 1e6 * s_csf_cervical / 33
    Cspinal_cord_lumbar <- 1e6 * s_sc_lumbar / 33
    Cspinal_cord_thoracic <- 1e6 * s_sc_thoracic / 34
    Cspinal_cord_cervical <- 1e6 * s_sc_cervical / 33
  })
}
