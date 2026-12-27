# Converting the markdown registers to YAML

Created: 2026-12-27
OBSOLETE WHEN: `inst/references/*.md` are gone and the markdown parsers in
`R/conventions.R`, `R/checkNamingRegisters.R` and `R/checkModelConventions.R`
are deleted.

Run from the package root:

```sh
Rscript data-raw/convert-registers/convert.R   # markdown -> data-raw/registers/*/*.yaml
Rscript data-raw/convert-registers/verify.R    # the equivalence proof
```

`to-markdown.R` regenerates markdown from the YAML. It exists for the proof --
re-reading the regenerated file with the package's own markdown parsers and
comparing against the originals -- not to keep a markdown copy alive.

The conversion is not a transcription: it settles defects the markdown format
caused, and each one is listed in the commit that introduced this directory.
