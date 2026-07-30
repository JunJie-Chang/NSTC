# Final report

`main.tex` is the complete research report. Build with:

```bash
cd paper
latexmk -pdf main.tex
```

Requires a TeX distribution with `biblatex` + `biber` (APA style).

## Single source of truth

Tables are `\input` from `../output/tables/` and figures are read from
`../output/figures/` and `../C802/`. No number in the report is transcribed by
hand, so re-running the analysis pipeline updates the report automatically:

```bash
python3 ../scripts/build_panel.py    # rebuild the panel (313 x 30)
python3 ../scripts/run_specs.py      # estimate M1-M10  -> ../output/results/
python3 ../scripts/make_outputs.py   # tables + figures -> ../output/{tables,figures}/
cd paper && latexmk -pdf main.tex
```

`reference.bib` extends the original proposal bibliography with the
methodological and data-source references added for the final report
(28 entries; every entry is cited).

## Documentation of data decisions

`../report.md` records every data decision, including the ones that were
rejected and why. The report cites it for reproducibility.
