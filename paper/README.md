# Final report

`main.tex` is the complete research report. Build with:

```bash
cd paper
latexmk -pdf main.tex
```

Requires a TeX distribution with `biblatex` + `biber` (APA style).

## Single source of truth

Tables are `\input` from `../output/tables/` and figures are read from
`../output/figures/` and `../C802/`. Estimates quoted in the text are
written as `\res{key}` and defined in `../output/tables/numbers.tex`, so re-running the pipeline updates
them too. Descriptive statistics of the raw data (Section 3) are typed by hand:

```bash
python3 ../scripts/build_panel.py    # rebuild the panel (313 x 36)
python3 ../scripts/run_specs.py      # estimate M1-M10, B1/B4/B8  -> ../output/results/
python3 ../scripts/make_outputs.py   # tables + figures -> ../output/{tables,figures}/
cd paper && latexmk -pdf main.tex
```

`reference.bib` extends the original proposal bibliography with the
methodological and data-source references added for the final report
(29 entries; every entry is cited).

## Documentation of data decisions

`../report.md` records every data decision, including the ones that were
rejected and why. The paper itself does not cite it.
