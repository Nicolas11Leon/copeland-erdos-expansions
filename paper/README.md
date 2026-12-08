# Paper & JOSS Reproducibility

`expansions-copeland-erdos.tex` is the source of the technical paper; `expansions-copeland-erdos.pdf`
is the compiled version. The numbers of the certified expansions are not typed by hand: they are
read from `numbers.tex`, which `make_numbers.py` generates from
`../experiments/results/certify_expansions.json`.

Build technical manuscript (pdfLaTeX):

```bash
python3 paper/make_numbers.py
cd paper && pdflatex expansions-copeland-erdos.tex && pdflatex expansions-copeland-erdos.tex
```

Reproduce JOSS tables, benchmarks, OEIS verification checks, and Figure 1 (`paper.md`):

```bash
PYTHONPATH=src python3 paper/reproduce_joss_table.py --verify
PYTHONPATH=src python3 paper/reproduce_applications.py --verify
PYTHONPATH=src python3 paper/benchmark_comparison.py
PYTHONPATH=src python3 paper/make_joss_figure.py
```
