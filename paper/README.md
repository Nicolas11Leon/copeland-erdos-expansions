# Paper

`expansions-copeland-erdos.tex` is the source of the technical paper; `expansions-copeland-erdos.pdf`
is the compiled version. The numbers of the certified expansions are not typed by hand: they are
read from `numbers.tex`, which `make_numbers.py` generates from
`../experiments/results/certify_expansions.json`.

Build (pdfLaTeX):

```bash
python3 paper/make_numbers.py
cd paper && pdflatex expansions-copeland-erdos.tex && pdflatex expansions-copeland-erdos.tex
```
