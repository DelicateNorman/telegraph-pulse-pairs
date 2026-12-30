# Can two dwell times suffice for a noisy qubit?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions.

[Read the note](proof.pdf) or see [the source](proof.md). The open question is (1). Theorems 1 and 2 are analytical. Theorems 3 and 4 use the two interval checks below. The [audit](audit.md) separates the claims and supporting evidence.

![Two weighted norm envelopes with distinct maximizing dwell times](envelopes.png)

## Reproduction

Tested with Python 3.12.3. From this directory use

```sh
python -m pip install python-flint==0.9.0 mpmath==1.3.0 numpy==2.5.5 scipy==1.18.1 matplotlib==3.11.2
export OPENBLAS_NUM_THREADS=1
python -B verify.py
python -B boxes.py
python -B audit.py
python -B search.py
python -B plot.py
```

The first two checks require only python-flint. The third also uses mpmath. The fourth uses NumPy and SciPy. The plot uses Matplotlib, NumPy, SciPy and the verifier.

| Program | Purpose | Recorded result |
|---|---|---|
| [verify.py](verify.py) | Certify all periods for four pairs of fixed times at their induced reference parameters | [390 subdivisions accepted and 12 mutations rejected](verified.txt) |
| [boxes.py](boxes.py) | Enclose stationary times for four small rectangles of prescribed parameters and certify all periods there | [430 subdivisions accepted and four oversized rectangles rejected](boxes.txt) |
| [audit.py](audit.py) | Rebuild the unsymmetrized generators and check all eight examples and four quadratures at two precisions | [Numerical comparisons](audited.txt) |
| [search.py](search.py) | Try longer periods with seeded local optimization | [Numerical search](searched.txt) |
| [plot.py](plot.py) | Plot singular values by generalized eigenvalue computations | [Envelopes](envelopes.png) |

The first two programs check strict inequalities with ball arithmetic, aborting if they cannot be certified. A rejection means the specified test did not certify the input. Numerical search values may vary slightly with libraries.

To typeset the note with Pandoc and TeX Live, run

```sh
pandoc proof.md -o note.tex -s -H layout.tex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
pdflatex note.tex
pdflatex note.tex
```

[Development excerpts](development.jsonl) are selected timestamped technical inputs from code and draft preparation. Early experiments and drafts may differ from the final note and programs.
