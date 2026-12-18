# Stationary segregation at partial dephasing

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST). Equal contributions (50% each) as problem proposers. 18 December 2026.

Does one effective height bias predict the entire occupation law in a long, closed column containing two sizes of particle? Our [eight-page note](proof.pdf) poses this question for one pass per period in [Trewhela's automaton](https://arxiv.org/pdf/2606.20921v2). The complete-dephasing law belongs to the source. We ask about partial dephasing, fixed composition, a microscopic segregation rate proportional to inverse column length, and convergence in total variation. We do not ascribe quantum coherence to real grains.

![Response coefficient and finite-size effects](tilt.png)

**Partial results for review.** We bound the full trace distance to the occupation diagonal, derive a necessary tilt coefficient, bound limiting profile slopes and identify the full-state linear response up to vanishing trace-norm error. No unconditional total variation limit of the diagonal is claimed for positive macroscopic drive.

## Reproduction

Run from this directory with Python 3.12.3. The two enclosure programs use python-flint 0.9.0 (Arb/Acb); floating comparisons use NumPy 2.5.5 and the illustration also uses Matplotlib 3.11.2. Leave assertions enabled. A single BLAS thread suffices.

~~~sh
python3 -B bulk.py
python3 -B finite.py
OPENBLAS_NUM_THREADS=1 python3 -B response.py
OPENBLAS_NUM_THREADS=1 python3 -B column.py
OPENBLAS_NUM_THREADS=1 python3 -B figure.py
~~~

| Program | Scope |
|:--|:--|
| [bulk.py](bulk.py) · [bounds](bulk.out) | Interval recursion (7)–(8), 128 half-steps and a geometric tail. Also checks that two layers cannot verify the positive-retention brackets. |
| [finite.py](finite.py) · [bounds](finite.out) | Direct channel action on matrix units, complex-ball solve on two and four sites, then total variation from (1). The two small sizes are enough to test monotonicity, not convergence. |
| [response.py](response.py) · [checks](response.out) | Full superoperator derivative vs one-particle response followed by a fermionic lift. Both are scaled by sector dimension and differentiated in the jump probability. Reversing the complex orientation gives a detectable error. |
| [column.py](column.py) · [runs](column.out) | Direct finite-bias iteration with residuals. TV uses (1); trace uses half the full trace norm. The other comparisons use the linearized tilt and the complete-dephasing comparator, respectively. |
| [figure.py](figure.py) | Floating illustration. Right panel: half the difference of response diagonals two sites apart. |

For the enclosures the exchange cosine and sine are 4/5 and 3/5, the small-particle phase factor is (3+4i)/5, and the retention d is 0, 0.5, 0.7 or 0.9. The nonzero-drive tests use half filling and $\lambda=1$. Retention zero is a control. The programs check the listed instances, not arbitrary user input. For other angles one must supply validated enclosures with consistent sine and cosine and a unit phase. A proof or disproof of the large-column statement needs a separate argument; see section 8.

Rebuild the [proof source](proof.md) with [layout](layout.tex), Pandoc and a TeX installation including the listed packages, for example:

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
~~~

[Research record](log.md) · [23 selected redacted tool events](trace.jsonl). OpenAI Codex (gpt-6.3-astra xhigh) assisted the research, implementation and writing.

Original text, data and figure: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Cited papers remain under their own terms.
