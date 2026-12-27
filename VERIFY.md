# Verifying Five late heat readings on a three-torus

**Version 1.0.0 · 27 December 2026**

All commands run in the unzipped folder with Python 3.11 (tested with 3.11.9). Use `-I -B` as shown and do not disable assertions: the checks are assertions, and `replay.py` refuses to run under `python -O`.

## 1. Main check (standard library only)

```text
python -I -B replay.py
```

Expected output, in about a second:

```text
Verified 8 files
three_finite.py PASS
A1 lower integers 1379949347479201233708768 1379950092361322368787790
A2 lower integers 1409164954272579792889336 1409165798952205008066231
B1 lower integers 1435369902383516753919207 1435370701158657581409561
B2 lower integers 1465981021343300389884444 1465981927961062118780796
PASS all eight endpoint brackets
```

`replay.py` first compares eight files with the digests in `SHA256.json` (paper.tex, paper.pdf, Five_readings.html, README.md, notes/THREE_FINITE.md, the two checkers and itself) and stops on any mismatch. The file `SHA256SUMS` lists every file of the package except itself, in the format read by `sha256sum -c SHA256SUMS`; `SHA256.json` is the shorter list that `replay.py` reads. It then runs the checker `verify/three_finite.py`, which checks the first six sign pairs, the inverse matrices and rate estimates, the integer tail inequality, the interval self-map, contraction and derivative signs, and prints the eight endpoint brackets. Finally it checks that the same eight integers appear in the paper source, in the equation reference and in the interactive guide. Each line gives the lower integers N of the left and right endpoints of one interval: the endpoint lies between N·10⁻²⁶ and (N+1)·10⁻²⁶ in the variable x = exp(−T). A1 and A2 are the two intervals of the schedule with derivatives (list A), B1 and B2 those of the five distinct times (list B).

The checker can also be run alone, as described on page 28 of the paper:

```text
python -I -B verify/three_finite.py
```

## 2. Optional second checker (python-flint 0.9.0)

The second checker `verify/three_second.py` uses a different elimination, derivative enclosures in Arb ball arithmetic at 300 bits and a different library. It needs python-flint 0.9.0, which is not included in this package. One way to install it:

```text
python -m pip install python-flint==0.9.0
```

Then:

```text
python -I -B replay.py --both
```

The output has one more line after `three_finite.py PASS`:

```text
three_second.py PASS alternative map, direct linear solves and eight endpoints
```

and `replay.py` checks that the second checker's eight edges and its offsets agree with the first checker and with the guide. On systems that block unsigned binary modules, python-flint may not load; the main check above does not need it.

## 3. What the programs do not check

Both checkers start from the same analytic reductions: the Fourier expansion of the heat kernel, the reduction to the first six sign pairs, and the analytic tail bounds. These are proved in the paper and are not verified by either program. The classification theorems and the width calculation are proved by hand. The interactive guide is an illustration; its plotted polynomial avoids subtracting nearly equal signals, and its rigorous error is stated in the paper.

The printed endpoints are brackets. A start inside a bracket may need more precision; the exact boundary starts succeed.

## 4. Rebuilding the PDF

The PDF was built from `paper.tex` with Tectonic 0.17.0 (standard LaTeX packages only). Rebuilding is optional; a different TeX installation may give a PDF with different bytes but the same content.

## 5. Reproduction and internal review

On the files of this version the main check passed on Windows (Python 3.11.9) and on Linux under WSL (Python 3.12.16), and `--both` passed on Windows with python-flint 0.9.0. The review was internal and AI-assisted. Two internal readers each derived every proof by hand. One of them also computed the eight endpoints with separate interval code that follows a different method from both checkers here, and found the same eight integers. A third member reproduced every command from a clean copy. The refereed text was draft 0.1. This version differs from it by the edition marks, by three corrections of a constant or a word found in review (pages 22, 26 and 28), none of which changes a result, and by an author's pass for readability: terms are defined at first use, page 5 gives a plan of the proofs, several steps are worded more fully, and the references carry full data on page 29. A second reader checked every changed sentence that belongs to a statement or a proof. There is no independent human referee report.
