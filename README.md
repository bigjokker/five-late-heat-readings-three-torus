# Five late heat readings on a three-torus

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25700848.svg)](https://doi.org/10.5281/zenodo.25700848)

**bigjokker · Version 1.0.0 · 27 December 2026**

[Read the paper](paper.pdf) · [Verify](VERIFY.md) · [Interactive guide](Five_readings.html) · [TeX source](paper.tex) · [Equation reference](notes/THREE_FINITE.md) · [Licenses](LICENSE.md)

The heat kernel on a known flat torus depends on the displacement between its two arguments. How many readings of it, taken late in time, recover that displacement up to sign? For a generic three-torus four readings always leave some ambiguity, and any six suffice once the first time is large enough. Five readings suffice when the gaps between them stay bounded.

For unrestricted gaps the paper shows that seven short lattice vectors decide whether five readings can fail arbitrarily late, and gives the start time of such failures up to an exponentially small error. At fixed spacings all sufficiently late failures lie in at most two intervals. For one explicit metric the paper certifies all eight endpoints of these intervals for two schedules: five distinct times, and values with time derivatives at two times.

## Open first

- [Paper](paper.pdf): 29 pages. The finite strict tests on the metric are on page 3; the certified endpoints are in the table on page 20.
- [Interactive guide](Five_readings.html): one local HTML file; open it in a recent browser with JavaScript enabled. It makes no network requests. For a quick demonstration choose **Five distinct times** and try **Inside left**, **Between** and **Inside right**: in the middle case the five readings determine every displacement up to simultaneous inversion; in each other case a different pair can agree. The displayed phase coordinates and magnitudes are rounded illustrations of the proof.
- [Equation reference](notes/THREE_FINITE.md): the equations, tail bound and domain reduction behind the standard-library checker. The paper itself gives every needed argument.

## A check by hand

Metric I of the paper has squared frequency Q(i,j,k) = 101i² + 99j² + 98k² − 98ij + 2ik − 97jk. Its six smallest nonzero sign-pair rates are 98, 99, 100, 101, 102 and 105, on the vectors w, v, Y = v + w, u, X = u + v and Z = u + v + w. For example Q(0,1,1) = 99 + 98 − 97 = 100 and Q(1,1,1) = 101 + 99 + 98 − 98 + 2 − 97 = 105.

## Verify

In the unzipped folder, with Python 3.11 and assertions enabled:

```text
python -I -B replay.py
```

It needs only the standard library, takes about a second, and ends with `PASS all eight endpoint brackets`. The optional second, independent checker needs python-flint 0.9.0, which is not included:

```text
python -I -B replay.py --both
```

The [verification guide](VERIFY.md) gives the expected output, the install command for python-flint, what each program checks and what it does not.

## Scope

The analytic classification assumes the finite strict metric tests of the paper and covers the rational examples that satisfy them. It makes no statement for metrics with coincident short rates. The endpoint certificate concerns metric I and the two specified schedules only. The six-reading bound of log 2 concerns every schedule of that length on metric I. The results are about exact readings; they give no tolerance for noisy data.

The theorems are proved in the paper by analytic arguments that can be read without software. The programs check the finite certificate: the integer endpoint brackets, the interval self-map, contraction and derivative signs. They do not check the analytic reductions (the Fourier expansion, the first-six reduction and the tail bounds), which both checkers share. Please cite the title, author and version in [CITATION.cff](CITATION.cff).

The PDF has no structure tags, which may affect screen readers. The TeX source [paper.tex](paper.tex) and these Markdown guides are plain text.

The author used AI assistance in research, proof development, programming, writing and testing. Review was internal and AI-assisted. There is no independent human referee report. The programs are under the MIT License and the paper, TeX source, guide, documentation and metadata under CC BY 4.0 ([LICENSE.md](LICENSE.md)).
