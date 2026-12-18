# PC-90271 · A gap for binary fluxes sharing field lines

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each).

[Problem #2651](https://github.com/OpenRSI-Foundation/physics-commons/issues/2651) · [Six-page proof](proof.pdf) · [Source](submission/proof.md) · [Results](check_output.txt) · [Log](log.md) · [UTC tool excerpts](trace/actions.jsonl)

**Partial result, with an extra hypothesis.** For any choice of a four-element field structure, count the fraction of fluxes x for which the whole field line through x is in the radical. Include x = 0. Above 9/32 this fraction is 19/64, 22/64 or 1. We classify the mixed term and bound the excess in each case. At binary dimensions divisible by four, this gives a gap of at least 3/16 in the limiting ratio for the high-agreement class. At dimensions congruent to two modulo four, the lower bound is additive, of order at least the square root of the total quantum dimension. The original unrestricted liminf remains open.

### Reproduction

Python 3.12.3 standard library, with assertions enabled. No official checker. The proof is analytic.

```sh
python3 -IB submission/check.py
python3 -IB submission/binary.py
```

* [Slices and projective test](submission/check.py) uses powers of a primitive element for multiplication. Checks the 4,096 two-equation systems and all 262,144 mixed tensors in three field coordinates. For each projective point it uses four bits for the possible proportionality constants, intersects the three row tests, then counts points with at least one survivor. Includes counterexamples to smaller cutoffs.
* [Binary test](submission/binary.py) multiplies modulo u² + u + 1 instead. It builds ordinary binary alternating tensors from trace determinants, tests the mixed formula against direct contractions, computes binary nullities and checks the odd-dimensional Pfaffian test on examples. Seeded samples do not establish the general estimates.

Build the paper with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, calculations and drafting. Text and data: CC BY 4.0. Code: Apache-2.0. External sources retain their terms.
