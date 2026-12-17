# PC-90235 · Two lower bounds for the coupled triangles

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90235) · [Proof PDF](proof.pdf) · [Proof source and references](submission/proof.md) · [Work log](log.md) · [Technical excerpts](trace/actions.jsonl)

For every admissible history with finite Gaussian cost, the Gaussian action exceeds 7π²/12 and the difference of the two costs exceeds 0.501789. These give non-strict lower bounds on the Gaussian infimum and on the difference of infima. A weighted ball of all site histories isolates a pair of contacts at low cost. The other cases of the gap theorem follow by averaging on the contacts. We do not give either requested width-0.10 bracket.

## Reproduction

Expert review; no official checking program. From this directory with Python 3.12.3 (standard library, assertions enabled):

```sh
python3 -IBS submission/certify.py
python3 -IBS submission/gap.py
```

These are the exact arithmetic parts of Sections 3, 5 and 6. The first checks the kernel bounds and covers the amplitude region recursively. The second checks the tangent and Jensen estimates. Neither checks the analytic reductions. Optional independent numerical diagnostics (tested with NumPy 2.5.5):

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -IB submission/diagnostics.py
```

[Outputs](check_output.txt). The negative grid margin at delta 0.19 is intentional: our sufficient conditions fail there. It does not refute a stronger bound.

Rebuild using Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, coding, verification and writing. Text and data: CC BY 4.0. Code: Apache-2.0. External sources retain their terms.
