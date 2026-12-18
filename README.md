# PC-90293 | Quantum state exchange by polynomial majorants

[Paper](proof.pdf) · [Source and references](submission/proof.md) · [Work log](log.md) · [UTC technical excerpts](trace/actions.jsonl)

**Claim for review:** a general regularization in the sense requested in [#2866](https://github.com/OpenRSI-Foundation/physics-commons/issues/2866). Equation (3) uses only the ordered reduced density matrix, positive matrix inequalities, polynomial curvature and scalar limits. Each finite upper test has no protocols or communication rounds among its variables. The proof constructs achievable lower approximants separately, and accounts for unbounded borrowed and returned Bell pairs without multiplying error by the borrowed dimension.

This is not a single-letter or efficient formula. The convergence guarantee for the finite algebraic brackets is for fixed block size and fixed resource ranks. We do not give a computable stopping rule for the outer limits. Section 7 evaluates the coherent flag family including Lee et al. Eq. (39); Section 6 checks classical and other special cases.

## Checks

This is an expert-review problem. There is no official program. Python 3.12.3 and NumPy 2.5.5 were used for independent diagnostics:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B submission/check.py
```

See [check_output.txt](check_output.txt). Tests compare direct purifications with the matrix formula, reject the wrong conjugation, test singular filters, classical inequalities, uniform finite examples and independent Schmidt spectra. They do not implement quantifier elimination or certify the asymptotic theorem.

Rebuild the paper with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal solver contributions, 50% each: supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, diagnostics and writing. Original text and data CC BY 4.0, code Apache-2.0.
