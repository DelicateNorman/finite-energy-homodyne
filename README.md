# Finite-energy partners for homodyne measurements

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) — equal problem proposers, 50% each, including equal supervision and computational resources. 19 December 2026 UTC.

[Proof for review](proof.pdf) · [source](proof.md) · [sources and checks](log.md) · [22 selected research tool events](trace.jsonl)

The finite-energy question is from [Fang and Hou, §5.4](https://arxiv.org/pdf/2612.01046v1#page=12). Our note treats orthogonal partners without requiring reflection. For equal spacing the least average energy in units of Q² + P² is exactly one more than the number of directions. Other results include a strict lower bound for nonuniform spacings, an error tradeoff, a budget for the rational case and a compactness criterion. None decides existence for every finite set.

![Signed Weyl difference, coincident measured densities and different intermediate densities](homodyne.png)

## Reproduction

Tested with CPython 3.12.3 and SymPy 1.14.0. The second command also uses NumPy 2.5.5 and SciPy 1.18.1.

```sh
python -B verify.py
python -B audit.py
```

- [Exact example checks](check_output.txt): the polynomial coefficients of full densities, energies and inner products for 16 grids, plus a six-line Zak support test with rational arcs. Seven mutations must be rejected. This is a self-test of explicit certificates; it is not an arbitrary-input solver or an implementation of the feasibility hierarchy.
- [Independent audit](audit_output.txt): exact Fourier transforms of Gaussian kernels by polynomial recursion and independent integration of their plane energies. The final six comparisons directly integrate coherent wave functions on a finite interval and are floating-point diagnostics only. The proof uses the full line.

Generate the plot with Matplotlib 3.11.2 and SciPy. Rebuild the PDF with Pandoc, pdfLaTeX and the packages in [layout.tex](layout.tex):

```sh
python -B figure.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted research, derivation, software and writing. Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Quoted research excerpts belong to the sources in the log.
