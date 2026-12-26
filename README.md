# Can anisotropy beat axial tuning?

[17-page note](proof.pdf) · [Text](proof.md) · [Layout](layout.tex) · [Selected checks](trace.jsonl)

The proposed question is (1) in §2. The equivalence in §3 turns an acoustic design problem into a maximization over eleven real numbers. We give the reduction, control of escaping sequences, the exact optimum within the axial family and a proof of strict local optimality in the effective variables. A larger value somewhere else is not ruled out.

The observable sums **squared** signed circular polarization projections of three unit displacement eigenvectors and then averages over directions. The real stiffness uses engineering shears. The cubic correction to the squared-frequency matrix is fixed. No particular crystal, microscopic force model, scattering probe or thermal occupation is assumed.

## Verification

Tested under Python 3.12.3. Run with assertions on. The interval check needs only python-flint, the symbolic one only SymPy.

```sh
python -m pip install python-flint==0.9.0 sympy==1.14.0 numpy==2.5.5 scipy==1.18.1
python axial.py
python identities.py
OPENBLAS_NUM_THREADS=1 python waves.py
OPENBLAS_NUM_THREADS=1 python search.py
```

- [axial.py](axial.py) uses Arb and Acb at 270 bits, signs of the axial derivative and the unique-maximum proof in §13. The sign tests include the determinant for the mixing of two complex coefficients. Rounded values: maximizing parameter 2.45458721906, maximum 2.74203762634, mixing determinant 0.40109259007.
- [identities.py](identities.py) expands the stiffness perturbations of §9 and eliminates the seven integrals of §15. In the symbolic Voigt check the linear controls are specified as complex Cartesian slopes, equivalent to independent coefficients on z and its conjugate. Contributions are sorted by order in §9.
- [waves.py](waves.py) compares direct Hermitian eigensystems from all six strain components with the limiting integral. Its polar quadrature variable is squared tangent of the tilt divided by the square root of wave number. See §16 for the three test materials.
- [search.py](search.py) uses the order a, real and imaginary parts of b0, c, d, e, f as in §3. It optimizes on an 80 by 40 quadrature grid, then checks endpoint values on a 164 by 96 grid. In the recorded run 81 of 96 endpoints were near the axial design. Floating results and BFGS paths may vary by platform. Neither this search nor the direct wave computation is part of the proof. A negative answer would need a strict gain verified with tail and numerical errors controlled.

To rebuild with Pandoc and TeX Live including newtx and sourcesanspro:

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

## Scope and provenance

See §17. On 26 December 2026 we checked Physics Commons, GitHub proposals, arXiv, Crossref and DataCite for acoustic axes, higher-order degeneracy, chiral acoustic phonons, elastic activity and circular polarization. [PC-90918](https://openrsi.foundation/openrsi-physics/commons/p/PC-090918/) concerns helicity selection and electron spin polarization, while [PC-10840](https://openrsi.foundation/openrsi-physics/commons/p/PC-010840/) concerns magnetic circular dichroism in PbTe. We did not find the proposed inequality resolved. Coverage is incomplete.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers including supervision and computing resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation, programs, verification and writing. Other tools include Python, python-flint, SymPy, SciPy, NumPy, Ruff, curl, Pandoc, TeX Live, Poppler, ImageMagick, Git and GitHub CLI. The JSONL contains selected redacted tool records and output excerpts, not a full session. Text and data CC BY 4.0; code Apache-2.0.
