# Heat transport in stress-free Rayleigh–Bénard convection at infinite Prandtl number

Zhonghan Wang · Preprint v1.0.0 · 21 December 2026

[Paper](stress-free-convection.pdf) · [TeX source](paper/) · [Checks](checks/) · [Zenodo](https://doi.org/10.5281/zenodo.25467217) · [Research page](https://wangzhonghan311.github.io/research/stress-free-convection/)

The layer is horizontally periodic, with fixed temperatures and stress-free plates. Both parts fix the mean horizontal velocity to zero.

- Part I proves Nu = o(Ra^(2/5)) for smooth steady two-dimensional solutions, uniformly in the period. The proof gives no fixed power improvement.
- Part II proves limsup Nu/Ra^(2/5) < 0.1498786 in two and three dimensions, including time-dependent solutions. The long-time upper limit precedes the high-Rayleigh-number limit. This coefficient is asymptotic.

The general 3/8 question remains open here.

## Reproduction

Use Python 3.10 or later with assertions enabled. All four scripts use the standard library. Run from the repository root.

    python3 checks/steady_checks.py
    python3 checks/verify.py
    python3 checks/recheck.py
    python3 checks/determinant.py

The first script checks finite scaling and planar combinatorial identities. The second computes the all-frequency polynomial sign certificates and the heat constant. The third independently evaluates matrix entries at 16 rational frequencies and includes a negative control. The fourth compares the determinant by fraction-free elimination at 883 arguments and checks both sign transforms. These checks do not automate the PDE proofs.

To rebuild the PDF with Tectonic, run the following commands. The file hashes refer to the distributed files. Fonts and engine versions can affect compiled bytes.

    cd paper
    SOURCE_DATE_EPOCH=1797811200 tectonic main.tex

## Author contributions and AI use

Zhonghan Wang directed the research, selected the questions and made the decisions at each stage. He reviewed and understood the proofs and takes responsibility for this work. OpenAI Codex assisted with literature searches, derivations, drafting, programming and computational checks. Google Gemini was used to review the mathematical arguments.

## Licenses

Copyright 2026 Zhonghan Wang. The article, its TeX source and the explanatory text are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](LICENSE-APACHE).
