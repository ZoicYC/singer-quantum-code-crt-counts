# Manuscript source

[English PDF](singer-crt.pdf) · [中文 PDF](singer-crt-zh.pdf) · [Reference data](references.bib)

Both editions use the same notation, table of exact counts, and BibTeX database. Section and theorem numbers agree between editions. References to equations, results and remarks in Kulhandjian & Hanzo refer specifically to [arXiv:2610.02392v1](https://arxiv.org/html/2610.02392v1).

## Build

From this directory, with [Tectonic](https://tectonic-typesetting.github.io/) on the path:

```sh
tectonic singer-crt.tex
tectonic singer-crt-zh.tex
```

Tectonic runs XeTeX and BibTeX as needed. A first build may download TeX resources. The Chinese edition uses `xeCJK` and the Fandol fonts; it does not depend on a particular operating system's fonts. With a full TeX Live installation, the equivalent commands are `latexmk -xelatex singer-crt.tex` and `latexmk -xelatex singer-crt-zh.tex`. Building a PDF does not require running the verifier.

The release PDFs were built with Tectonic 0.17.0 and `SOURCE_DATE_EPOCH=1796515200`. With the same cached TeX resources and that environment variable, a clean rebuild reproduced both PDF files byte for byte.

## Reproduce the data

From the repository root, run `python verify_singer.py`. [The transcript](../verification.txt) gives each primitive cubic: the tuple `(a,b,c)` denotes $Y^3+aY^2+bY+c$. [The tests](../tests/test_verifier.py) compare the transcript with the calculation and the manuscript table, check individual root labels, and reconstruct the ternary matrices to verify their ranks by elimination.
