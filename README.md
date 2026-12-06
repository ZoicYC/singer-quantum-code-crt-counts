# Joint CRT counts for the Singer projective-plane quantum code

**ZoicYC · Research preprint · 6 December 2026 · v1.0.0**

[**Read the paper (PDF)**](paper/singer-crt.pdf) · [**中文论文（PDF）**](paper/singer-crt-zh.pdf) · [中文导读](#chinese) · [LaTeX and references](paper/) · [How to cite](#citation)

For the odd-prime code $\mathcal Q(p,2)$, a single check polynomial tells us which cyclic components vanish, but not which components survive **both** checks. This note counts all four cases. The proof turns the overlap of two finite-field spectra into a question about one carry when a three-digit number is doubled.

<a id="english"></a>

## Result

Set $n=p^2+p+1$, $g=\gcd(3,p-1)$, $T=(n+2g-3)/6$, and $B=(p^2-1)/8$. With the first-column convention, $E$ is the Singer line indicator, $Q$ is the quadric indicator, and $U=QE$ in $\mathbb F_p[X]/(X^n-1)$. For each monic irreducible $f\mid X^n-1$ let $\tau_f=E\bmod f$ and $u_f=U\bmod f$.

| Number of factors | $u_f=0$ | $u_f\ne0$ |
|:--|--:|--:|
| $\tau_f=0$ | $T$ | $0$ |
| $\tau_f\ne0$ | $T-B$ | $1+B$ |

Each factor counts **once**. By contrast, the rank of the phase-syndrome map weights each surviving factor by its degree: $\operatorname{rank}H_x=1+3B$. This is an image dimension, **not a minimum-distance bound**. The paper proves the formula for all odd primes; the code checks finite instances, not the general proof.

**Why the distinction matters.** At $p=3$, two irreducible factors survive both checks, one linear and one cubic. The rank is therefore $4$, not $2$. Direct elimination gives dimensions $9$ for the phase-only centralizer and $3$ for the phase-only stabilizer; their quotient has dimension $6$. Section 4 discusses the discrepancy with [arXiv v1, Remark 17](https://arxiv.org/html/2610.02392v1#Thmremark17), specifically for the [check matrix in Eq. (14)](https://arxiv.org/html/2610.02392v1#S4.E14).

## Reproduce the numbers

Python 3.8+; no third-party packages. Run from the repository root:

```sh
python verify_singer.py                       # ten odd primes, 3 through 31
python verify_singer.py 3 7                   # individual cases
python -m unittest discover -s tests -v       # includes the full transcript and p=3 elimination
```

The [verifier](verify_singer.py) constructs both columns directly from field traces and counts all four cells twice: by evaluating on Frobenius orbits and by polynomial gcds over the prime field. The [tests](tests/test_verifier.py) also check **which** roots survive, not just how many. Compare the [recorded output](verification.txt) with Table 1 of the paper. [Build the PDFs from source →](paper/README.md)

## Sources and scope

The question is the one following Theorem 30 in [Kulhandjian & Hanzo, arXiv v1, `VII-I](https://arxiv.org/html/2610.02392v1#Thmremark30); the [journal article](https://doi.org/10.1109/OJCOMS.2026.3740294) is a **reference**, not this preprint. The bibliography also identifies [Singer’s cyclic construction](https://doi.org/10.1090/S0002-9947-1938-1501951-4), [Smith’s incidence-matrix rank](https://doi.org/10.1016/S0021-9800%2869%2980046-3), and [related work on cyclic difference-set ranks](https://doi.org/10.1006/jcta.1998.2950). See the [complete BibTeX bibliography](paper/references.bib).

<a id="chinese"></a>

## 中文导读

[**阅读中文全文（PDF）**](paper/singer-crt-zh.pdf) · [中文 LaTeX 源文件](paper/singer-crt-zh.tex)

本文解决的是一个具体问题：在 Singer 射影平面量子码的两个校验多项式上，有多少不可约因子使两者同时为零、仅一个为零，或都不为零？表中的每个因子只数一次；如果要算校验块的秩，就必须按因子次数加权。以 $p=3$ 为例，同时非零的只有两个因子，但它们的次数分别是 $1$ 和 $3$，故秩为 $4$。

中文稿含完整证明、模 $3$ 消元例子、与原文注 17 的对照以及十个奇素数的复算表。一般结论来自证明，不是样例外推；本文不求量子码的最小距离，也不声称已经过同行评审。

## Citation

ZoicYC (2026). *Joint CRT counts for the Singer projective-plane quantum code*. Research preprint, v1.0.0. [Versioned release](https://github.com/ZoicYC/singer-quantum-code-crt-counts/releases/tag/v1.0.0).

[Copy the BibTeX entry](CITATION.bib) · [Machine-readable citation (CFF)](CITATION.cff). Manuscript preparation and development of the verification code for this edition used AI assistance.
