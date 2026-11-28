# Counting the four CRT components of a Singer quantum code

[English](#english) · [Chinese version](#chinese)

<a id="english"></a>

For the projective-plane stabilizer code $\mathcal Q(p,2)$ of Kulhandjian and Hanzo, we count the irreducible factors on which each of the two check polynomials vanishes. The count holds for every odd prime $p$. A consequence is that **pure phase errors generate exactly $1+3(p^2-1)/8$ independent syndrome coordinates**. Here $p$ is the local quantum dimension; the $2$ in $\mathcal Q(p,2)$ is the dimension of the projective space.

**Verification status:** a pen-and-paper proof for every odd prime $p$, supplemented by exact Python checks of ten finite instances. The full theorem is not claimed to be formally machine-proved.

## The question and its status

In [§VII-I, Lemma 29](https://arxiv.org/html/2610.02392v1#Thmtheorem29), Michel Kulhandjian and Lajos Hanzo split the centralizer condition into four cases using the Chinese remainder theorem (CRT). Their Theorem 30 counts the factors on which **one** polynomial is zero. The [remark after Theorem 30](https://arxiv.org/html/2610.02392v1#Thmremark30.p2) asks how often the **joint** cases occur: “We leave this finer count as future work.” That is the question answered here. No assertion about the minimum distance follows from this count alone.

**Literature check, 29 November 2026.** The [arXiv record](https://arxiv.org/abs/2610.02392) listed v1. The [journal record](https://doi.org/10.1109/OJCOMS.2026.3740294) lists *IEEE Open Journal of the Communications Society*, vol. 7, pp. 13028–13054. The text checked line by line was the arXiv version, not the typeset journal version. [OpenAlex](https://api.openalex.org/works/W7220740476), [Crossref](https://api.crossref.org/works/10.1109/ojcoms.2026.3740294), and [Semantic Scholar](https://api.semanticscholar.org/graph/v1/paper/DOI:10.1109/OJCOMS.2026.3740294?fields=title,citationCount) each reported zero citations at the time. A zero citation count is not proof that a problem is open.

The [arXiv title and abstract search](https://export.arxiv.org/api/query?search_query=%28abs%3A%22Singer%20difference%22%20OR%20abs%3A%22quadric%20circulant%22%20OR%20ti%3A%22Singer-quadric%22%29%20AND%20submittedDate%3A%5B20261001%20TO%2020261129%5D&max_results=100) was supplemented by searches for the authors’ names with “four CRT cells” and “centralizer joint count”, and for the older terminology “Singer difference set product square decimation p-rank”. The searches found public proof records for a [binary distance problem](https://github.com/the-omega-institute/trureturing/pull/13526) and an [odd-prime distance upper bound](https://github.com/the-omega-institute/trureturing/pull/14143), as well as [earlier work on ranks of cyclic difference sets](https://arxiv.org/abs/math/9807029). None of the material checked gave the joint table below. This is a bounded search, not a claim of priority, peer review, or novelty of the trace and digit methods themselves.

## Theorem

Let $p$ be an odd prime, $n=p^2+p+1$, and $\alpha$ a primitive element of $K=\mathbb F_{p^3}$. Write $\operatorname{Tr}=\operatorname{Tr}_{K/\mathbb F_p}$. For $j$ modulo $n$, set

$$
e_j=\mathbf{1}_{\operatorname{Tr}(\alpha^j)=0},
\qquad q_j=\mathbf{1}_{\operatorname{Tr}(\alpha^{2j})=0}=e_{2j}.
$$

These indicators are well defined because $\alpha^n\in\mathbb F_p^\times$. Form $E(X)=\sum_j e_jX^j$ and $Q(X)=\sum_j q_jX^j$ in $R=\mathbb F_p[X]/(X^n-1)$. As in [equations (13) and (14)](https://arxiv.org/html/2610.02392v1#S4.E13), the vectors $e$ and $q$ are the **first columns** of circulant matrices $A$ and $M_Q$. The check matrix is $(A\mid H_x)$, where $H_x=M_QA$. Its second block has first-column polynomial

$$
U(X)=Q(X)E(X)\quad\text{in }R.
$$

In particular $u_k=\sum_i q_{k-i}e_i$: this is cyclic convolution, with no reversal of either input column. For each monic irreducible $f\mid X^n-1$, write $\tau_f=E\bmod f$ and $u_f=U\bmod f$. Define

$$
g=\gcd(3,p-1),\qquad T=\frac{n+2g-3}{6},\qquad B=\frac{p^2-1}{8}.
$$

The entries are **numbers of irreducible factors**. Each factor counts once, regardless of degree.

| | $u_f=0$ | $u_f\ne 0$ |
|:--|--:|--:|
| $\tau_f=0$ | $T$ | $0$ |
| $\tau_f\ne 0$ | $T-B$ | $1+B$ |

Also, $\operatorname{rank}_{\mathbb F_p}(H_x)=1+3B$. The syndrome of a phase-only Pauli error $a\in\mathbb F_p^n$ is $H_xa$ up to an overall sign, so the number of distinct such syndromes is $p^{1+3B}$. This is an image-size statement, not a distance formula.

In particular, the missing count for $\tau_f\ne0,\ u_f=0$ is **$T-B$**. It gives $2$ factors at $p=5$ and $4$ at $p=7$.

## Proof

**1. Determine the support of $E$.** Let $M=p^3-1=(p-1)n$ and $\zeta=\alpha^{p-1}$. Then $\zeta$ has order $n$. Label the roots of $X^n-1$ by $\zeta^t$, $t\in\mathbb Z/n\mathbb Z$. Fermat's little theorem applied to the trace gives

$$
e_j=1-\big(\alpha^j+\alpha^{pj}+\alpha^{p^2j}\big)^{p-1}.
$$

For $t\ne0$, multiply by $\zeta^{tj}$ and sum over $0\le j<n$. The initial $1$ contributes zero. Every term in the multinomial expansion is indexed by $a,b,c\ge0$ with $a+b+c=p-1$ and has exponent

$$
D=a+bp+cp^2.
$$

Since $p\equiv1\pmod{p-1}$, we have $(p-1)\mid D$. The ratio in the geometric sum $\sum_j\alpha^{j(D+(p-1)t)}$ is therefore an $n$th root of unity. The sum vanishes unless $D+(p-1)t\equiv0\pmod M$, when it equals $n\equiv1\pmod p$. The three indices are base-$p$ digits, so distinct triples give distinct integers $0<D<M$. Each multinomial coefficient $(p-1)!/(a!b!c!)$ is nonzero modulo $p$. Thus at a contributing frequency there is exactly one term, and it cannot cancel. The nontrivial support is

$$
S=\left\{-\frac{D}{p-1}\bmod n:\ D=a+bp+cp^2,\quad a+b+c=p-1\right\}.
$$

There are $\binom{p+1}{2}$ such triples. At the trivial frequency $t=0$, distinguish the integer point count from its value modulo $p$. Let $\widetilde E,\widetilde Q$ denote the integer indicator polynomials and $\widetilde U$ their cyclic convolution in $\mathbb Z[X]/(X^n-1)$. The trace is a nonzero linear functional: its polynomial $x+x^p+x^{p^2}$ has degree $p^2<p^3$ and cannot vanish on all of $K$, including when $p=3$. The trace kernel therefore contains exactly $p^2$ elements. Removing zero and quotienting by scalar multiples in $\mathbb F_p^\times$ gives $(p^2-1)/(p-1)=p+1$ projective points. Since doubling permutes the coordinates modulo the odd integer $n$, we obtain

$$
\widetilde E(1)=\widetilde Q(1)=p+1,\qquad
\widetilde U(1)=(p+1)^2\qquad\text{(integer counts)}.
$$

The theorem uses their reductions $E,Q,U$ over $\mathbb F_p$, where $E(1)=Q(1)=U(1)=1$. Thus $X-1$ contributes exactly one factor to the bottom-right cell.

**2. Count the overlap by carrying once.** Write $s_2=2^{-1}\bmod n$. Substituting $k=2j$ into the sum for $Q$ gives

$$
Q(\zeta^t)=E(\zeta^{s_2t}),\qquad
U(\zeta^t)=E(\zeta^t)E(\zeta^{s_2t}).
$$

Consequently the nontrivial roots at which $U$ is nonzero correspond bijectively, via $t=2s$, to $s\in S$ with $2s\in S$. For the triple representing $s$, this asks whether the representative of $2D\bmod(p^3-1)$ still has digit sum $p-1$.

Put $p=2h+1$. The original digit sum is $2h$. If every digit is at most $h$, doubling produces no carry, and the sum becomes $4h$. Otherwise exactly one digit exceeds $h$ and the other two sum to at most $h-1$. Doubling the large digit produces one carry, and the receiving digit cannot produce another, even after adding the incoming $1$. If the large digit is the highest digit, the carry goes back to the lowest since $p^3\equiv1\pmod{p^3-1}$. Each carry lowers the digit sum by $p-1=2h$, so in this case the final sum is $2h$ as required. There is no ambiguous representative of zero: $D/(p-1)$ is nonzero modulo the odd integer $n$, and doubling cannot send it to zero.

There are three positions for the large digit. Given its value $r$, the two remaining digits have $2h-r+1$ ordered choices. The number of nontrivial roots with $U\ne0$ is therefore

$$
3\sum_{r=h+1}^{2h}(2h-r+1)=3\frac{h(h+1)}2=3B.
$$

The trivial root raises the count to $1+3B$. Since $p\nmid n$, the $n$ roots of $X^n-1$ are distinct. Multiplication by $U$ in $K[X]/(X^n-1)$ is diagonal in evaluation coordinates, with entries $U(\zeta^t)$. In the coefficient basis it is exactly $H_x$. Extension of scalars preserves rank, giving $\operatorname{rank}_{\mathbb F_p}(H_x)=1+3B$.

**3. Pass from roots to irreducible factors.** Each monic irreducible factor corresponds to a Frobenius orbit $t\mapsto pt\bmod n$. Its size is $1$ or $3$ since $p^3\equiv1\pmod n$. On digit triples Frobenius cyclically rotates the three digits, by $pD\equiv c+ap+bp^2\pmod M$.

Each triple counted in step 2 has just one large digit, so its orbit has size three. Doubling commutes with Frobenius, and hence $s$ and $t=2s$ have the same orbit size. The $3B$ nontrivial roots thus account for $B$ factors. Including $X-1$, exactly $1+B$ factors have $u_f\ne0$; all of them also have $\tau_f\ne0$.

In all of $S$, a fixed triple must have $a=b=c=(p-1)/3$. The number of fixed triples is $\delta=\mathbf{1}_{3\mid p-1}$. Thus the number of orbits in $S$ is

$$
\delta+\frac{\binom{p+1}{2}-\delta}{3}=\frac{\binom{p+1}{2}+2\delta}{3}=T,
$$

using $g=1+2\delta$. Including $t=0$, there are $1+T$ factors with $\tau_f\ne0$. Among all $n$ frequencies, $(p-1)t\equiv0\pmod n$ has exactly $\gcd(n,p-1)=g$ solutions. The total number of factors is therefore $g+(n-g)/3=1+2T$. Since $U=EQ$, the cell $\tau_f=0,\ u_f\ne0$ is empty. Subtracting the known counts gives $T$ factors with $\tau_f=u_f=0$ and $T-B$ with $\tau_f\ne0,\ u_f=0$. This proves the table.

## Reproduce the check

[The verifier](verify_singer.py) uses only the Python standard library. It constructs a primitive cubic, evaluates field traces directly, convolves the two first columns, and evaluates $E,U$ on the Frobenius orbits. It independently checks the rank using $n-\deg\gcd(U,X^n-1)$. The claimed formulas are used **only for the final comparison**, not to generate the counts.

~~~sh
python verify_singer.py       # the ten odd primes from 3 through 31
python verify_singer.py 7     # one instance
~~~

| $p$ | Length $n$ | Four counts (row by row) | Rank of $H_x$ |
|--:|--:|:--|--:|
| 3 | 13 | $(2,0,1,2)$ | 4 |
| 5 | 31 | $(5,0,2,4)$ | 10 |
| 7 | 57 | $(10,0,4,7)$ | 19 |

The [full verification output](verification.txt) covers all ten default primes. The computations check the orientation, the trivial root, and the short Frobenius orbits. The proof above, not extrapolation from these examples, covers every odd prime.

---

<a id="chinese"></a>

# 一族量子纠错码的四类循环分量：精确计数与证明

**结果。** 对 Kulhandjian–Hanzo 的射影平面量子码 $\mathcal Q(p,2)$，每个奇素数 $p$ 下的四类中国剩余定理（CRT）分量都有闭式计数。一个可直接测算的推论是：纯相位错误所能触发的独立校验数恰为 $1+3(p^2-1)/8$。这里的 $2$ 是射影空间维数，不是局域量子系统的维数；局域维数为 $p$。

**验证状态：** 一般奇素数 $p$ 由纸笔证明覆盖，另对十个有限实例用 Python 精确复算。本文不声称完整定理已获形式化机器证明。

## 问题来源与证明状态

**E1｜作者实际留下了什么。** Michel Kulhandjian、Lajos Hanzo 的[公开论文，§VII-I，引理 29](https://arxiv.org/html/2610.02392v1#Thmtheorem29) 将稳定子码的对易条件分成四类；定理 30 只计算了其中一个多项式的零分量数。[定理 30 后的原文](https://arxiv.org/html/2610.02392v1#Thmremark30.p2) 要求计算这两个多项式联合的四种出现次数，明确说：“We leave this finer count as future work.” 本文解的是这个具体问题，不是原文关于最小距离的猜想。

**E2｜截至 2026-11-29 的检索。** 核对了 [arXiv 版本记录](https://arxiv.org/abs/2610.02392)（仅列 v1）、[期刊 DOI](https://doi.org/10.1109/OJCOMS.2026.3740294)（IEEE Open Journal of the Communications Society，第 7 卷，13028–13054 页），以及 [OpenAlex](https://api.openalex.org/works/W7220740476)、[Crossref](https://api.crossref.org/works/10.1109/ojcoms.2026.3740294) 和 [Semantic Scholar](https://api.semanticscholar.org/graph/v1/paper/DOI:10.1109/OJCOMS.2026.3740294?fields=title,citationCount) 的引文记录。这三个索引当时均显示 0 条引用。逐段核读的是 arXiv 全文；IEEE 核实到出版记录，未逐页比对出版商排印版。

另检索了[同期 arXiv 题名和摘要](https://export.arxiv.org/api/query?search_query=%28abs%3A%22Singer%20difference%22%20OR%20abs%3A%22quadric%20circulant%22%20OR%20ti%3A%22Singer-quadric%22%29%20AND%20submittedDate%3A%5B20261001%20TO%2020261129%5D&max_results=100)、作者名加上 “four CRT cells”“centralizer joint count”，以及旧术语 “Singer difference set product square decimation p-rank”。网页检索能找到[二元码距离问题的公开证明记录](https://github.com/the-omega-institute/trureturing/pull/13526)和[奇素数码距离上界的公开证明记录](https://github.com/the-omega-institute/trureturing/pull/14143)，所以没有把这两项作为开放题。也找到了[经典的循环差集秩研究](https://arxiv.org/abs/math/9807029)，因此不把用迹展开或按数位计数的方法称为新方法。所查材料中未找到下述四格计数的既有解答。这是有范围的检索结论，不是对全球首创或同行评审状态的保证。

## 定理

令 $p$ 为任意奇素数，$n=p^2+p+1$，取 $K=\mathbb F_{p^3}$ 的本原元 $\alpha$。以下的 $\operatorname{Tr}$ 是 $K$ 到 $\mathbb F_p$ 的域迹。对模 $n$ 的坐标 $j$，定义

$$
e_j=\mathbf 1_{\operatorname{Tr}(\alpha^j)=0},\qquad
q_j=\mathbf 1_{\operatorname{Tr}(\alpha^{2j})=0}=e_{2j}.
$$

由于 $\alpha^n\in\mathbb F_p^\times$，换指标代表元不改变这两个指示函数。把它们写成 $R=\mathbb F_p[X]/(X^n-1)$ 中的多项式 $E(X)=\sum_j e_jX^j$、$Q(X)=\sum_j q_jX^j$。按原文的[式 (13)、(14)](https://arxiv.org/html/2610.02392v1#S4.E13)，$e,q$ 都是循环矩阵的**首列**。记 $A=\operatorname{circ}(e)$、$M_Q=\operatorname{circ}(q)$，校验矩阵为 $(A\mid H_x)$，其中 $H_x=M_QA$ 的首列对应

$$
U(X)=Q(X)E(X)\quad\text{于 }R.
$$

这里是循环卷积，即 $u_k=\sum_i q_{k-i}e_i$，不是把其中一个首列反转后的乘积。对每个首一不可约因子 $f\mid X^n-1$，记 $\tau_f=E\bmod f$、$u_f=U\bmod f$。设

$$
g=\gcd(3,p-1),\qquad
T=\frac{n+2g-3}{6},\qquad B=\frac{p^2-1}{8}.
$$

各类**不可约因子个数**如下；每个因子只数一次，不按其次数加权：

| | $u_f=0$ | $u_f\ne 0$ |
|:--|--:|--:|
| $\tau_f=0$ | $T$ | $0$ |
| $\tau_f\ne 0$ | $T-B$ | $1+B$ |

**物理推论。** $\operatorname{rank}_{\mathbb F_p}H_x=1+3B$。纯相位 Pauli 错误由 $a\in\mathbb F_p^n$ 表示，其综合征是 $H_xa$（整体正负号取决于约定），故恰有 $p^{1+3B}$ 种不同的可观测综合征。这计数的是相位错误的测量结果，并不等于码的最小距离。

特别地，待求的 $\tau_f\ne0,\ u_f=0$ 一格恰有 **$T-B$** 个因子：$p=5$ 时为 $2$，$p=7$ 时为 $4$。

## 证明

**1. 确定 $E$ 的谱。** 设 $M=p^3-1=(p-1)n$，$\zeta=\alpha^{p-1}$，则 $\zeta$ 是本原 $n$ 次单位根。用 $t\in\mathbb Z/n$ 标记根 $\zeta^t$。在 $\mathbb F_p$ 中有

$$
e_j=1-\big(\alpha^j+\alpha^{pj}+\alpha^{p^2j}\big)^{p-1}.
$$

对 $t\ne0$，把上式乘以 $\zeta^{tj}$，对 $0\le j<n$ 求和。常数项贡献为零。多项式展开中，每一项由一个三元组 $a,b,c\ge0$、$a+b+c=p-1$ 决定，其指数为

$$
D=a+bp+cp^2.
$$

$D$ 是 $p-1$ 的倍数。相应几何级数 $\sum_j\alpha^{j(D+(p-1)t)}$ 的公比是 $n$ 次单位根，故仅当 $D+(p-1)t\equiv0\pmod M$ 时非零，此时为 $n\equiv1\pmod p$。不同三元组给出不同的 $0<D<M$，而多项式系数 $(p-1)!/(a!b!c!)$ 均非零，所以不会发生抵消。由此得到非零频率中 $E$ 不为零的集合

$$
S=\left\{-\frac{D}{p-1}\pmod n:\ D=a+bp+cp^2,\quad a+b+c=p-1\right\}.
\tag{1}
$$

其大小是 $\binom{p+1}{2}$。在平凡频率 $t=0$，要区分整数计数与模 $p$ 的取值。令 $\widetilde E,\widetilde Q$ 是整数系数的 $0,1$ 指示多项式，$\widetilde U$ 是它们在 $\mathbb Z[X]/(X^n-1)$ 中的循环卷积。域迹是非零线性泛函：迹多项式 $x+x^p+x^{p^2}$ 的次数是 $p^2<p^3$，不可能在 $K$ 上恒为零，包括 $p=3$ 的情形。因此迹核恰有 $p^2$ 个元素。去掉零并按 $\mathbb F_p^\times$ 的倍数分组，恰有 $(p^2-1)/(p-1)=p+1$ 个射影点。因 $n$ 为奇数，加倍置换所有坐标，故

$$
\widetilde E(1)=\widetilde Q(1)=p+1,\qquad
\widetilde U(1)=(p+1)^2\qquad\text{（整数计数）}.
$$

定理中的 $E,Q,U$ 则是这些多项式模 $p$ 的像，所以在 $\mathbb F_p$ 中 $E(1)=Q(1)=U(1)=1$。因此 $X-1$ 在右下格恰好贡献一个因子。

**2. 两个谱相交，等价于一次循环进位。** 设 $s_2$ 是 $2$ 模 $n$ 的逆元。由 $q_j=e_{2j}$ 换元得

$$
Q(\zeta^t)=E(\zeta^{s_2t}),\qquad
U(\zeta^t)=E(\zeta^t)E(\zeta^{s_2t}).
$$

因此非平凡根中 $U\ne0$ 的个数，等于满足 $s\in S$ 且 $2s\in S$ 的 $s$ 的个数：对应的频率是 $t=2s$。用 (1) 表示 $s$，这个条件就是把 $D$ 加倍、模 $p^3-1$ 取代表后，三个 $p$ 进制数位之和仍为 $p-1$。

写 $p=2h+1$，原数位之和为 $2h$。若三位都不超过 $h$，加倍无进位，数位和变成 $4h$，不合条件。若有一位大于 $h$，它唯一，另外两位之和至多是 $h-1$。加倍时恰好产生一个进位；下一位即使收到 $1$ 也不会再次进位。最高位若进位，因为 $p^3\equiv1\pmod{p^3-1}$，进位送到最低位。每次进位使数位和减少 $p-1=2h$，故此时的数位和恰是 $2h$。模运算没有代表元歧义：$2D\not\equiv0\pmod M$，因为 $D/(p-1)$ 对应非零频率且 $n$ 为奇数。

选定大数位的位置有三种选法，而大数位取 $r$ 时，其余两位的有序选法是 $2h-r+1$ 种。因此 $U$ 非零的非平凡根恰有

$$
3\sum_{r=h+1}^{2h}(2h-r+1)
=3\frac{h(h+1)}2=3B.
\tag{2}
$$

连同 $t=0$ 有 $1+3B$ 个非零特征值。因为 $p\nmid n$，所有 $n$ 次单位根互异；循环矩阵在 $K$ 上可对角化，特征值的多重集就是 $U(\zeta^t)$。扩域不改变矩阵的秩，故所称的校验块秩得证。

**3. 从根数到不可约因子数。** 每个不可约因子对应一个 Frobenius 轨道 $t\mapsto pt\bmod n$。由于 $p^3\equiv1\pmod n$，轨道长度只能是 $1$ 或 $3$。在 (1) 的三元组中，这个变换循环轮换三个数位：$pD\equiv c+ap+bp^2\pmod M$。

式 (2) 中的每个三元组都恰有一位大于 $h$，所以没有不动点；乘 $2$ 与 Frobenius 可交换，从 $s$ 换成 $t=2s$ 后轨道长度不变。故 $U\ne0$ 的非平凡因子恰有 $3B/3=B$ 个。计入 $X-1$ 就是 $1+B$，这些因子上 $E$ 也都不为零。

在整个 $S$ 中，不动点必须满足 $a=b=c=(p-1)/3$，故不动点数是 $\delta=\mathbf 1_{3\mid p-1}$。于是 $S$ 的轨道数为

$$
\delta+\frac{\binom{p+1}{2}-\delta}{3}
=\frac{\binom{p+1}{2}+2\delta}{3}=T,
$$

这里用了 $g=1+2\delta$。加上 $t=0$，$E$ 非零的因子有 $1+T$ 个。全部 $n$ 个频率中，$(p-1)t\equiv0\pmod n$ 有 $\gcd(n,p-1)=g$ 个解，所以因子总数为 $g+(n-g)/3=1+2T$。由 $U=EQ$ 知 $E=0,U\ne0$ 一格必空；从总数相减，余下两格就是 $T$ 和 $T-B$。证毕。

## 独立复算

**E3｜精确有限域运算，不使用浮点数。** 配套脚本 `verify_singer.py` 只使用 Python 标准库。它搜索本原三次多项式，逐项求迹，直接做首列循环卷积，然后对每个 Frobenius 轨道评价 $E,U$。它另用欧几里得算法计算 $n-\deg\gcd(U,X^n-1)$，独立核对矩阵秩。闭式公式只在末尾与实测结果比较。

默认运行前十个奇素数（$3\le p\le31$），四格计数和秩全部相符。按表格的逐行顺序抽取三例：

| $p$ | 码长 $n$ | 四格因子数 | $\operatorname{rank}H_x$ |
|--:|--:|:--|--:|
| 3 | 13 | $(2,0,1,2)$ | 4 |
| 5 | 31 | $(5,0,2,4)$ | 10 |
| 7 | 57 | $(10,0,4,7)$ | 19 |

这些计算用于检查指标方向、平凡根与短轨道的处理。覆盖所有奇素数的是上面的解析证明，不是样例外推。

在仓库根目录运行：

~~~sh
python verify_singer.py       # 复算 3 到 31 的十个奇素数
python verify_singer.py 7     # 只复算 p = 7
~~~

[复算脚本](verify_singer.py) · [本次运行的完整输出](verification.txt)
