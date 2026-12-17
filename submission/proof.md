# Two lower bounds for the coupled triangles

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

**Result (partial, PC-90235).** For the strict sign test and costs in Jiewen Wang's [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/2385), we obtain
$$
 \boxed{I_G\ \ge\ 7\pi^2/12>5.757,\qquad I_G-I_P\ \ge\ 0.501789>1/2.}
$$
We improve the floors $1.027\pi^2/2$ and $0.205$ in the proposal. We do not give a width-$0.10$ bracket for either infimum, improve the jump floor or certify a new upper witness. Our two arguments share a geometric step: find the sites supporting the minimum enclosing ball of the **entire** field histories in a weighted Fourier norm. At low action just two sites have to support it. We then use a joint sign and reflection test for the first bound, and a tilted convex tangent for the second. Only the first bound needs a subdivision certificate.

## 1. Crossing and joint test

Write $f$ for the problem's control. On $[0,3]$ let $X_\pm'=(-K\pm\operatorname{diag}f)X_\pm$ start at the identity. The real symmetric $K$ has entries $-1$ on the edges of the triangles $123,456$, entries $-.7,-.4,-.2$ on $14,25,36$, and zero elsewhere. Set $c_j(X)=[z^j]\det(I+zX)$. We require
$c_2(X_+(3))c_4(X_-(3))<0$. The infima are of $A_l(f)=\int_0^3\sum_i l(f_i)\,dt$, over real integrable strict controls of finite respective cost, with
$$
 l_G(x)=x^2/2,\qquad l_P(x)=x\operatorname{arsinh}x-\sqrt{1+x^2}+1 .
$$
We need only test all finite Gaussian cost histories, including for the gap (Section 6). Nonemptiness at finite Gaussian cost is given by the proposal's strict witnesses. We use that fact, not their costs or optimality.

We adapt Wang's [frequency argument](https://github.com/wjw12/openrsi-two-triangles/blob/b9b6244bb91f04a35ecc4ff9ab052bc39b0d3dbb/frequency/frequency.md) and [time reflection](https://github.com/wjw12/openrsi-two-triangles/blob/b9b6244bb91f04a35ecc4ff9ab052bc39b0d3dbb/frequency/reflection.md). Since $c_4(X_-)=\det(X_-)\,c_2(X_-^{-T})$ with positive determinant and $X_-^{-T}$ has drift $K+\operatorname{diag}f$, one evolution with generator $\pm K+\operatorname{diag}f$ has negative $c_2$. Some endpoint eigenvalue has negative real part: otherwise the real linear and conjugate quadratic factors all have nonnegative coefficients. Scale $f$ up from zero. At zero the eigenvalues are positive. Continuity of the evolution in the scale, continuity of the roots as a multiset and invertibility give an eigenvalue $ir$, $r>0$, at a scale $0<\sigma<1$.

Put $\tau=2\pi t/3$, $V=3\sigma f/(2\pi)$. We may replace $V$ by $w=V-h\mathbf1$ for **any** real scalar $L^2$ function $h$: this multiplies the endpoint by a positive number. After subtracting the logarithm of the new modulus divided by $2\pi$ from the diagonal of the constant angular drift, the eigenvector evolves into a nonzero solution
$$
 y'=(C+\operatorname{diag} w)y,\qquad y(2\pi)=i y(0)
$$
with $C$ constant Hermitian. Shifts of time origin for periodic extensions preserve multipliers by conjugacy. The solution is bounded by integrability and hence in $H^1$. Use modes $e^{i(n+\alpha)\tau}$, $\alpha=1/4$, so the dephased function is periodic. All Fourier coefficients use normalized measure. Write
$$
 D_n=n+\alpha,\quad d_n=|D_n|,\quad S_n=\operatorname{sign}D_n,\quad
 z_n=\sqrt{d_n}y_n,\quad (Ry)_n=y_{-n}.
$$
Use diagonal matrices $D,d,S$. Test against $Jy$, where $J=S+cI+\beta R$ with $c,\beta$ real (here $\beta$ is a test parameter, not the duration). Imaginary parts in the averaged inner product give
$$
 \sum_i z_{\cdot,i}^* (G-H_i) z_{\cdot,i}=0,\qquad
 G=I+cS+\beta\alpha d^{-1/2} R d^{-1/2},\quad
 H_i=d^{-1/2}\frac{JW_i-W_iJ}{2i}d^{-1/2}.
$$
Here $W_i$ has entries $(w_i)_{m-n}$; $i$ in $2i$ denotes the imaginary unit. Indeed $C$ commutes with $J$ and $(JD+DJ)/2=d+cD+\beta\alpha R$. Fourier truncation is valid in $H^1$ (also after reflection), hence uniformly, with multiplication by the fields converging in $L^2$. The forms on $z$ extend boundedly by the estimates below. We cannot have all six $G-H_i$ strictly positive.

## 2. A ball of site histories

Suppress the site index. Put $\kappa=3/16$ and $a_k=w_k/\sqrt\kappa$ for $k\ge1$, with $a_{-k}=\overline{a_k}$. The sign part of $H$ is off-diagonal between $m\ge0$ and $n<0$. In that block its entries are $-i a_{m-n} U_{mn}$, where
$$
 U_{mn}=\frac{\sqrt3}{\sqrt{|4m+1||4n+1|}} .
$$
The reflection part has entries $\beta U_{mn}\Im a_{-m-n}$, taking $\Im a_0=0$. The sign part's norm is at most the Hilbert–Schmidt norm of its **one** rectangular block, namely $\sqrt{E_*(a)}$, with
$$
 E_*(a)=\sum_{k\ge1} F_k |a_k|^2,\qquad
 F_k=\sum_{j=0}^{k-1}\frac{3}{(4j+1)(4(k-j)-1)},\qquad
 E(a)=\sum_{k\ge1}|a_k|^2.
$$
Here $F_1=1,\ F_2=22/35,\ F_k\le .47$ for $k\ge3$ (Section 3).

Use $b_i=((V_i)_k/\sqrt\kappa)_{k\ge1}$ for the six sites **before** subtraction. Parseval on any subset $M$ gives
$$
 \int_0^3\sum_{i\in M}(\sigma f_i)^2/2\,dt
 =\frac{2\pi^2}{3}\sum_{i\in M}|(V_i)_0|^2
 +\frac{\pi^2}{4}\sum_{i\in M}E(b_i).
$$
In the real Hilbert geometry of the norm $\sqrt{E_*}$, take the smallest ball containing all $b_i$, of radius $r_*$. Work in their finite-dimensional affine span, where a minimum exists. Its center is a convex combination of contacts: if outside their hull, moving toward the nearest point of that hull decreases every active distance, and the inactive constraints have slack. Thus the center is realized by a scalar $L^2$ gauge (take that same combination of the fields). With this gauge and $J=S$, the joint test implies $r_*\ge1$.

Choose a minimal set $M$ of contacts giving this combination, $m=|M|\ge2$. Their unit radial vectors $e_i$ satisfy $\sum\lambda_i e_i=0$, where the positive weights sum to one. Each $\lambda_i\le1/2$ by the triangle inequality, so
$\|\sum e_i\|_*=\|\sum(1-2\lambda_i)e_i\|_*\le m-2$.
Subtracting the unweighted centroid of the contacts therefore gives
$$
 \sum_{i\in M}E(b_i)\ge\sum_{i\in M}E_*(b_i)
 \ge r_*^2\left(m-\frac{(m-2)^2}{m}\right)\ge \frac{4(m-1)}m. \tag{1}
$$

Now assume $A_G(f)\le (1+\delta)\pi^2/2$ with $\delta=1/6$. Thus $\sum E(b_i)\le 2(1+\delta)=7/3<8/3$, forcing $m=2$. Relabel the contacts 1 and 2. Subtract their midpoint $b_*=(b_1+b_2)/2$ as gauge. The centered pair is $\pm a$, with $E_*(a)\ge1$ and $E(a)\le1+\delta$. Choose time origin so $a_1$ is real. Write
$$
 u=|a_2|,\quad v=\left(\sum_{k\ge3}|a_k|^2\right)^{1/2},\quad z=\sqrt{u^2+v^2},
 \qquad \rho=\delta-.371u^2-.53v^2 .
$$
Here and below $z$ without index is a scalar. As $E(a)\ge1+.371u^2+.53v^2$, the parallelogram law gives $2E(b_*)+\sum_{i=3}^6 E(b_i)\le2\rho$. Hence $\rho\ge0$, and for **each** remaining site
$$
 E(b_i-b_*)\le(1+1/2)(E(b_i)+2E(b_*))\le3\rho. \tag{2}
$$
The bound is unchanged by the common shift of time origin.

## 3. Kernel bounds

The following rational calculations are in **certify.py**, function **kernels**. For a sum of indices use
$$
 C_{a,b}(k)=\sum_{j=0}^k\frac{3}{(4j+a)(4(k-j)+b)}\quad (k\ge0).
$$
For offsets $(1,3),(5,5),(7,7),(5,7),(3,3)$ the respective uniform upper bounds are $1,.135,.084,.33^2,1/3$. Indeed,
$$
 (4k+a+b)C_{a,b}(k)=3\sum_{j=0}^k\left(\frac1{4j+a}+\frac1{4j+b}\right).
$$
The numerator on the right has decreasing increments; the denominator on division has constant increment four. Once the ratio decreases it continues decreasing, by taking weighted averages with each new incremental ratio. Check $0\le k\le11$ and the final strict decrease. For $F_k=C_{1,3}(k-1)$ the decrease already starts at the first step.

For the rectangle $p\ge1,-q$ with $q\ge j$ ($j=1,2$), reflection groups entries by $|p-q|=k\ge1$. Their squared factors $U_{p,-q}^2$ sum to
$$
 D_j(k)=\sum_{i\ge1}\frac3{(4i+1)(4(i+k)-1)}
 +\sum_{i\ge j}\frac3{(4i-1)(4(i+k)+1)}.
$$
These decrease in $k$; both tails together after 64 are at most $2/(5\cdot64)$ by comparison with $2/(5i^2)$. Summation gives $D_1(1)<.39,\ D_1(2)<.29,\ D_2(2)<.22$.

On any site with coefficients $a$, the reflection term **without** $\beta$ has norm at most $1.9\sqrt{E(a)}$. In fact row zero has zero diagonal and squared norm at most $(3/5+3/3)E(a)$. On the remaining indices the squared Hilbert–Schmidt norm is at most $1.05E(a)$: for $k=1$ use $2D_1(1)$; for $k\ge2$ use $.135+1/3+2D_1(2)$ from both same-sign blocks and both rectangles. The scalar matrix with diagonal $0,\sqrt{1.05}$ and off-diagonal $\sqrt{1.6}$ has norm below $1.9$, by the determinant test.

From now on use $\beta=.18$ and one **common** $c\in\{-.10,-.05,0\}$. The free matrix $G$ has diagonal $1+\beta+c$ at zero; on $\{n,-n\}$ for $n\ge1$ it has diagonal $1\pm c$ and off-diagonal $\beta/\sqrt{16n^2-1}$. Thus $G\ge(1-\sqrt{c^2+\beta^2/15})I$. By (2) it suffices for the four remaining sites that
$$
 \sqrt{c^2+\beta^2/15}+(1+1.9\beta)\sqrt{3\rho}<1 . \tag{3}
$$

## 4. The two contacts

Work at either contact, using its own signs in $a_k=r_k+i t_k$. In both cases $t_1=t_0=0$. Split the matrix $G-H$ into low indices $0,-1$ and high indices $p\ge1,-q\le-2$. In the high block the two diagonal blocks lose at most $\beta\sqrt{.135}\,z$ and $\beta\sqrt{.084}\,v$ from $1+c$ and $1-c$ respectively, by the squared Hilbert–Schmidt estimates with offsets $(5,5),(7,7)$ (minimum field frequencies 2 and 4). The high off-diagonal block has norm at most
$$
 T=\beta/\sqrt{63}+.33v+\beta\sqrt{.22}\,z .
$$
The terms are free reflection ($p=q\ge2$), sign with offsets $(5,7)$ (frequency at least 3), and reflected field with $D_2(k)$ ($t_1=0$). Using $2xy\le x^2+y^2$, the high block dominates $\operatorname{diag}(P I,Q I)$ where
$$
 P=1+c-\beta\sqrt{.135}\,z-T,\qquad Q=1-c-\beta\sqrt{.084}\,v-T .
$$

Assume $P,Q>0$. The low block and the **negative** $B$ of the low-to-high block are
$$
 \begin{pmatrix}1+\beta+c & i r_1 \\ -i r_1& 1-c-\beta t_2/\sqrt3\end{pmatrix},
$$
$$
 \begin{aligned}
 B_{0,p}&=\frac{-\beta\sqrt3\,t_p}{\sqrt{4p+1}},&
 B_{-1,p}&=\frac{t_{p+1}+i r_{p+1}-\beta t_{p-1}-(\beta/\sqrt3)\mathbf1_{p=1}}{\sqrt{4p+1}},\\
 B_{0,-q}&=\frac{\sqrt3((1+\beta)t_q-i r_q)}{\sqrt{4q-1}},&
 B_{-1,-q}&=\frac{\beta t_{q+1}}{\sqrt{4q-1}} .
 \end{aligned}
$$
The correction subtracted in the Schur complement is bounded above in quadratic form by $L=B\,\operatorname{diag}(P^{-1}I,Q^{-1}I)B^*$. Use
$$
 \begin{aligned}
 L_{00}\le X={}&
 \left(\frac{\beta^2}{3P}+\frac{3(1+\beta)^2}{7Q}\right)u^2+
 \left(\frac{3\beta^2}{13P}+\frac{3(1+\beta)^2}{11Q}\right)v^2,\\
 L_{-1,-1}+\beta t_2/\sqrt3\le Y={}&
 \frac{\beta^2}{15P}+\frac{\beta u}{\sqrt3}\left|1-\frac{2}{5P}\right|
 +\left(\frac15+\frac{\beta^2}{13}\right)\frac{u^2}P\\
 &+\left(\frac{1/9+(\beta^2+2\beta)/17}P+
 \frac{\beta^2}{7Q}\right)v^2+\frac{2\beta uv}{13P}.
 \end{aligned}
$$
For $X$, split off $p=q=2$ in the respective sums. For $Y$ the $p=1$ square must be expanded **before** taking absolute values, giving the displayed linear coefficient on combining with the diagonal. In the remaining squares the shift by two gives a cross term bounded by $2\beta uv/(13P)$ at $p=3$; from $p=4$ on use $\sum_{p\ge4}|t_{p-1}t_{p+1}|\le v^2$. Pure squares use the first applicable denominators.

For $L_{0,-1}/(\beta\sqrt3)$ collect adjacent terms indexed by $k\ge2$. They have real and imaginary parts
$$
 d'_k t_k t_{k+1},\qquad
 \frac{t_k r_{k+1}}{(4k+1)P}-\frac{r_k t_{k+1}}{(4k-1)Q},\quad
 d'_k=\frac{1+\beta}{(4k-1)Q}+\frac{\beta}{(4k+5)P}-\frac{1}{(4k+1)P}.
$$
For $k=2$ take the Euclidean norm, bounding the imaginary part by Cauchy–Schwarz with the larger coefficient. For $k\ge3$, the two $P$ terms together are bounded in modulus by $(1+\beta)|a_k a_{k+1}|/((4k+1)P)$ (combine $-t_{k+1}+ir_{k+1}$ then add the shifted term); the $Q$ term is bounded analogously. As $\sum_{k\ge2}|a_ka_{k+1}|\le zv$, this gives
$$
 |L_{0,-1}|\le Z=\beta\sqrt3\,zv\max\left\{
 \sqrt{(d'_2)^2+\max\{1/(9P),1/(7Q)\}^2},
 (1+\beta)\left(\frac1{13P}+\frac1{11Q}\right)
 \right\}.
$$
Since $r_1^2\le1+\delta-z^2$, it suffices that
$$
 A=1+\beta+c-X>0,\quad B'=1-c-Y>0,\quad
 AB'>(\sqrt{1+\delta-z^2}+Z)^2 . \tag{4}
$$
Indeed subtracting $L$ from the low block now gives a positive definite matrix. Equivalently one can complete the square after replacing the high block by its positive diagonal lower bound.

## 5. Rational cover for the Gaussian bound

Run **python3 -IBS submission/certify.py**. The following describes the entire domain and rounding rules of this finite part of the proof.

* The square $[0,1]^2$ contains the first-quadrant region $\rho\ge0$. Discard a closed box only if its lower left corner already has $\rho<0$. On the remaining boxes test the three $c$ choices, accepting if **one** proves (3), $P,Q>0$ and (4) throughout. Otherwise quarter and recurse; reaching depth 16 without proof is an error.
* Use exact fractions and round each needed square root upward to the next multiple of $10^{-8}$ by integer square root. In (3) bound $\rho$ at the lower corner. Obtain lower bounds on $P,Q$ at the upper corner. For upper bounds use the lower corner, adding $10^{-6}$ to each computed result. This covers the rounding loss: $z<2$, each coefficient root in $P,Q$ is at most 1, and each product of two rounded roots has error below $4\cdot10^{-8}$. There are at most three rounded terms in either expression.
* Use upper $u,v$ in $X,Y,Z$, lower $u,v$ in $\sqrt{1+\delta-z^2}$ and lower $P,Q$ in positive reciprocal terms. For $|1-2/(5P)|$ take the larger absolute endpoint. Enclose $d'_2$ by subtracting the largest possible negative-term magnitude from the smallest positive sum and conversely. Take the larger squared endpoint. These bounds require no assumption of monotonicity for the determinant itself.

The terminal cover has **14,419 leaves**, including discarded boxes, and maximum depth **10**. This contradicts the joint identity and proves the Gaussian claim. The subdivision is in two amplitude norms, with no temporal discretization or Fourier cutoff.

## 6. A gap from the contact set

Return to an arbitrary strict history of finite Gaussian action; the small-action assumption of Sections 2–5 is dropped. As in Wang's [rate comparison](https://github.com/wjw12/openrsi-two-triangles/blob/b9b6244bb91f04a35ecc4ff9ab052bc39b0d3dbb/rates.md), compare the two functionals on the **same** history, but use the contact set of Section 2 rather than the entire site-time volume. Write
$$
 g(s)=s-l_P(\sqrt{2s}),\qquad
 g'(s)=1-\frac{\operatorname{arsinh}\sqrt{2s}}{\sqrt{2s}},\qquad
 g''(s)=\int_0^1 \frac{t^2\,dt}{(1+2st^2)^{3/2}} .
$$
These formulas extend by continuity to zero. Thus $g$ is increasing, convex and nonnegative. In $A_G(f)-A_P(f)$ we can drop noncontacts and replace $f$ by $\sigma f$ to get a lower bound. On the contacts, by Parseval and (1), scaled Gaussian cost is at least $D_m=\pi^2(m-1)/m$. Jensen gives a gap at least
$$
 3m\,g(D_m/(3m))>.502\qquad (3\le m\le6).
$$

For a contact pair, let $w=\sigma(f_1-f_2)/2$ in **physical field units**, viewed as a function of angle. Even convexity of $t\mapsto g(t^2/2)$ shows the gap is at least $6\langle g(w^2/2)\rangle$, using period average. After shifting the origin put
$$
 w=2\sqrt{x}\cos\tau+h,\quad h_{\pm1}=0,\qquad y=\langle h^2/2\rangle.
$$
The weighted radius condition on the pair gives
$$
 x+F_2 y\ge(2\pi/3)^2\kappa=\pi^2/12>S_0=.822 .
$$
Indeed the positive Fourier coefficients of $w$ are $(2\pi/3)\sqrt\kappa\,a_k$, and $y$ also includes the nonnegative mean contribution. With $s=w^2/2$ we have
$$
 \langle s\rangle=x+y,\qquad
 \langle s\cos 2\tau\rangle\ge x/2-\sqrt{xy}-y.
$$
The cross term is $\sqrt x\langle h(\cos3\tau+\cos\tau)\rangle$ and only the third harmonic contributes.

Set $q=g'(S_0)$ and $b=.023$. The elementary inequalities needed are
$$
 .167<q<.168,\qquad g(S_0)>.0792,\quad
 g'(1.1)>.191,\qquad g''(1.1)>.1 .
$$
Since $g''$ is decreasing, completion of the square gives for $0\le s\le1.1$ and $|\eta|\le b$
$$
 g(s)\ge g(S_0)+(q+\eta)(s-S_0)-\eta^2/.2.
$$
This holds also for larger $s$ by the slope bound at $1.1$ and convexity. Put $\eta=b\cos2\tau$. For $e=.007$ we have
$$
 q(x+y)+b(x/2-\sqrt{xy}-y)\ \ge\ (q+e)(x+F_2 y).
$$
Indeed the difference is a positive quadratic form in $\sqrt x,\sqrt y$:
$b/2-e>0$ and $(b/2-e)(.167(1-F_2)-b-e F_2)>(b/2)^2$.
Averaging the tilted inequality now gives
$$
 6\langle g(s)\rangle>6(.0792+e S_0-b^2/.4)=.501789 .
$$
For every original strict history considered, its jump action is finite since $l_P\le l_G$, and at least $I_P$. Taking a Gaussian minimizing sequence gives $I_G-I_P\ge .501789$. This does not require a common optimizer or a finite Gaussian cost for arbitrary jump histories.

**Arithmetic.** Run **python3 -IBS submission/gap.py**. It uses $\pi>3.14159$ by the alternating series in Machin's formula, rational square root brackets of width $10^{-10}$, and $\operatorname{arsinh}x=2\operatorname{artanh}t$ with $t=x/(1+\sqrt{1+x^2})$. After powers through 39 the error is bounded by $2t^{41}/(41(1-t^2))$. To check curvature it uses $(\operatorname{arsinh}x-x/\sqrt{1+x^2})/x^3$ at $x=\sqrt{2.2}$. This part is independent of the Gaussian certificate.

**Sources.** Jiewen Wang, [statement and results](https://github.com/wjw12/openrsi-two-triangles/blob/b9b6244bb91f04a35ecc4ff9ab052bc39b0d3dbb/problem.md), [overview and witnesses](https://github.com/wjw12/openrsi-two-triangles/blob/b9b6244bb91f04a35ecc4ff9ab052bc39b0d3dbb/README.md), and the frequency, reflection and rate notes linked above, all at revision b9b6244 of the materials for issue 2385.
