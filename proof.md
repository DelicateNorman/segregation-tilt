# Can a single tilt predict the whole column?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

18 December 2026. Equal contributions as problem proposers. Supporting results for review.

We ask a new question about Trewhela's two-size segregation automaton [1]. At complete dephasing its stationary configuration law is known exactly. Does a single effective potential still recover that law, in total variation, in the weakly biased large-column limit at fixed partial dephasing? An agreement of mean heights alone would be much weaker.

![Left: the only possible coefficient. Three highlighted values are enclosed by interval arithmetic. Right: boundary corrections to the linear response at finite size. The field phase refers to a small grain; the large-grain convention in the source differs by a scalar in the propagator.](tilt.png){width=100%}

**What we prove.** At fixed positive dephasing the entire stationary state approaches its occupation diagonal in trace norm. We find a computable coefficient $K$ that is *necessary* for a canonical limit, even at a single fixed nonzero macroscopic drive. The same $K$ gives the correct full-state derivative at zero drive up to a vanishing absolute trace-norm error. At nonzero drive we obtain a bound on the steepness of every limiting concentration profile.

The coefficient is not generally the fully dephased one. We enclose a nonmonotone response to dephasing using an infinite-column recurrence with a geometric tail. Finite columns need not approach the proposed law monotonically. **Convergence of the diagonal law at fixed nonzero drive is unresolved.** We study the automaton, not a proposed quantum mechanism for physical grains.

\newpage

## 1. Model and question

Let $N$ be even, with sites $0,\ldots,N-1$ from bottom to top, and exactly $m$ small particles. A small particle is 1, a large one 0. Use one pass per period in [1, Eqs. (1)–(5)]. Fix $0<\theta<\pi/2$, $c=\cos\theta$, $s=\sin\theta$, $0<d<1$, $u=e^{ig}$ and $\lambda>0$. The segregation probability is $p=1-e^{-\lambda/N}$.

Update disjoint pairs $(j,j+1)$ with even $j$, then those with odd $j$. In each matching do, in order:

1. Conjugate by the exchange unitary, identity on 00 and 11 and $V=\left(\begin{smallmatrix}c&-is\\-is&c\end{smallmatrix}\right)$ on $(10,01)$.
2. On each touched site multiply the off-diagonal entries in that site's basis by $d$, i.e. apply $d\,{\rm id}+(1-d)\Delta_j$ with $\Delta_j$ complete pinching in the occupation basis. In [1], $d=e^{-2\gamma}$.
3. On each pair apply the channel with Kraus operators
$$
 L_0=I+(\sqrt{1-p}-1)|01\rangle\langle01|,\qquad
 L_1=\sqrt p\,|10\rangle\langle01| .
$$

Finally conjugate by $u^{\mathcal H}$ where $\mathcal H=\sum_j j n_j$ and $n_j$ projects onto small occupation. This is the end-of-period gravitational phase of [1] up to a scalar. There is no wraparound bond. Write $\rho$ for the stationary density matrix just before the even matching, and $P=\Delta\rho$ for its occupation law, identifying laws with diagonal matrices. Use $\|A\|_1=\operatorname{tr}|A|$.

**Question.** For each $(\theta,d,g)$ does there exist one constant $0<k<\infty$ such that for every fixed $\lambda>0$ and every $m/N\to a\in(0,1)$,
$$
 \tfrac12\|P-\pi_k\|_1\longrightarrow0,\qquad
 \pi_k(x)=Z^{-1}\exp[-\beta_k\mathcal H(x)],\quad
 \beta_k=\log(1+k(e^{\lambda/N}-1))                                    \tag{1}
$$
on the fixed-composition sector? The letter $k$ here is a tilt coefficient, not the pass count in [1]. At $d=0$, [1, Eqs. (6)–(9)] gives equality at every size with $k=1/s^2$: the ratio of downward to upward transition probabilities is $1+p/[s^2(1-p)]$. Each matching preserves this measure. For partial dephasing we cannot apply that argument.

**Existence and uniqueness.** A power of the period channel sends every trace-one input above a common positive multiple of the sector identity in operator order. Indeed, select complete pinching at every dephasing. This branch has positive weight. After the first even exchange and pinching the state is diagonal. Thereafter both directions of each heterogeneous swap and all self loops have positive probabilities. By using one desired adjacent swap at a time and padding by self loops, a fixed number of periods suffices to reach every configuration from every configuration with positive probability. The minimum over the finite list is positive. This implies strict trace-distance contraction for that power: apply the common lower bound to the normalized positive and negative parts of each traceless Hermitian difference. Thus the stationary state is unique; existence also follows by averaging iterates. This works at $p=0$ and at $d=0$ too. At $p=0$ the fixed state is maximally mixed on the sector.

## 2. An entropy budget for the entire column

Let $h_j=\operatorname{tr}(\rho n_j)$. During one period the expectation of the particle number on $[0,j]$ can change only at bond $j$, which acts once. Its net change is zero. Thus each matching, including its final segregation, preserves every one-site mean at stationarity.

Write $S(\sigma)=-\operatorname{tr}\sigma\log\sigma$. For either matching let $\mathcal A$ be its final product of segregation channels, with input $\sigma$ and output $\tau$. Relative entropy data processing with reference the sector identity (or identity divided by dimension) gives
$$
 S(\sigma)-S(\tau)\le\operatorname{tr}\tau\log\mathcal A(I)
 \le p\sum_{j\ {\rm active}}(h_j-h_{j+1}).
$$
Indeed $\mathcal A(I)$ is a product of commuting factors $I+p(n_j-n_{j+1})$ restricted to the sector, and $\log(1+x)\le x$. The two matching bounds telescope. Unitaries preserve entropy, so the **sum of both dephasing gains** is at most
$$
 p(h_0-h_{N-1})\le p.                                                 \tag{2}
$$
In particular there is no factor $N$ on the right.

We detail how this controls a global norm rather than just individual coherences. For any subset $A$ of sites put $J_A(\sigma)=S(\Delta_A\sigma)-S(\sigma)=D(\sigma\Vert\Delta_A\sigma)$, with $\Delta_A$ pinching every site of $A$. We use relative entropy monotonicity [6]; trace Pinsker $\|\sigma-\Delta_A\sigma\|_1^2\le 2J_A(\sigma)$ follows by measuring the positive spectral projection of the difference and applying classical Pinsker.

The gain of dephasing on $A$ is at least $(1-d)J_A(\sigma)$. In fact the output averages $\Delta_B\sigma$ with each site retained in $B\subset A$ independently with probability $1-d$. Entropy is concave. In any fixed site order the entropy increment of a selected pinching is no smaller than its increment after *all* earlier pinchings, by data processing and commutation. Taking expectations proves the estimate.

Also $J_A$ cannot increase under a channel commuting with $\Delta_A$. Segregation commutes with pinching any subset: the diagonal Kraus operator commutes, and a site phase flip only changes the jump by a sign. Thus the state after the even matching has $J_{\rm all}\le p/(1-d)$. In the odd matching only the interior is touched. The two endpoints retain their joint pinching bound through this matching, and the interior has its own bound after dephasing. Since $J_{\rm all}\le J_{\rm ends}+J_{\rm interior}$ by the same increment argument, the final phase gives
$$
 \|\rho-P\|_1\le 2\sqrt{p/(1-d)}.                                    \tag{3}
$$
The same order holds just after either exchange unitary, before its dephasing, by applying the gain estimate to its input to dephasing and including the idle endpoints where needed. The estimate applies after dephasing as well. In particular (1) is equivalent to the trace-norm version for the full stationary state.

## 3. Local swaps and the exact zero-current equation

Let $P_j$ denote the probability of 01 at bond $j$ in $P$, and let $A_j$ denote the probability of 01 there **just before** its segregation step. Uniformly in the bond,
$$
 A_j=P_j+O(\sqrt p),\qquad |A_{j+1}-A_j|=O(\sqrt p).                   \tag{4}
$$
Here and below constants may depend on the fixed angles and dephasing.

To see this, in either matching let $D$ be the diagonal law at its input and $U$ its product exchange. By (3) and its intermediate versions $UDU^\dagger$ is within $O(\sqrt p)$ in trace norm of a diagonal matrix. Its commutator with the on-site sign $Z_j=I-2n_j$ therefore has trace norm $O(\sqrt p)$. Undo $U$. For each active pair starting at $j$,
$$
 \|[D,U^\dagger Z_j U]\|_1=2sc\|D-\tau_j D\|_1 ,
$$
where $\tau_j$ swaps the two occupations in the law. This follows on each two-dimensional heterogeneous block by direct multiplication. Hence each such swap changes $D$ by $O(\sqrt p)$.

On any fixed number of sites the change of the occupation law in the matching is $O(\sqrt p)$, uniformly in location. Replacing the input by $D$ costs that much. The resulting diagonal just after exchange is obtained by independent swaps with probability $s^2$, and only finitely many pairs touch the observed sites. Each of those swaps has the bound just proved. Dephasing leaves occupations alone and the final jumps add $O(p)$ per observed pair. Consequently local marginals of $P$ are invariant to $O(\sqrt p)$ under any fixed finite list of neighboring swaps, including odd swaps by comparison with the odd input law on the relevant sites. This proves (4) and approximate exchangeability on every block of fixed length.

**One-particle variables.** Set $a_i=(\prod_{k<i}Z_k)|0\rangle_i\langle1|$, with identities elsewhere, and $M_{ij}=\operatorname{tr}(\rho\,a_j^\dagger a_i)$, using the state at the time in question. Its diagonal is the occupation vector. In one matching exchange conjugates $M$ by the one-particle block unitary with blocks $V$. Indeed the many-particle exchange is its exterior power: adjacent moves have no intervening sign and the doubly occupied block has determinant one. Equivalently this follows by conjugating the displayed string operators. Pinching noise multiplies each off-diagonal entry by $d$ for each of its two endpoints touched. The final phase multiplies it by $u^{i-j}$.

For an active bond $j$, put $b=\operatorname{Im} M_{j,j+1}$ on entry and $f_j=p A_j$. The exchange changes its lower occupation by $-s^2(h_j-h_{j+1})-2sc b$. The final jump adds $f_j$. Hence
$$
 h_j-h_{j+1}=s^{-2} f_j-2(c/s)b .                                    \tag{5}
$$
The imaginary part immediately after the unitary is $(c^2-s^2)b+sc(h_j-h_{j+1})=-b+(c/s) f_j$; the real part stays fixed.

## 4. A stable recurrence and the bulk coefficient

Put $t=c/s$ and work with the strictly upper triangle $z$ of $M/t$, as a real Hilbert space with norm squared $\sum_{i<j}|z_{ij}|^2$. In matching $a=0,1$ define $Q_a$ as follows:

- For each matched internal entry $z_{j,j+1}$ take its complex conjugate.
- For a rectangle joining distinct blocks of the matching (including any idle singletons), multiply on the left by its row block of the one-particle unitary and on the right by the adjoint of its column block.

This real-linear map is an isometry. Let $E_a f$ insert $if_j$ in the matched entries and zero elsewhere. Let $D_a$ multiply an entry by $d$ per touched endpoint, and $G_a$ apply the height phase for odd updates only. Then
$$
 z_{\rm next}=G_a D_a(Q_a z+E_a f)+e_a,\qquad
 \max_{i<j}|(e_a)_{ij}|=O(p^{3/2}).                                  \tag{6}
$$
Indeed (5) already handles the exchange exactly. For the remaining effect of segregation on an off-diagonal string $a_j^\dagger a_i$, the adjoint differs from the identity by an operator of norm $O(p)$: all pairs except those meeting $i,j$ act on identity or the conserved pair parity. On each of the at most two relevant pairs $L_0-I=O(p)$ and the jump term is $O(p)$. This difference has zero diagonal since segregation preserves diagonal states. Apply the trace estimate just before segregation, giving $O(p^{3/2})$ in expectation. This argument does not assume an exact free-fermion evolution of the biased channel.

**Infinite column.** On the integer line take arrays invariant under joint translation by two sites, with norm squared
$$
 \sum_{i=0,1}\sum_{l\ge1}|z_{i,i+l}|^2 .
$$
The maps $Q_a$ are still isometries: sum complete rectangles using the two sites in one matching cell as row representatives, and the one internal entry. In this norm $E_a\mathbf 1$ has length one. Set $r=d^2$. In the bulk $D_a=rI$. Define the unique two-phase periodic solution $z^0,z^1$ by
$$
 z^{1-a}=rG_a(Q_a z^a+E_a\mathbf 1),\qquad a=0,1.                     \tag{7}
$$
Each half-step contracts by $r$. In particular $\|z^a\|\le r/(1-r)$. With $b_a=\operatorname{Im}z^a_{a,a+1}$ put
$$
 k_a=s^{-2}-2t^2 b_a,\qquad K=(k_0+k_1)/2=1+t^2(1-b_0-b_1).            \tag{8}
$$
This construction involves no density or macroscopic bias. The norm identity
$$
 \|z^{1-a}\|^2=r^2(\|z^a\|^2+1-2b_a)
$$
gives $K>1$ for $0<r<1$: the sum of the squared norms is positive by the nonzero source. At $r=0$ we recover $K=1/s^2$.

**Why this bulk limit applies.** Products of $\ell$ successive homogeneous maps in (6) have norm at most $r^{\lfloor\ell/2\rfloor}$ in a finite column, since all sites are touched in the even matching. This controls arbitrarily long histories. For a *single output entry*, looking back $\ell$ layers involves only index pairs whose two endpoints are within $\ell$ sites of the original endpoints. Thus the row applied to an array bounded entrywise by $B$ gives at most
$$
 B(2\ell+1)r^{\lfloor\ell/2\rfloor}
$$
by Cauchy–Schwarz on this finite neighborhood (use $0^0=1$). The same estimate holds in the full-line geometry for a fixed finite history by placing the neighborhood in a sufficiently long finite column. The summable bound lets us unroll (6) backwards from the periodic stationary state. In particular $\sup |z_{ij}|=O(p)$ and (5) gives $\sup |h_j-h_{j+1}|=O(p)$ including at the ends.

For $j$ of parity $a$, at distance $R_j=\min(j,N-2-j)$ from the nearest end bond, compare the incoming entry to $p A_j z^a_{a,a+1}$. Before the backward neighborhood touches an end, (4) changes the source by at most $O(p^{3/2}(1+\ell))$ when replaced by the frozen value $p A_j$. After it reaches an end, use $O(p)$ for both sources. The error terms in (6) already have the smaller bound uniformly. Summation of the geometric tails therefore yields, for some $\eta<1$ depending on $d$,
$$
 h_j-h_{j+1}=p\,k_a A_j+O(p^{3/2}+p\eta^{R_j}).                       \tag{9}
$$
For example any $\eta\in(d,1)$ absorbs the polynomial factors. All bounds concern fixed $0<d<1$; no uniform claim as $d\to1$ is made.

## 5. What is forced at fixed macroscopic bias

By (4) and (9), pairing adjacent even and odd bonds removes the alternating coefficient. For any interval of bonds, uniformly in its endpoints,
$$
 h_i-h_l=pK\sum_{j=i}^{l-1}P_j+O(N^{-1/2}),\qquad 0\le i<l<N.        \tag{10}
$$
The accumulated errors are $O(Np^{3/2}+p)$, including any unpaired bond.

**Necessity, without differentiating a limit.** Suppose (1) holds for even one fixed $\lambda>0$ and one sequence of nondegenerate compositions. For $\pi_k$ the probability of 10 on each bond is $e^{\beta_k}$ times that of 01. Taking the difference and summing gives
$$
 h_0^{\pi_k}-h_{N-1}^{\pi_k}
   =(e^{\beta_k}-1)\sum_{j=0}^{N-2}\pi_k(01\text{ at }j).
$$
Both the endpoint difference and the bond average are bounded observables, so (1) permits comparison with (10). The average on the right is bounded away from zero. Indeed any ordered pair of distinct sites can be moved to any other by at most two transpositions. Weights change by a factor at most $\exp(2N\beta_k)$, uniformly bounded, and the average probability of 01 over all ordered distinct sites is $m(N-m)/(N(N-1))$. As $Np\to\lambda$ and $N(e^{\beta_k}-1)\to k\lambda$, we obtain $k=K$.

**Equivalent convention.** Replacing $\beta_k$ by $k\lambda/N$ does not change the limit question. Their difference is $O(N^{-2})$. Along the intervening exponential family the derivative of its law in $\ell^1$ norm is at most $\sqrt{\operatorname{Var}\mathcal H}=O(N^{3/2})$. Indeed the distinct occupations have nonpositive covariance: remove two sites from the positive weights and write $e_j$ for the remaining elementary symmetric sums, zero outside range. Comparing the products of the 11 and 00 probabilities and the 10 and 01 probabilities reduces to $e_{m-2}e_m\le e_{m-1}^2$ by Newton's inequalities. Since the height coefficients are nonnegative, the sum of the individual variances weighted by squared heights suffices. The resulting difference is $O(N^{-1/2})$ even in total variation.

**Profile bound without assuming (1).** Linearly interpolate $h_j$ at $j/N$, extending constantly over the last cell. These profiles are uniformly Lipschitz by section 4. Every uniform subsequential limit $h$ has mean $a$ and satisfies
$$
             0\le -h'(x)\le K\lambda h(x)(1-h(x))
             \quad\text{for almost every }x\in(0,1).                    \tag{11}
$$
The lower bound follows from (10). For the other bound fix a block length $b\ge2$. By local exchangeability from section 3, for a block containing the bond $j$, $P_j$ differs by $O_b(\sqrt p)$ from the average probability of 01 on ordered distinct sites of this block. For the block's random fraction $X$ of ones this average is
$$
 \frac{b}{b-1}\mathbb E[X(1-X)]
 \le \frac b{b-1}\mathbb E[X](1-\mathbb E[X]).
$$
The block mean differs from $h_j$ by $O(bp)$; after the limit in (10) let $b\to\infty$. The resulting interval inequality proves (11). The logistic equation would require equality in the upper bound. A persistent block-density variance would work against saturation.

## 6. The full-state derivative at zero bias

The following is an absolute trace-norm estimate, with the derivative taken **before** the large-size limit. Write $\rho_N(\lambda)$ and $\pi_K(\lambda)$ for the two states, keeping $m$ fixed for each $N$. We claim
$$
 \left\|\left.\frac{d}{d\lambda}\big(\rho_N(\lambda)-\pi_K(\lambda)\big)
 \right|_{\lambda=0^+}\right\|_1=O(N^{-1/2}).                          \tag{12}
$$
The stationary equation on traceless perturbations is invertible at zero by section 1. Its coefficients extend analytically to $p$ near zero (the two square roots of $p$ in the jump term combine), so the derivative exists.

Let $\mathcal D=\binom Nm$ and $\mathcal L(H)=\sum H_{ij}a_i^\dagger a_j$. The derivative of the state with respect to $p$ at zero has the form $\mathcal L(H)/\mathcal D$ with $H$ a traceless Hermitian one-particle matrix. Indeed, exchange and the phase conjugate $H$ by the corresponding one-particle unitaries, and dephasing damps its off-diagonal entries as above. The derivative source from the matching's jump channel on the maximally mixed state is
$$
 \mathcal D^{-1}\sum_{j\ {\rm active}}(n_j-n_{j+1}).
$$
Thus the traceless one-particle image is invariant under the homogeneous action and contains the source. The unique differentiated solution lies in that image by inversion there. The lift is injective for $1\le m<N$: diagonalize $H$ and compare all sums of $m$ of its eigenvalues.

**Finite response matrix.** The diagonal of $H$ returns each period and has a local conservation law on every matching. The prefix argument of section 2 now applies directly to this diagonal. Hence (5) holds for $H$ in place of $M$, with $f_j=1$ because the matching adds one to the lower diagonal entry and subtracts one from the upper. The off-diagonal recurrence (6) on $H/t$ is now exact with that unit source and no error. The absence of a jump correction there is specific to linearization about the identity.

The norm of the source on the whole finite triangle is $O(\sqrt N)$. The homogeneous product bound in section 4 gives the same bound for the Frobenius norm of the off-diagonal part of $H$. The finite versus infinite entry comparison with constant forcing gives
$$
 H_{jj}-H_{j+1,j+1}=k_{j\bmod 2}+O(\eta^{R_j}).
$$
The alternating part has bounded partial sums, as do the two end corrections. Using trace zero, we get
$$
 H_{jj}=-K(j-(N-1)/2)+O(1)
$$
uniformly in $j$. Thus $H-H_*$ has Frobenius norm $O(\sqrt N)$ for the traceless diagonal comparator $H_*$ with entries $-K(j-(N-1)/2)$.

For any traceless Hermitian $B$, diagonalization and sampling $m$ eigenvalues without replacement give
$$
 \mathcal D^{-1}\operatorname{tr}(\mathcal L(B)^2)
 =\frac{m(N-m)}{N(N-1)}\operatorname{tr}(B^2).
$$
Indeed single and double inclusion probabilities are $m/N$ and $m(m-1)/(N(N-1))$. The normalized trace norm of the lift is bounded by the square root of this expression. At zero $dp/d\lambda=1/N$ and $d\beta_K/d\lambda=K/N$, so the derivative difference in (12) is exactly $\mathcal L(H-H_*)/(N\mathcal D)$. This proves (12).

The same sampling identity shows that the derivative of the one-site occupations is $m(N-m)H_{jj}/[N^2(N-1)]$. Hence at $j/N\to x$ it converges to $K a(1-a)(1/2-x)$. This explains how (8) can be measured in linear response. Neither the radius of validity of linearization nor a uniform control of its higher-order errors follows from this calculation.

## 7. Enclosures and independent computations

**Bulk.** Iterate (7) for $M$ half-steps from zero, with $M$ even, inspecting the inputs to the last two half-steps. The initial stationary norm is at most $r/(1-r)$, so the error in (8) is at most
$$
             t^2 r^{M-1}(1+r)/(1-r) .
$$
A source starts at separation one and each layer increases the separation by at most two. Thus this finite iteration has no spatial cutoff error. **bulk.py** uses parity and separation as indices. In particular, for a cross-block entry $(i,j)$ with partner displacements $e,h\in\{-1,1\}$, it computes
$$
 c^2 z_{ij}+s^2 z_{i+e,j+h}
 +isc(z_{i,j+h}-z_{i+e,j})
$$
before the damping and phase. For $(c,s)=(4/5,3/5)$, $u=(3+4i)/5$, $M=128$, complex balls at 256-bit working precision give

| $d$ | Lower bound on $K$ | Upper bound on $K$ |
|---:|---:|---:|
| 0 | 2.77777777 | 2.77777778 |
| 0.5 | 2.70572132 | 2.70572133 |
| 0.7 | 2.61324731 | 2.61324732 |
| 0.9 | 3.57010697 | 3.57010698 |

In particular the response is nonmonotone. This is a statement about the derivative limit in section 6, not an extrapolation of a short column's segregation index. For each positive retention above the same check with just two half-steps fails to certify the bracket.

**Direct response.** For small columns **response.py** separately constructs the full superoperator at $p=0$ on occupation matrix units and solves its differentiated fixed point equation. It compares the result, multiplied by $\mathcal D$, with the fermionic lift of the reduced matrix. For 18 choices of size, particle count and parameters (including $N=5$ as an extra boundary test) the maximum entry discrepancy was below $6\times10^{-14}$. Reversing the complex orientation of the lift gives an error above 0.55 in a six-site test. These are floating consistency checks.

**Nonzero drive.** For $\lambda=1$, $m=N/2$ and the same angles, **finite.py** constructs the period map $\Phi$ on matrix units. It solves
$$
 (I-\Phi+\mathcal P)\rho=I_{\rm sector}/\mathcal D,\qquad
 \mathcal P X=(\operatorname{tr}X)I_{\rm sector}/\mathcal D
$$
using complex balls. Section 1 ensures invertibility on traceless matrices and the trace condition fixes normalization. The resulting total variation distance in (1), with the interval for $K$ propagated through the weights, obeys for $d=0.9$
$$
 0.02626<{\rm TV}_2<0.02627,\qquad
 0.04229<{\rm TV}_4<0.04230.
$$
This rules out monotone decrease from the first even size. **column.py** instead iterates the channel by row and column rotations up to $N=8$, with a residual stopping test. Neither a small residual alone nor the observed finite trend certifies a limit.

## 8. What remains

The diagonal law could have many small biases that are invisible to (10)–(12) yet detectable jointly. One sufficient positive route is to prove $D(P\Vert\pi_K)\to0$. For a disproof it suffices to give a sequence of occupancy events with a probability gap bounded away from zero along a subsequence, for fixed angles, fixed $\lambda>0$ and a limiting composition strictly between zero and one. Section 5 precludes fitting another constant to remove the gap. Neither argument is supplied here.

**Related settings.** The height tilt and its classical fluctuation context occur in [2,3]. The coherent open-boundary model [4] and stochastic quantum exclusion questions [5, Sec. 5] concern different dynamics or different notions of stationary law. Our question concerns the full fixed-composition occupation distribution of the deterministic channel of [1] at one pass per period. It does not ask for the experimental classical analogue discussed in [1, Sec. 5].

## References

1. T. Trewhela, [An open quantum cellular automaton for particle-size segregation: from an exact exclusion process to dephasing-assisted remixing](https://arxiv.org/pdf/2606.20921v2), 10 December 2026. Sections 2, 4 and 5, especially Eqs. (1)–(10), Fig. 5 and Appendices A–C. Source of the update rule and exact classical comparator.
2. C. Labbé and H. Lacoin, [Mixing time and cutoff for the weakly asymmetric simple exclusion process](https://arxiv.org/pdf/1805.12213v1), 2018, Eqs. (3)–(4). Classical reversible distribution with the opposite orientation.
3. C. Labbé, [On the scaling limits of weakly asymmetric bridges](https://arxiv.org/pdf/1609.05617v2), 2018, Sec. 1.1 and Theorem 1. Equilibrium profile and fluctuations in the classical bridge setting.
4. K. Temme, M. M. Wolf and F. Verstraete, [Stochastic exclusion processes versus coherent transport](https://doi.org/10.1088/1367-2630/14/7/075004), New J. Phys. 14, 075004 (2012); [preprint](https://arxiv.org/pdf/0912.0858v2), boundary-driven exclusion and coherent hopping.
5. G. Barraquand and D. Bernard, [Introduction to quantum exclusion processes](https://arxiv.org/pdf/2507.01570v3), 25 September 2026, Sec. 2, Remark 2.4 and Sec. 5. Stationary measures of stochastic quantum dynamics are distinct from the fixed point of our averaged discrete update.
6. L. Gao and C. Rouzé, [Complete entropic inequalities for quantum Markov chains](https://arxiv.org/pdf/2102.04146v3), 2021, introduction and Sec. 2.1, for relative entropy, data processing and conditional expectations.
