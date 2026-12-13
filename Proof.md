# Weighted flips: composition and finite shareability

## 1. Conventions and duality

Write $E_{ij}=|i\rangle\langle j|$, $P_x=xx^*$ and
$J_T=\sum E_{ij}\otimes T(E_{ij})$. Complete positivity (CP) means
$J_T\ge0$, trace preservation (TP) means $\operatorname{Tr}_2 J_T=I$,
and PPT additionally requires $J_T^{T_2}\ge0$. The link product is

$$J_{ST}[ia,jb]=\sum_{u,v}J_T[iu,jv]J_S[ua,vb].$$

An extension to $k$ outputs is positive and has the prescribed marginal
on the input and each one of the outputs. Permutation averaging preserves
these conditions. A channel is antidegradable exactly when it has a
two-output extension: applying a degrading channel to the environment gives
one direction. Conversely, dilate the joint channel to an isometry. Viewed
as a dilation of the first marginal, it factors through a minimal dilation
by an isometry on the environment. That isometry followed by discarding
the ancillary system recovers the second marginal from the environment.

The cone of pairs of marginals of positive matrices is closed: converging
pairs bound the traces, hence the norms, of any chosen positive preimages.
Separation of $(J,J)$ from this cone gives a pair $(X,Y)$ whose adjoint
lift $X_{AB_1}+Y_{AB_2}$ is positive and whose pairing with $(J,J)$ is
negative. Here lifts have identities on omitted systems. Averaging with
the swapped lift gives the equivalent test

$$M(W)=W_{AB_1}+W_{AB_2}\ge0,\qquad \operatorname{Tr}(WJ)<0,
\qquad W=(X+Y)/2.$$

Indeed the pairing with any extension would be twice the negative score.
Positivity is on the **whole** tensor product; restricting just to symmetric
vectors is not the general dual test.

## 2. A composition obstruction with intermediate mixing

For zero-diagonal Hermitian $H$ and zero-diagonal entrywise nonnegative $P$,
let $T(H,P)$ have Choi matrix

$$\sum_i |ii\rangle\langle ii|+\sum_{i\ne j}P_{ij}|ij\rangle\langle ij|
 +\sum_{i\ne j}H_{ij}|ij\rangle\langle ji|.$$

CP is equivalent to $P_{ij}P_{ji}\ge |H_{ij}|^2$ by two-dimensional
blocks. PPT then means $I+H\ge0$. Assume $\|H\|_{\mathrm{op}}\le1$; for bipartite
support this is automatic from PPT since conjugation by the sign of the
bipartition negates $H$. To make a channel precompose with conjugation by
$\operatorname{diag}((1+\sum_j P_{ij})^{-1/2})$. This is an input filter,
not necessarily a scalar.

**Theorem 1.** Let $T(H,P)$ and $T(G,Q)$ satisfy CP and the two operator
norm bounds above, possibly in different dimensions. Let $\mathcal K$ be CP
with a Kraus representation in which each matrix $K$ satisfies

$$H_{ij}K_{li}\overline{K_{lj}}=0,\qquad
 G_{lk}K_{li}\overline{K_{ki}}=0\quad\text{for all indices}.$$

Then $T(G,Q)\mathcal K T(H,P)$ has a separable Choi matrix. This also holds
for the TP-normalized factors. In particular, for two bipartite flip graphs
one may mix arbitrarily within each part, including independent dense
unitaries, or exchange the parts. Each Kraus operator may choose its own
assignment. The normalized composition, when TP, is entanglement breaking
(EB) and antidegradable, even if neither factor is antidegradable.

The conditions say that each row and column support is independent in the
corresponding graph. They do not require the intermediate channel to be
diagonal-unitary covariant. The second input filter can be absorbed into
the rows of $K$ and the first acts locally on the final Choi matrix.

**Proof.** Work with one Kraus operator. Put $D_i=\operatorname{diag}_j P_{ji}$,
$L_i=\operatorname{diag}_k |K_{ki}|^2$, and write $e_i$ for basis vectors.
The support assumptions kill terms with exactly one flip. The part involving
$Q$ is diagonal nonnegative, with entry at $ik$ equal to
$\sum_{j,l}(\delta_{ij}+P_{ij})|K_{lj}|^2Q_{lk}$. The rest is

$$\sum_i(E_{ii}+D_i)\otimes L_i + C,\qquad
C=\sum_{i,j,l,k}H_{ij}G_{lk}K_{lj}\overline{K_{ki}}|ik\rangle\langle jl|.$$

For each $i,l$ define

$$v_j=\overline{H_{ij}K_{lj}},\qquad w_k=G_{lk}\overline{K_{ki}},\qquad
c=\sum_j P_{ij}|K_{lj}|^2.$$

Denote these by $v_{il},w_{il},c_{il}$ when summing. We have

$$P_v\le cD_i,\quad \sum_l P_{w_{il}}\le L_i,\quad
\sum_i P_{v_{il}}\le \operatorname{diag}_j|K_{lj}|^2.$$

The first follows by weighted Cauchy–Schwarz using
$|H_{ij}|^2/P_{ji}\le P_{ij}$, dropping zero denominators whose numerators
vanish. The other two are diagonal congruences of the contraction bounds
on the column Gram matrices or their conjugates.

For $c>0$ average the product projector on

$$(e_i+zv/\sqrt c)\otimes(w+\bar z\sqrt c\,e_l)$$

over the fourth roots of unity. This gives the cross term
$|i,w\rangle\langle v,l|$ and its adjoint, plus

$$E_{ii}\otimes P_w + P_v\otimes E_{ll}
 + c E_{ii}\otimes E_{ll} + (P_v/c)\otimes P_w.$$

Add the separable slack $(D_i-P_v/c)\otimes P_w$. For $c=0$, $v=0$;
use just $(E_{ii}+D_i)\otimes P_w$. After summation the cross terms
give $2C$ because $C=C^*$. The first and modified last terms can be
completed to $\sum_i(E_{ii}+D_i)\otimes L_i$ by adding product slacks.
The second terms can be completed to $\sum_i E_{ii}\otimes L_i$ by the
third inequality. The third terms already sum to $\sum_i D_i\otimes L_i$.
Divide by two and restore the diagonal $Q$ part. This proves separability.
For a separable decomposition $\sum X_a\otimes\rho_a$ with normalized output
states, $\sum X_a\otimes\rho_a^{\otimes k}$ works for every $k$. ∎

The same proof permits a weaker condition: the single-flip contributions
may cancel after summing over Kraus operators. It suffices that the two
displayed support products each sum to zero over that index. No claim is
made for a general intervening unitary.

## 3. An exact small-cone characterization for every copy number

Replace the diagonal coefficients of $|ii\rangle\langle ii|$ by $d_i\ge0$.
Assume CP but not necessarily PPT. Form an undirected graph with edge $ij$
when $P_{ij}+P_{ji}>0$. Call an edge active when $H_{ij}\ne0$.

**Theorem 2.** Suppose no active edge belongs to a triangle. For any $k\ge2$
the Choi matrix is $k$-extendible iff the following system of $k$ two-by-two
PSD constraints per active edge and linear budgets is feasible. In fact a
bosonic extension then exists.

Orient each active edge once as $(i,j)$. For $r=1,\ldots,k$ put $s=k+1-r$
and take variables

$$\begin{pmatrix}u_r&z_r\\\bar z_r&v_r\end{pmatrix}\ge0,
\quad \sum_r z_r=H_{ij},\quad \sum_r u_r\le P_{ij},\quad
\sum_r v_r\le P_{ji}.$$

At each vertex the total charge over incident edges and all $r$ must not
exceed $d_i$ at vertex $i$. An oriented edge charges its first and second
endpoints respectively

$$\frac{r-1}{s}u_r,\qquad \frac{s-1}{r}v_r.$$

**Necessity.** Average over output permutations and simultaneous diagonal
phases on all systems. The marginal is unchanged and the extension splits
by total label counts. Any basis string with input $i$ and an output $t$
such that $t\ne i$ and $P_{it}=0$ has zero diagonal, hence zero row by PSD.
To contribute to $H_{ij}$ a pair of strings must start with $ij$ and $ji$
and have the same tail. Any third label in that tail would be a common
neighbor, impossible. Thus all coherence of this edge comes from blocks
with exactly $r$ copies of $i$ and $s$ of $j$ among the $k+1$ systems.
The marginal of such a block restricted to $ij,ji$ gives the displayed
PSD matrix. With input $i$, a fraction $s/k$ of the outputs are $j$ and
$(r-1)/k$ are $i$, giving exactly the stated charge; likewise for $j$.
Distinct edges use disjoint blocks. All unused diagonal contributions are
nonnegative. This argument does not assume bosonic support.

**Sufficiency.** Let $|a,b\rangle_S$ be the normalized uniform sum of
output strings containing $a$ copies of $i$ and $b$ of $j$. Map the two
coordinate vectors of each PSD variable to

$$\sqrt{k/s}\,|i\rangle|r-1,s\rangle_S,\qquad
\sqrt{k/r}\,|j\rangle|r,s-1\rangle_S.$$

Push the variable forward by this map. For the off-diagonal entry the
common normalized tail has counts $(r-1,s-1)$, with amplitudes
$\sqrt{s/k},\sqrt{r/k}$ before scaling. Thus the marginal has exactly the
required coherence and diagonal charges. Fill any unused entry $ab$ with
its remaining weight on $|a\rangle|b\rangle^{\otimes k}$. ∎

**Sharp threshold.** Under the hypotheses of Theorem 2, suppose additionally that $P_{ij}=P_{ji}=|H_{ij}|=p_{ij}$ on every edge,
the weighted degrees are all $D>0$, and $d_i=d$. Then

$$k\text{-extendible}\quad\Longleftrightarrow\quad
 d\ge D\frac{\lfloor k/2\rfloor}{1+\lfloor k/2\rfloor}.$$

Indeed $p_{ij}\le\sum_r\sqrt{u_r v_r}\le\sqrt{\sum u_r\sum v_r}\le p_{ij}$
forces $u_r=v_r$ with sum $p_{ij}$. The mean charge per endpoint per unit
mass is $((r-1)/s+(s-1)/r)/2$. This equals
$k(k+1)/(2rs)-1$, minimized at the most balanced counts. Summing all
charges proves necessity. Split each edge equally between the two balanced
orientations (one when equal), using its original phase for $z_r$. This
attains the bound at every vertex. In particular the two- and three-copy
thresholds coincide, and the limit is $d=D$.

Under the same no-active-edge-in-a-support-triangle hypothesis, for $k=2$ with unequal degrees and arbitrary $d_i$ the exact saturated-edge
criterion is $\sum_{ij\subseteq S}p_{ij}\le\sum_{i\in S}d_i$ for every
vertex subset $S$ (count edges once). Each edge can divide its charge
arbitrarily between endpoints. Connect a source to edge nodes with capacities
$p_{ij}$, those nodes to endpoints with infinite capacity, and vertices to
the sink with capacities $d_i$. The stated inequalities are exactly the
min-cut conditions for sending the full supply.

## 4. Rational example and verification

Let $R=I_6-\mathbf1\mathbf1^T/3$, $H=\left(\begin{smallmatrix}0&R\\R&0\end{smallmatrix}\right)$,
$P=|H|$ entrywise. Then $H^2=I$, $D=7/3$. Set $T=3T(H,P)/10$ and
$U=R\oplus R$. Take $\Phi=\operatorname{Ad}_U T$, $\Psi=T$.
Both are PPT channels. Neither is antidegradable by the threshold and
output-unitary invariance. The composition is EB by Theorem 1. The
intermediate matrix is dense within each part, not a basis permutation.
For example, input coherence $E_{0,6}$ reaches multiple output matrix
units, unlike in an aligned diagonal-unitary composition.

The dual for $T$ has diagonal $9/20$ on $ii$, $4/5$ on ordered edges,
and $1$ elsewhere, with flip entries $-\operatorname{sgn}H_{ij}$ on edges.
The verifier checks $M(W)$ by exact elimination and finds score $-3/50$.
Conjugating by $I\otimes U$ gives the corresponding witness for $\Phi$.
Replacing $H,P$ by $6H/7,6P/7$ and normalizing by $1/3$ instead gives
the boundary $D=2$. The verifier constructs the two-copy extension directly.
The negative score is **not** a score for the composition.

## Context and references

Singh and Nechita (2022) established the PPT² property for aligned diagonal-unitary-covariant channels; Theorem 1 extends separability to interposed non-covariant mixing with independent row/column supports, while Theorem 2 gives an exact small-cone characterization of finite-copy extendibility for triangle-free weighted flips.

- M. Christandl, *PPT square conjecture*, BIRS Workshop 12w5084 (*Operator Structures in Quantum Information Theory*, Banff, 2012), Problem G.
- T. S. Cubitt, M.-B. Ruskai, and G. Smith, *The structure of degradable quantum channels*, J. Math. Phys. **49**, 102104 (2008), doi:10.1063/1.2953685, arXiv:0802.1360.
- G. O. Myhr, J. M. Renes, A. C. Doherty, and N. Lütkenhaus, *Symmetric extension in two-way quantum key distribution*, Phys. Rev. A **79**, 042329 (2009), doi:10.1103/PhysRevA.79.042329, arXiv:0812.3607.
- A. Müller-Hermes, D. Reeb, and M. M. Wolf, *Positivity of linear maps under tensor powers*, J. Math. Phys. **57**, 015202 (2016), doi:10.1063/1.4927070, arXiv:1502.05630.
- B. Collins, P. Hayden, and I. Nechita, *Random and free positive maps with applications to entanglement detection*, Int. Math. Res. Not. **2017**(3), 869–894 (2017), doi:10.1093/imrn/rnw054, arXiv:1505.08042.
- B. Collins, Z. Yin, and P. Zhong, *The PPT square conjecture holds generically for some classes of independent states*, J. Phys. A: Math. Theor. **51**(42), 425301 (2018), doi:10.1088/1751-8121/aadd52, arXiv:1803.00143.
- M. Christandl, A. Müller-Hermes, and M. M. Wolf, *When Do Composed Maps Become Entanglement Breaking?*, Ann. Henri Poincaré **20**(7), 2295–2322 (2019), doi:10.1007/s00023-019-00774-7, arXiv:1807.01266.
- S. Singh and I. Nechita, *The PPT² Conjecture Holds for All Choi-Type Maps*, Ann. Henri Poincaré **23**, 3311–3329 (2022), doi:10.1007/s00023-022-01166-0, arXiv:2011.03809.
