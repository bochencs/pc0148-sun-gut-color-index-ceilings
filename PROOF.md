# Sharp color-index bounds for asymptotically free SU(n) unification

## 1. Setting and theorem

Work in four dimensions with gauge algebra su(n), n ≥ 5, and an embedding
of the SM Lie algebra. All UV Weyl fermions are finite sums of ordinary
SU(n) irreps, with zero total cubic gauge anomaly. On restriction require
the character minus its dual to equal that of three left-handed SM families
minus their duals. This is a net-chirality condition, not a Yukawa model.
Use `I=2T`, normalized to 1 on a fundamental, and let K be I of the
defining n restricted to color (including weak multiplicities). Put

    F = sum I(Weyl),    H = sum I(real scalar)/4 + sum I(complex scalar)/2.

Count each scalar once in its indicated convention. The gauge one-loop
coefficient in the convention β(g) = −b g³/(16π²) + … is
`3b = 11n − F − H`. We require strict positivity, not complete asymptotic
freedom of scalar/Yukawa couplings.

**Theorem.** If F < 11n then K ≤ 11. If F + H < 11n and a collection of
elementary scalar expectation values has common stabilizer Lie algebra
exactly the embedded SM, then K ≤ 9. Both maxima are attained under these
definitions. In fact at K ≥ 5 the net UV chirality uses only the fundamental
and its two tensor squares (symmetric and alternating); this does not ban
nonchiral matter. No assumption on the sizes of UV irreps is needed.

Explicitly, with subscripts denoting $6Y$, the target family is

$$
(3,2)_1+(\bar 3,1)_{-4}+(\bar 3,1)_2+(1,2)_{-3}+(1,1)_6.
$$

The embedding is at Lie-algebra level; take characters on the covering
Cartan torus variables, or exponential sums on the Cartan if charges are
not commensurate. A real scalar is indexed on its complexification.
All inequalities concern the ultraviolet field content before breaking.

**Attribution and contribution.** Agrawal–Nee–Reig (ANR), *A New GUT*,
arXiv:2611.24671v1 (November 2026), supply the fifth-trace filter and
parities (supplement S3, S13–S24), and the two-index result announced
in S25 and derived in S4 (S25–S41 sequence), including the order-three
weak element. Their Table S3, Family IV, gives both defining modules and
fermion spectra below. Their main Eq. (10) uses the adjoint and complex
alternating square with a gauge singlet at SU(12), K=3. Their non-AF
examples S11–S12 concern a particular family. Here the strict budget
excludes *all* higher net UV tensors at K≥5, making the two-index cost
bound unrestricted. We optimize this cost, then impose the scalar budget
and extend the breaking construction to SU(36) with charged phases fixed.

## 2. Proof

### 2A. Necessary trace conditions and the defining cores

Write V for the defining module and Pj = tr_V X^j. For each UV irrep write
its cubic trace as A P3 and fifth as B P5 + 10v P2 P3. Then v and
u = (B−A)/12 are integral. Indeed expand

    sum t^j tr_{Λ^j V} exp(sX)
      = (1+t)^n exp(sum_{r≥2} s^r Pr/r! sum_{h≥1} (−1)^{h−1} h^{r−1} t^h).

The difference h^4−h² is divisible by 12; the mixed term has binomial
factor 10. Tensor products preserve both integrality properties by the
binomial formula (linear traces vanish, quadratic indices are integral by
the same expansion). Exterior powers generate the integral representation
ring by the dual Jacobi–Trudi identity. Thus this applies also to signed
sums. For the total spectrum A=0, B=12u.

Omit hypercharge. In a defining block (R,ℓ), ℓ the weak dimension, evaluate
the color generator Z=diag(1,1,−2). Normalize its second, third, fifth
traces by 6, −6, −30 respectively to obtain i,a,f. Set

    K=Σℓi,  L=Σdim(R) jℓ,  C=Σℓa,  D=Σℓf,  M=Σa jℓ,
    jℓ=ℓ(ℓ²−1)/6.

These are integers: for a,f use divisibility of m³−m by 6 and m⁵−m by
30 and zero linear trace. For i use evenness of the quadratic sum and
the common residue mod 3 of the weights in an irrep (if nonzero the
dimension is divisible by 3 by the zero sum). Moreover f≡a mod 2 by
divisibility of m⁵−m³ by 12. To prove i≡a mod 2, use the representation ring.
On 3 and its dual the indices i and a agree mod 2; both obey the identical
dimension-weighted product rule since linear traces vanish. These generate
the SU(3) ring, proving the congruence without a weight parity assumption.

Compare pure color and color-cubic times weak-quadratic terms in the total
fifth trace against three families. Pure color cancels; each family has
one quark doublet. Odd traces agree because dual subtraction doubles them on
both sides. With weak generator diag(1,−1), the pure and mixed coefficients
are −360 and −120 times the respective left sides below, against 0 and −360:

    u D + v K C = 0,          12u M + v L C = 3.

Thus L,C,v,K,D are odd, and simultaneous conjugation of the embedding
and UV modules lets us take C>0. The determinant Δ=DLC−12MKC is odd,
so u=−3KC/Δ, v=3D/Δ. No singular cases are discarded.

`projections(26)` enumerates multisets of all nontrivial blocks of total
dimension ≤26 with K≥5. The SU(3) highest partition (a+b,b,0) branches
to U(2) rows a+b≥r≥b≥s≥0, each contributing r−s+1 copies of weight
3(r+s)−2(a+2b). The dimension (a+1)(b+1)(a+b+2)/2 bounds each label by 5. Recursing
in nondecreasing position allows repetitions and loses no multiset.
Trivial blocks simply pad to n. Exactly **28** cores pass the above tests;
the smallest dimension is **13**. These are not necessarily embeddings
of the full SM with a valid completion.

As a separate enumeration, the color module of labels (a,b) is the
traceless part of Symᵃ 3 ⊗ Symᵇ 3*, subtracting the product with both
exponents lowered by one (zero for a negative exponent). This follows
by contraction, or the one-row product rule. For r copies of the −2
weight in Symᵃ the weight is a−3r with multiplicity a−r+1. Convolving
with the dual gives the second set of moments. Taking each of 64 block
types successively with every fitting multiplicity yields 33,737 multisets
including the empty one. Both signs give 56 survivors. The two lists
agree entry by entry after fixing C positive and sorting each multiset:

|core dimension|13|17|19|20|21|22|23|25|26|
|---|---|---|---|---|---|---|---|---|---|
|count|1|4|2|1|4|1|5|7|3|

This already excludes n≤12 at K≥5. Padding may carry hypercharge;
dropping that coordinate only weakens the necessary test.

### 2B. Higher-tensor rigidity under F < 11n and K ≥ 5

For rows λ with last row zero, Weyl dimension is the product over i<j of
`1+(λ_i−λ_j)/(j−i)` (one-based indices). The index is

    dim(λ) [ n Σ_i λ_i(λ_i+n+1−2i) − |λ|² ] / [n(n²−1)].

Adding any fundamental weight (one column) increases the Casimir by
positivity of the inverse type-A Cartan matrix and cannot decrease any
Weyl factor. Thus pruning at 11n is valid. `indices` enumerates ordered
column heights, keeping one member of each non-self-dual conjugate pair
for output, not pruning on conjugacy. Self-duals cost budget and have zero
net character; removing them or opposite pairs can only help feasibility.

A single column of height j has $I=\binom{n-2}{j-1}$: on
$\mathrm{diag}(1,-1,0,\ldots,0)$ only subsets containing exactly one of
the first two positions contribute. Also $I\ge\dim/n$ for a nontrivial
irrep: the fundamental-weight Casimirs are proportional to $j(n-j)$,
minimal at the ends. By unimodality, heights 4 through n−4 cost at least
$\binom{n-2}{3}>11n$ from n=13, and heights 3 through n−3 at least
$\binom{n-2}{2}>11n$ from n=27. The endpoint values are 165 and 300;
the ratios to n increase by the binomial recurrence.

**A height 3 with another column.** Duality sends each height j to n−j.
For a≥b the two-column determinant gives

$$
D(a,b)=\binom na\binom nb-\binom n{a+1}\binom n{b-1}.
$$

Set $D_0=n(n-1)(n-2)(n+1)/8$. With one height 3 and the other
$1,2,3,n-3,n-2,n-1$, respectively, substitution gives $D/D_0$ equal to

$$
1,\quad n/3,\quad n(n-1)/18,\quad
\frac{2n(n-5)(n-1)}{9(n-2)},\quad
\frac{2n(n-4)}{3(n-2)},\quad \frac{4(n-3)}{3(n-2)}.
$$

Each is at least one for n≥13 (in the fourth and fifth use n/(n−2)>1).
These exhaust the remaining heights. Moreover $D_0/n^2=(n-2)(n-1/n)/8$
is increasing and exceeds 11 at 13. Thus $I\ge D/n>11n$ for these pairs.

**End columns.** Among 1,2,n−2,n−1, a pair involving 2 or n−2 is one
of the last four cases below up to duality. With only end heights 1,n−1,
three columns contain one of the first two triples up to duality; fewer
give only the trivial, defining, symmetric square, their duals or the
self-dual adjoint. For the exact computation, write heights as $c_i$.
The dimension is $\det[\binom n{c_i-i+j}]$ in decreasing height order
(dual Jacobi–Trudi, out-of-range entries zero). The row formula above
becomes

$$
I=\frac{\dim}{n^2-1}\left[\sum_i c_i(n-c_i)+
\sum_{i,j}\left(\min(c_i,c_j)-c_ic_j/n\right)\right],
$$

since the sum of squared row lengths counts ordered column overlaps.
Expanding these determinants of size at most three and multiplying gives:

|columns|dimension|exact I|I > 11n from (sufficient)|
|---|---|---|---|
|1,1,1|n(n+1)(n+2)/6|(n+2)(n+3)/2|27|
|1,1,n−1|n(n−1)(n+2)/2|(3n²+5n−2)/2|13|
|1,2|n(n²−1)/3|n²−3|13|
|1,n−2|n(n+1)(n−2)/2|(3n²−5n−2)/2|13|
|2,2|n²(n²−1)/12|n(n²−4)/3|13|
|2,n−2|n²(n+1)(n−3)/4|n²(n−3)|13|

Each difference I−11n has positive constant and nonnegative remaining
coefficients after shifting n by the indicated starting value. In particular,
$V\otimes\Lambda^2 V=\Lambda^3 V\oplus R_{(1,2)}$ by antisymmetrization
and the one-box rule. The quadratic product rule gives directly

$$
I(R_{(1,2)})=\binom n2+n(n-2)-\binom{n-2}2=n^2-3>11n\quad(n\ge13).
$$

This exact step matters: the dimension alone does not exceed $11n^2$
for this diagram at 27≤n≤33. The table and column monotonicity finish
all n≥27 without a cutoff assumption.

**Finite interval.** For 13≤n≤26 the only possible complex types up to conjugation are in this
table. Entries follow by expanding the generating function above and its
symmetric-power version (replace alternating signs by plus, prefactor by
(1−t)^−n). Here A denotes the cubic coefficient.

|type|I|A|u|v|
|---|---:|---:|---:|---:|
|V|1|1|0|0|
|Λ²|n−2|n−4|−1|1|
|Sym²|n+2|n+4|1|1|
|Λ³|(n−2)(n−3)/2|(n−3)(n−6)/2|6−n|n−6|
|Sym³|(n+2)(n+3)/2|(n+3)(n+6)/2|n+6|n+6|

For example the square and cube characters are
`(χ² ± ψ²χ)/2` and `(χ³ ± 3χψ²χ + 2ψ³χ)/6`, respectively, with the
upper sign symmetric and ψʲ evaluating at the jth power. Substitution
of the trace series through degree five gives the table. The program
also evaluates weight sums on (1,1,−2) and (1,1,1,1,−4), padded by zeros;
the two fifth-degree invariant vectors are independent.

Signed multiplicities e,h of the last two satisfy |e|≤2, |h|≤1 by cost.
Subtract their u,v from the targets. The remainders are z−y and y+z for
signed Λ², Sym² counts y,z. Cubic cancellation fixes the fundamental count
x uniquely. Charge absolute multiplicities times I. Equivalently, `screen`
enumerates all four signed nonfundamental counts in reverse table order,
bounding each absolute count by the remaining integer budget (initially 11n−1)
divided by its index, rounded down. At each leaf it tests the required
fundamental cost and membership of (u,v) among cores of dimension at most n.
It finds **zero**
solutions below 11n with (e,h) nonzero, for all paddings of all 28 cores.

**Why the K restriction matters.** At K=1 take SU(7) with V=5+1+1
under the usual SU(5), where 5=(3,1)_{−2}+(1,2)₃ and the extra singlets
are neutral. Then Λ³V restricts to `10*+2·10+5`. Thus `3(Λ³V+2V*)` gives
three net `10+5*` families, with A(Λ³V)=2, F=3(10+2)=36<77 and nonzero
UV cube chirality. This rules out dropping K≥5 altogether; it does not
assert that 5 is the lowest sufficient threshold.

### 2C. Two-index identities and both ceilings

Here is the needed part of ANR's two-index proof. Put p=y+z, q=z−y;
then x=−np−4q. At g=diag(ω,ω⁻¹) for a primitive cube root ω let k be the multiplicity
of either nontrivial eigenvalue in V, so tr g=n−3k. Weak weights are symmetric
in steps of two, so each nonsinglet contains both nontrivial eigenvalues.
Weight the color cubic
anomaly by g and call its value on V d. It is integral since weak characters
there are integers. The square characters are `(χ² ± ψ²χ)/2`, where ψ²
evaluates at the squared group element. Taking the third color derivative
gives `(n−3k ± 4)d` since g² is conjugate to g, first color derivatives vanish
and the squared argument gives 2³/2=4. The weighted cubic reverses sign on
duals, so signed multiplicities suffice. The total is (x+(n−3k)p+4q)d=−3pkd.
Each SM family gives −3,
so **pkd=3**. In particular k is 1 or 3.

A simultaneous color and weak nonsinglet would exhaust k: it must be a
single triplet or antitriplet times spin j>0, all other blocks weak
singlets. At spin 2j its square gives an unpaired color sextet and/or
antitriplet (or their duals) with coefficients z,y. The top weak spin lies in
the symmetric weak square and exceeds the target spin 1/2. No other term
reaches
that spin and p≠0. Thus write V=U+W with U weak singlets and W colorless
weak nonsinglets. Matching the mixed character gives
`p(U−U*)W = 3(3−3*)·2`, so by independence of irreducible characters W is k doublets and `U−U*=d(3−3*)`.
Now C=D=d, M=0; u=q and v=p, so 2A gives q=−pK.

For clarity, writing `X=χ3, Y=χ3*`, the weak-singlet difference from U is
`d(X−Y)[x+p(U+U*)/2+q(X+Y+2)/2]`, since ψ²X=X²−2Y.
Equating it to −6(X−Y) and cancelling in the character domain gives
`U+U*=K(X+Y)+(2n−6K−4k)·1`. Thus only triplets, antitriplets and singlets
occur, and K is odd. Indeed K≡d mod 2 and pkd=3. The minimal fermion cost for these signed counts is

    F ≥ |x|+(n−2)|y|+(n+2)|z| = |p| ( |n−4K| + Kn−2 ).

Here y=p(1+K)/2, z=p(1−K)/2. For K≥5, |p|=3 costs at least
3(5n−2)>11n, so |p|=1. K≥12 costs at least 12n−2>11n. Smaller K<5
already satisfies both claimed bounds. At K=11 it also forces
|n−44|≤1, leaving at most two units of scalar budget, strictly less than
two allowed when n=44. The only necessary cases are:

|n|F lower bound|required H|maximal number of complex vectors|
|---|---|---|---|
|43|472|<1|1|
|44|482|<2|3|
|45|494|<1|1|

Any nontrivial complex scalar other than a fundamental
or dual costs at least (n−2)/2; even counting a real one at (n−2)/4 is
too expensive. This follows from the column bounds above and I(adj)=2n.
Only singlets and at most three complex fundamentals or duals remain
(a realified fundamental costs the same). Their common stabilizer contains
SU(n−3): identify dual vectors by the invariant metric and act on the
orthogonal complement of their span. This subgroup alone has dimension
larger than 12. A real scalar with a fundamental constituent needs the
conjugate too in its complexification, costing at least 1/2 per vector.
Oddness proves the second ceiling.

### 2D. Attainment and the scalar stabilizer

Take K=9 or 11, n=4K, a=(K+3)/2, b=(K−3)/2. In units of 6Y choose the
following ANR Table S3 Family IV (m=4,5 respectively) defining module and left-handed spectrum:

    V = a(3,1)_1 + b(3*,1)_−1 + (1,2)_0
        + (a−1)(1,1)_−3 + (b−1)(1,1)_3,
    fermions = ((K+1)/2) Λ²V + ((K−1)/2) (Sym²V)*.

The generator is traceless and the cubic anomaly vanishes by the table.
`witness` expands both squares on the full torus (two color coordinates,
one weak, one integer hypercharge) by unordered weight-position pairs,
including the diagonal only for Sym². After subtracting three SM families
every weight has the same multiplicity as its negative. Torus characters
determine the representation, so this tests the complete character, not
just a few moments. F=Kn−2. At K=11 this suffices for the first maximum.

At K=9 use a **real adjoint** with distinct eigenvalues on every individual
copy in the displayed decomposition, constant within each copy and shifted
to trace zero. Its centralizer is the block unitary product with overall
determinant one. Use **one complex Λ²V** with the following simultaneous
nonzero components: identity pairings between every triplet and every
antitriplet copy, a nonzero pairing between every pair of oppositely charged
singlet copies, and the alternating volume on the weak doublet. All other
components vanish; opposite blocks are fixed by antisymmetry. These are SM
invariants. Each color pairing imposes `U_i W_j^t=1`; hence all triplet
matrices are a common U and all antitriplets its conjugate. Singlets have
a common phase t on charge −3 and its inverse on +3. The doublet has
determinant one. The remaining constraint is `(det U · t)^3=1`, so in the
identity component t=(det U)^−1. This is exactly the required Lie algebra,
with U's central phase giving the listed charges. No assertion about
disconnected components or a particular renormalizable potential is needed.
H=n/2+(n−2)/2=n−1=35, and F+H=357<396. This proves attainment.

### 2E. Exact matrix check of the common stabilizer

In the displayed order the block widths are nine 3s, one 2 and seven 1s.
Number blocks from zero. Use diagonal A with value 36j−Σᵢ i·widthᵢ
on block j and the real skew matrix B with the stated upper pairings of
unit strength. For an anti-Hermitian infinitesimal X the equations are

    [X,A]=0,    XB+BXᵀ=0,    tr X=0.

The second equation differentiates the bivector action gBgᵀ. The first
removes exactly the off-block variables. Write X=R+iS, R real skew and
S real symmetric. For each in-block elementary skew or symmetric basis
matrix E (diagonal entries once), stack the entries of EB−(EB)ᵀ and
tr E as one column. Rational elimination gives:

|sector|variables|rank|nullity|
|---|---:|---:|---:|
|R|28|24|4|
|S|64|56|8|

To identify the algebra rather than only its dimension, complexify.
Take the off-diagonal units and diagonal differences against the last
entry in sizes 3 and 2. Map each size-3 generator T to six copies of T
and three of −Tᵀ; place size-2 generators on the doublet. Extend by zeros
and add the diagonal 6Y with entries 1 (18 times), −1 (9), 0 (2), −3 (5),
3 (2). All twelve matrices satisfy the equations and have joint rank 12.
Negative transpose preserves brackets; the two actions commute and 6Y
centralizes both. Taking the compact form gives exactly
$\mathfrak{su}(3)\oplus\mathfrak{su}(2)\oplus\mathfrak{u}(1)_Y$.

## 3. Context and scope

- Georgi–Glashow, *Phys. Rev. Lett.* **32**, 438 (1974), provides the
  SU(5) comparison; Slansky, *Phys. Rep.* **79** (1981), reviews indices,
  branching and breaking. Fonseca, arXiv:1504.03695v2, §3.4, studies
  chirality by bounded searches without requiring asymptotic freedom.
- Beck–Draper, arXiv:2609.21129v2, §2 and Table 1, discuss the large-n
  catalog of asymptotically free chiral theories. Shi–Shrock,
  arXiv:1510.07663v1, analyze tensor matter with compensating spectra.
  The optimization here additionally fixes the restricted odd character.
- The PDG 2025 Review, Ch. 92, discusses grand unification and nucleon
  decay; Super-Kamiokande, arXiv:2010.16098, gives experimental limits.
  Neither coupling matching nor decay rates follow from this index budget.
  The result does not require spectator masses, a scalar potential realizing
  the VEVs, a particular global group, or cancellation of global anomalies.
