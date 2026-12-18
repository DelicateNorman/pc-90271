# A gap for binary fluxes sharing field lines

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Physics Commons PC-90271 / Partial solution / 18 December 2026

## 1. Statement

Use the rank dictionary of Shen [1] and the normalization of [2].
Let $n=2m$, $Q=4^m$, and let $\tau$ be an alternating trilinear
form on the binary space $V$ of dimension $n$. Write
$$
 R_x=\{y:\tau(x,y,V)=0\},\quad r=\sum_x|R_x|,\qquad
 \Delta=r-(5Q-4)=\sum_{x\ne0}(|R_x|-4).
$$
Each summand in the excess is nonnegative by parity of alternating
rank and $x\in R_x$.

Choose **any** identification of $V$ with $K^m$, $K=\mathbb F_4$,
linear over $\mathbb F_2$. Write $\bar z=z^2$ on $K$ and choose
$\omega\notin\mathbb F_2$ in $K$. Define the agreement
$$
 \rho=Q^{-1}\#\{x:Kx\subseteq R_x\}
      =Q^{-1}\#\{x:\tau(x,\omega x,V)=0\}.                    \tag{1}
$$
This counts zero. Equivalently $(Q\rho-1)/3$ of the two-dimensional
binary subspaces $Kx$ are singular lines. They belong to the fixed
Desarguesian spread, the partition into field lines discussed in [3,4].
We do not require the singular lines themselves to be a spread.

**Theorem.** If $\rho>9/32$, then
$$
                       \rho\in\{19/64,22/64,1\}.             \tag{2}
$$
All three occur for every $m\ge3$. In appropriate $K$-linear coordinates
the form is the binary trace of an alternating $K$-trilinear form plus
one of just two explicit corrections in three coordinates, or no
correction. The corrections are specified in Section 2. Set $h=0$ for
$\rho=1$ and $h=3$ for the other two cases. Then
$$
 \Delta\ \ge\
 \begin{cases}
 12(4^{m-h}-1),&m\ \text{even},\\
 60(4^{(m+3)/2-h}-1),&m\ \text{odd},\quad m\ge5 .
 \end{cases}                                                 \tag{3}
$$
Thus on any sequence with $4\mid n$ and $r/Q\to5$, **every** field
structure must eventually have agreement at most $9/32$:
otherwise $r/Q\ge5+3/16-16/Q$ along a subsequence. For $n\equiv2\bmod4$
the general high-agreement bound grows at least as
$60(\sqrt Q/8-1)$ once $n\ge10$. This is not a relative gap in that
case. The unrestricted liminf asked for in [2] remains open.

\newpage

## 2. Reading off the mixed tensor

Every binary alternating form as above can be written uniquely as
$$
 \tau(x,y,z)=\operatorname{Tr}_{K/\mathbb F_2}\left[
 \sigma(x,y,z)+A(x,y;\bar z)+A(y,z;\bar x)+A(z,x;\bar y)\right], \tag{4}
$$
where $\sigma$ is alternating $K$-trilinear, and $A$ is $K$-trilinear
and alternating in its first two slots only. Under a basis change the
third input of $A$ transforms by the conjugate matrix. Indeed binary
linear functions to $K$ are freely spanned over $K$ by $x_i,\bar x_i$:
independence follows by evaluation at 1 and $\omega$ on each axis, and
the dimension is $2m$. Expand a binary-valued alternating form in this
basis of the extended dual. Conjugation exchanges the terms with zero
and three barred slots, and those with one and two. Pairing them gives
(4); the three placements of one bar have plus signs in characteristic
two.

Put $F(x)(y)=A(x,y;\bar x)$, a $K$-linear functional of $y$.
Inserting $x,\omega x,y$ in (4) gives
$\operatorname{Tr}((\omega+\bar\omega)F(x)(y))=\operatorname{Tr} F(x)(y)$.
Thus (1) counts exactly $F(x)=0$ by surjectivity of nonzero linear
functionals. Each component of $F$ uniquely determines the corresponding
slice of $A$: all monomials $x_i x_j^2$ are distinct and have degree
at most three in each variable, so are linearly independent as functions
on $K^m$. This follows by univariate interpolation in succession.
In particular $\rho=1$ means $A=0$.

Here are the two nonzero normal forms. Give the first three coordinates
the names $s,t,b$. In those coordinates
$$
              F(x)(y)=\det[x_*,y_*,M\bar x_*],               \tag{5}
$$
where $*$ denotes projection to the three coordinates and
$$
 M=\operatorname{diag}(0,0,1)\quad(19/64),\qquad
 M=\begin{pmatrix}0&0&1\\0&1&0\\1&0&0\end{pmatrix}
 \quad(22/64).
$$
In (4) take $A(x,y;z)=\det[x_*,y_*,M z_*]$. For the first choice,
zeros occur if $b=0$ or $s=t=0$, giving 19 triples. For the second
they satisfy
$$
                 ts^2+bt^2=0,\qquad s^3+b^3=0.              \tag{6}
$$
The third component $st^2+tb^2$ then vanishes too: use $F(x)(x)=0$
if $b\ne0$, and $s=0$ otherwise. There are four solutions for $b=0$
and six for each $b\ne0$, giving 22. In both cases the other
coordinates are free. The pure term $\sigma$ is arbitrary.

\newpage

## 3. Reduction to sixteen-point slices

Assume $A\ne0$. Choose $p$ with $F(p)\ne0$ and choose $q$ with
$F(p)(q)=1$. Adding a multiple of $p$ to $q$ preserves this equation
and lets us arrange $A(p,q;\bar q)=0$ since squaring is bijective.
Choose $W$ complementary to $Kq$ in $\{w:A(p,q;\bar w)=0\}$.
For $x=sp+tq+w$, $w\in W$, the necessary conditions $F(x)(p)=F(x)(q)=0$
read
$$
 \begin{aligned}
      (t+a)s^2+bt^2+c&=0,\\
      (s+d)s^2+et^2+f&=0.
 \end{aligned}                                              \tag{7}
$$
Here $a,b,d,e$ are linear in $w$; for example $a=A(w,p;\bar p)$,
$b=A(w,p;\bar q)$. The terms $c=F(w)(p), f=F(w)(q)$ are sums of
monomials $w_i w_j^2$. The letters here are local to this calculation.
Let $N(w)$ count **full** zeros in this slice. By hypothesis its
average $16\rho$ is greater than $9/2$.

**Slice bounds.** When $e\ne0$ there are at most four solutions:
each $s$ determines $t$. When $e=0$ the following bounds apply:
$$
 \begin{array}{c|cc}
   &b=0&b\ne0\\\hline
 d=0&4&6\\
 d\ne0&5&3
 \end{array}                                                 \tag{8}
$$
Indeed if $d=0$, the second equation allows just $s=0$, just the
three nonzero values, or nothing. If $d\ne0$ and $f=0$ it allows
$0,d$; if $f\ne0$ at most one nonzero value since $s^3=1$ there.
For $s\ne0$ the first equation gives one solution when $b=0$ and
at most two otherwise. For $s=0$ it gives at most four or one,
respectively.

If $e$ is not identically zero, the mean is at most
$(3\cdot4+6)/4=9/2$. Hence $e=0$ identically. If $b,d$ are independent
linear functions, the bound is $(4+3\cdot6+3\cdot5+9\cdot3)/16=4$.
If both are nonzero but proportional, it is $(4+3\cdot3)/4$.
If both are zero it is four. This leaves exactly one nonzero linear
function among $b,d$.

**Polynomial observation.** Any nonzero function on a $K$-space
represented in total degree at most three is nonzero on at least
a quarter of the points. Indeed a nonzero polynomial of degree $D$
vanishes on at most a fraction $D/4$ for $0\le D\le3$: induct in the
variables using the leading coefficient of degree at most $D-j$
when the last variable has degree $j$. We use this also on affine
slices. A nonzero affine function over the binary field, possibly
vector-valued, is nonzero on at least half.

\newpage

## 4. Forcing the normal forms

**Case $b=0,\ d\not\equiv0$.** The mean ceiling is
$(4+3\cdot5)/4=19/4$. There is room to lose strictly less than $1/4$.
If either $c$ or $f$ is nonzero on a slice, its ceiling drops by at
least one: for $f\ne0$ only nonzero $s$ are allowed; for $f=0,c\ne0$
one loses $s=0$. Thus the polynomial observation forces $c=f=0$
identically. All four pairs with $s=0$ solve (7). If one fails the
full test for some $w$, fix that $t$ and a failing component. This
polynomial in $w$ fails on at least a quarter of the slices,
again impossible.

It follows that $F$ vanishes on the whole hyperplane $H=\{s=0\}$.
By monomial independence, $A(H,V;\bar H)=0$ (using $V$ here as a
$K$-space). By alternation this implies $A(V,V;\bar H)=0$.
So $F(x)=s^2\Omega(x,-)$ for an alternating bilinear $\Omega$ of
positive even rank $r_0$. Its radical must meet $s=1$, since
otherwise $\rho=1/4$. Then
$$
                 \rho=1/4+(3/4)4^{-r_0}.
$$
Thus $r_0=2$. Choose two linear coordinates whose wedge is $\Omega$,
and $s$ as a third independent coordinate. This is the first form (5).

**Case $d=0,\ b\not\equiv0$.** Replace $t$ by $t+a(w)$ as a coordinate
change fixing $p,q$. Renaming the new coordinate $t$ and putting
$g=c+ba^2$, (7) becomes
$$
                  ts^2+bt^2+g=0,\qquad s^3+f=0.              \tag{9}
$$
The mean ceiling is now $(4+3\cdot6)/4=11/2$, so the mean loss is
strictly less than one. Let $W_0=\ker b$, using $b$ also for the
linear functional on $W$. Both $f$ and $g$ are homogeneous sums of
$w_i w_j^2$, invariant under common nonzero scaling.

We first show $f=b^3$. At $b\ne0$ a value $f\ne1$ loses at least
five solutions; at $b=0$ a value $f\ne0$ loses at least one.
If $f$ is nonzero somewhere on $W_0$, this costs at least
$$
                \tfrac14\cdot\tfrac14+
                \tfrac34\cdot\tfrac14\cdot5=1 .
$$
Indeed on each nonzero fiber, $f-1$ still has the same nonzero cubic
part in the $W_0$ variables; interpolation and the polynomial observation
apply there too. Thus $f$ vanishes on $W_0$. On a fixed fiber $b\ne0$
it is now binary affine in the remaining variables: after the pure
$W_0$ part vanishes, only constants, linear terms and squares remain.
Any failure of $f=1$ there occurs on at least half that fiber and, by
scaling, the same fraction in each nonzero fiber. This costs at least
$(3/4)(1/2)5>1$, as required.

\newpage

**Eliminating $g$.** If $b=0$ and $g\ne0$, no solution survives.
When $b\ne0$, each nonzero $s$ is eligible. The image of
$t\mapsto ts^2+bt^2$ is $\{0,s^4/b\}$: substitute $t=(s^2/b)u$
and use $u^2+u\in\{0,1\}$. Thus $g\ne0$ leaves only one $s$
and two choices of $t$. In either case a nonzero $g$ costs four;
the polynomial observation forces $g=0$ identically.

**Other components.** We are left with (6). Take $b$ as the third
coordinate, complementing $p,q$, and subtract the second model (5)
on these coordinates. Let $A',F'$ be the difference tensors in (4)
and in the functional test, respectively. Since $F'(x)(p)$ and
$F'(x)(q)$ vanish identically, the first two slots of $A'$ ignore
the $p,q$ directions by interpolation and alternation. Thus
$$
                 F'(x)=s^2 U(w)+t^2 V_0(w)+G(w),             \tag{10}
$$
with $U,V_0$ linear and $G$ a vector of sums of $w_i w_j^2$.
Every solution of (6) is a zero of the entire model, so it must
also pass (10) to be a full zero.

If either linear coefficient is nonzero as a map, the fraction of
$w$ with $b\ne0$ and at least one nonzero coefficient is at least
$(3/4)^2$, by conditioning on $b$ and taking one nonzero scalar
linear component. At such a $w$ at most four of the six pairs pass:
a nontrivial affine equation in $s^2,t^2$ has only four solutions
even before (6). Thus the loss is at least $2(3/4)^2>1$.
This proves $U=V_0=0$. A nonzero $G$ now costs at least four on
at least a quarter of the slices. Hence $F'=0$ and $A'=0$.
This proves the classification, including (2).

**A useful counterexample.** Keeping only the first mixed model or
mistakenly bounding all slices by five would miss the second model.
For example in three coordinates take $M=I$ in the determinant (5)
instead. Its nonzero zeros are precisely the scalar multiples of the
seven nonzero binary triples, giving $1+3\cdot7=22$ zeros. Indeed
$\bar x$ must be proportional to $x$, so all nonzero coordinates
are equal. The class (2) is about the number of shared field lines;
it does not classify the unrestricted pure summand or assert a
positive density of exceptional fluxes for odd $m$.

\newpage

## 5. From the classification to the anyon count

Let $U$ be the $K$-subspace where the $h$ correction coordinates
are zero. For $x\in U$ every mixed summand of (4) disappears on
contraction at $x$, and
$$
                  R_x=\ker_K \sigma(x,-,-)
$$
as a set, by nondegeneracy of trace. The kernel on the right is on
the **whole** $m$-space. If $m$ is even, each nonzero $x\in U$ gives
dimension at least two over $K$ and hence at least $16-4=12$
excess. This gives the first bound in (3).

For odd $m\ge5$ use the odd-dimensional hypersurface theorem of
Draisma and Shaw [5, Theorem 3.2]. There is a homogeneous polynomial
$P$ of degree $D=(m-3)/2$ (possibly identically zero) such that
a nonzero $x$ has kernel dimension at least three precisely when
$P(x)=0$. To recall the argument, the vector of principal Pfaffians
deleting one index lies in the kernel, by expansion with a duplicated
row and column. If it is not the zero polynomial vector, the generic
kernel is one-dimensional and contains $x$. So the vector is $xP(x)$
over the rational function field; coprimality of the coordinate
variables makes $P$ polynomial. The degree follows from the size
of the Pfaffians. At a specialization of rank $m-1$ some coordinate
hyperplane complements the kernel and has nondegenerate restriction.
All Pfaffians vanish at lower rank.

On $U$ the function $1-P^3$ indicates the zero set, including the
origin. In $a=m-h$ variables its total degree is at most $3D$.
A nonzero polynomial function on $K^a$ of total degree at most $3D$
is nonzero at least $4^{a-D}$ times. Indeed reduce powers using
$X^4=X$ in each variable and take a lexicographic leading exponent
$(j_1,\ldots,j_a)$. Induction on the leading coefficient in the
first variable gives support at least $\prod_i(4-j_i)$, since each
nonzero specialization of that coefficient yields at least $4-j_1$
points in the first variable. For $0\le j\le3$, $4-j\ge4^{1-j/3}$.
This proves the estimate.

Remove zero and count at least $4^3-4=60$ excess per remaining
zero. This proves the second bound since $a-D=(m+3)/2-h$. The
condition $m\ge5$ ensures positive degree: the dimension-six binary
example of [1,3] has no positive excess.

## References

1. C. Shen, [Maximal Total Quantum Dimension at Bounded Rank in Dijkgraaf-Witten Theories](https://arxiv.org/pdf/2609.26914v1), Propositions 3.5–3.6 and 3.10.
2. X. Zhang and Z. Cui, [PC-90271, proposal #2651](https://github.com/OpenRSI-Foundation/physics-commons/issues/2651), [earlier results](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/584f4a85bf519be66e0529f5f910c8c052480f02/fluxgap).
3. J. Draisma and R. Shaw, [Some noteworthy alternating trilinear forms](https://arxiv.org/pdf/1102.4768v1), Section 3.
4. I. Cardinali, L. Giuzzi and A. Pasini, [A geometric approach to alternating k-linear forms](https://arxiv.org/pdf/1601.08115v1), Problem 2.2 and Theorems 1.6–1.7.
5. J. Draisma and R. Shaw, [Singular lines of trilinear forms](https://arxiv.org/pdf/0909.5676v1), Theorem 3.2.
