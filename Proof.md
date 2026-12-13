# Positive entropy for a Hénon–Heiles return map

**Theorem.** At the single energy

```math
E=\frac{10259}{200000}=0.051295
```

the positive-crossing return map has a compact invariant set on which its topological entropy is greater than 0.019687895383976 per return, using natural logarithms.

## Section and return

Take the bounded component of the energy surface of

```math
H=\frac{p_x^2+p_y^2+x^2+y^2}{2}+x^2y-\frac{y^3}{3}.
```

On the section $x=0$ with $p_x>0$, use coordinates $(y,p_y)$ and set

```math
g=2E-y^2-p_y^2+\frac{2}{3}y^3,\qquad p_x=\sqrt{g}.
```

The section domain is $g>0$, $y<1$. The bounded component stays strictly between $y=-1/2$ and $y=1$: on either plane the potential is at least $1/6$. In this strip the coefficient of $x^2$ in the potential is positive. The component is compact since the allowed interval of $y$ stays away from both planes and the kinetic energy is nonnegative. Thus $1+2y$ is uniformly positive. The equation $\ddot x+(1+2y)x=0$ gives repeated zeros by Sturm comparison. All are simple by uniqueness, since the initial crossing is transverse. Consequently the first positive return $P$ is continuous, with continuous inverse given by the preceding positive crossing. Time reversal composed with reflection in $x$ gives

```math
R(y,p_y)=(y,-p_y),\qquad P^{-1}=RPR.
```

## Finite calculation

Index the rational parallelograms of `submission/certificate.json` by $0$ through $199$. Their charts are

```math
F_i(a,b)=c_i+a u_i+b s_i,\qquad N_i=F_i([-1,1]^2).
```

The chart determinants are nonzero. For each box, let $[l,h]$ enclose its first coordinate and $m$ bound the absolute second coordinate, using the sums of absolute span components. Exact arithmetic gives $h<1$ and

```math
2E-\max(l^2,h^2)-m^2+\frac{2l^3}{3}>0.
```

For each pair, a span $v$ of one of the boxes satisfies

```math
|\det(v,c_i-c_j)|>
\sum_{w\thinspace\in\thinspace(u_i,s_i,u_j,s_j)}|\det(v,w)|.
```

This separates the closed boxes along a normal to $v$. The static verifier repeats all 19,900 comparisons independently of the flow computation.

The computer-assisted part uses the official interval checker with the file and settings identified in `log.md`. Its input graph is

```math
i\longrightarrow i+1\pmod {200}\quad(0\le i<200),\qquad 0\longrightarrow 0.
```

For each directed edge, write $(A,B)=F_j^{-1} P F_i(a,b)$. The checker integrates the boundary and the line $b=0$ with Taylor models and directed fixed-point enclosures, including the section event. It verifies:

1. The images of $a=1$ and $a=-1$ lie on opposite strict sides $A>1$ and $A<-1$, in either order.
2. On $b=0$, whenever $|A|\le 1$ one has $|B|<1$.
3. The image of the source boundary misses both target entry segments $|A|\le 1$, $B=\pm1$. The inverse images of their midpoints lie outside the source.

Since $P$ is a homeomorphism, the image of the source boundary is the boundary of the image. Each connected entry segment misses this boundary and has an exterior midpoint. It therefore misses the whole image. These are the one-exit hypotheses of Theorem 16 of [3] with $q_0=0$. Each listed edge is a covering of nonzero degree.

## From coverings to entropy

Every finite admissible word extends to a closed walk, since the ring is strongly connected. By Theorem 9 of [3] each such walk is realized by a periodic orbit. Given any bi-infinite admissible path, close its central blocks of increasing length and take a convergent subsequence of the realizing points at index zero. Continuity of every fixed positive and negative iterate and closedness of the boxes give a realization of the entire path.

Restrict to the points whose full itineraries stay in the boxes and follow the listed edges. This is a closed invariant subset of their compact union. Pairwise separation makes the itinerary continuous and single-valued; the preceding argument proves surjectivity onto the graph shift. Equivalently, distinct words of length $n$ give orbit segments separated at some time below $n$ by at least the minimum distance between distinct boxes.

Let $D$ be the adjacency matrix with rows indexed by sources. There is a unique $r>1$ satisfying

```math
(r-1)r^{199}=1.
```

Indeed the left side increases from zero to infinity. With $v_0=1$ and $v_j=r^{j-200}$ for $1\le j\le199$, direct substitution gives $Dv=rv$. Positivity and irreducibility identify $r$ as the Perron root. Comparing the all-ones vector with positive multiples of $v$ bounds the number of length-$n$ words above and below by positive constants times $r^{n-1}$. Thus the entropy is at least $\log r$.

For $Q=10^{15}$, integer bisection in `verify.py` gives $k=1019882980162636$ with $(k-Q)k^{199}<Q^{200}$. Set $z=(k-Q)/(k+Q)$. The positive series for the logarithm yields

```math
\log r>\log(k/Q)>2\sum_{j=0}^{5}\frac{z^{2j+1}}{2j+1}
>\frac{19687895383976}{10^{15}}.
```

The calculation concerns one return map at one energy. It does not locate a threshold in energy.

## References

The critical-level and near-critical results [1, 2] provide historical context. The topological implication used here is [3].

1. G. Arioli and P. Zgliczyński, *Symbolic Dynamics for the Hénon–Heiles Hamiltonian on the Critical Level*, Journal of Differential Equations **171** (2001), 173–202. DOI: `10.1006/jdeq.2000.3835`.
2. G. Arioli and P. Zgliczyński, *The Hénon–Heiles Hamiltonian near the critical energy level—some rigorous results*, Nonlinearity **16** (2003), 1833–1852. DOI: `10.1088/0951-7715/16/5/316`.
3. P. Zgliczyński and M. Gidea, *Covering relations for multidimensional dynamical systems*, Journal of Differential Equations **202** (2004), 32–58. DOI: `10.1016/j.jde.2004.03.013`.
