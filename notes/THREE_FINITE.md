# A fixed three-torus with two narrow intervals of failure

bigjokker · Five late heat readings on a three-torus 1.0.0 · 27 December 2026 · equation reference for the finite certificate

This is a finite example for [the general theorem](../paper.pdf#page=2) and [the width calculation](../paper.pdf#page=17). The proof below gives the entire set of late starts for two concrete lists. It uses no unknown late threshold.

## 1. Statements and data

Use angular displacements on a three-torus with squared frequency
\[
 Q(i,j,k)=101i^2+99j^2+98k^2-98ij+2ik-97jk.
\]
Write \(x=e^{-T}\) and consider every start \(T\ge\log32\). List A measures value and the first two time derivatives at \(T\), then value and the first derivative at \(T+\log1024\). List B consists of five ordinary readings, at times whose negative exponentials are
\[
            x,\quad 31x/32,\quad 15x/16,\quad x/1024,\quad 31x/32768.
\]
Each list determines every displacement up to inversion **except at two open intervals of \(x\)**. Each endpoint in the following table lies between \(N\,10^{-26}\) and \((N+1)10^{-26}\) for the integer \(N\) printed. The left and right columns refer to increasing \(x\). Both endpoints themselves give successful lists.

| list | left endpoint \(N\) | right endpoint \(N\) |
|---|---:|---:|
| A | 1379949347479201233708768 | 1379950092361322368787790 |
| A | 1409164954272579792889336 | 1409165798952205008066231 |
| B | 1435369902383516753919207 | 1435370701158657581409561 |
| B | 1465981021343300389884444 | 1465981927961062118780796 |

For instance the five ordinary readings fail at \(x=0.014353703\) and at \(0.014659815\), and succeed at \(0.0145\). Every interior failure has full rank five in the position variables. There are open sets of distinct failing five-lists even when the spacings vary.

The standard-library checker [three_finite.py](../verify/three_finite.py) checks the integer bounds below. Run with assertions enabled. SHA-256 of the checker is
`f77f4cce956d0c3f9679e3ac2d317e2bf78b71514badddb762228bba37fabef7`. It ends with PASS and exit status zero. The script uses rational linear algebra, fixed-denominator outward rounding and integer square roots.

## 2. Interpolation and dominance

Use the coordinate basis \(u,v,w\) and \(X=u+v,\ Y=v+w,\ Z=u+v+w\). The first six nonzero sign pairs in rate order are \(w,v,Y,u,X,Z\), with rates \(98,99,100,101,102,105\). Every other rate is at least 176. Indeed the Gram exceeds in positive definite order the tridiagonal matrix with diagonal 88 and adjacent entries \(-44\), by strict diagonal dominance of the difference. Thus \(Q[z]\ge25\|z\|_2^2\) by the eigenvalues of that matrix, and inspection in the box \([-2,2]^3\) suffices. These six rates alone distinguish displacements up to inversion. To verify this, for a pair \(p+q,p-q\) write
\[
       b_z=\sin p(z)\sin q(z).
\]
A nontrivial indistinguishable pair requires both basis sine maxima \(P_*,Q_*\) to be positive and all six products zero. Two maxima on adjacent or equal axes make this impossible using the corresponding axis or their sum. With opposite axes \(u,w\) attaining the maxima, both sines on \(v\) must vanish by the rows \(X,Y\), contradicting \(Z\). Thus a nonzero product among the six also guarantees distinct full signals by separating the exponential rates.

Use \(m=\nu-98\) at any rate \(\nu\), and \(h=1/1024\). The five evaluation columns, after fixed row operations and division by \(x^m\), are respectively
\[
 \begin{split}
 V(\nu)&=(1,m,m^2,h^m,m h^m)^{\mathsf T},\\
 V(\nu)&=(1,(31/32)^m,(15/16)^m,h^m,(31h/32)^m)^{\mathsf T}.
 \end{split}
\]
This amounts to removing the common exponential at rate 98, with its derivatives in list A. Let \(A\) be the inverse of the first five columns, and write
\[
 g_i=-(A V(105))_i,\qquad \gamma_i=g_i x^{105-\ell_i},\qquad
 r=\sqrt{g_v/(g_Xg_Y)},\qquad y=x/r .
\]
The subscript \(i\) ranges over \(w,v,Y,u,X\), with \(\ell_i\) its rate. Define
\[
 k=\gamma_u/\gamma_X,\quad j=\gamma_w/\gamma_Y,\qquad
 E_i=\sum_{\nu=Q[z]\ge176\,/\,\pm}
                 (A V(\nu))_i\, x^{\nu-105} B_z/g_i .              \tag{1}
\]
Here and below \(B_z\) denotes \(b_z\) divided by the same nonzero factor for every row. Equality of the data becomes
\[
                   B_i=\gamma_i(B_Z-E_i).                         \tag{2}
\]
The exact rational stage of the checker checks at once
\[
  .013<r<.015,\quad |\gamma_i|<1/2000,\quad |k|<.05,\quad
 |j|<10^{-6},\qquad \sum_s|A_{is}|<10^{20}|g_i|
\]
throughout \(0<x\le1/32\). In particular the signs of the \(g_i\) alternate starting negative.

Normalize first by \(P_*Q_*\). We prove \(|E_i|\le10^{-60}\) in §4. First \(|B_Z|\le9\) by subadditivity, so (2) makes each of the other five products smaller than .005 in absolute value. The two basis maxima cannot occur at the same site or at adjacent sites. In the latter case the other sine on each site is below .005 of its maximum, so the normalized sine product on their sum exceeds \(.995^2\) by subadditivity. Exchange the sides if necessary. Thus the first maximum is at \(u\) and the second at \(w\).

Let \(P,R\) be the signed normalized \(v\)-sines of the first and second sides, respectively. The normalized sines at the opposite extremes have absolute values below .005 by the products at \(u,w\). If \(|R|\ge .05\) then \(|P|<.1\) by the product at \(v\), giving \(|B_X|>.9(.99\cdot.05-.005)\). This is impossible. Using \(Y\) likewise gives \(|P|<.05\). Consequently \(|B_Z|\le(1+.05+.005)^2\). Now (2) puts each of its first five products below .001 in absolute value.

## 3. A single small box contains all possible failures

By whole-form sign changes and simultaneous shifts of \(p,q\) by multiples of \(\pi\) on each basis element, take both maximal sines positive and \(\cos q(u),\cos p(v),\cos p(w)>0\). Put
\[
 a=\cos p(u),\quad b=\cos q(w),\quad c=\operatorname{sign}(\cos q(v)),
 \qquad
 (P,W)=\frac{(\sin p(v),\sin p(w))}{P_*},\quad
 (U,R)=\frac{(\sin q(u),\sin q(v))}{Q_*}.
\]
Indeed \(|U|,|W|<.001\). If \(|R|\ge .01\), then \(|P|<.1\) by (2) at \(v\), so \(|B_X|>.9(.99\cdot.01-.001)\), impossible. The same argument at \(Y\) gives \(|P|<.01\). These bounds justify the cosine signs and \(c=\pm1\).

Write \(p_v,p_w,q_u,q_v\) in the rest of this note for **cosines** at the indicated axes. Thus \(p_v=(1-(1-a^2)P^2)^{1/2}\), and \(q_v=c(1-(1-b^2)R^2)^{1/2}\), with positive square roots for \(p_w,q_u\) as well. Set
\[
\begin{aligned}
 P_X&=p_v+aP,& R_Y&=q_v+bR,& z&=P_X/R_Y,\\
 P_Z&=P_Xp_w+(a p_v-(1-a^2)P)W,\\
 R_Z&=R_Yq_u+(b q_v-(1-b^2)R)U,& B_Z&=P_ZR_Z,\qquad L_i=B_Z-E_i .
\end{aligned}
\]
The sine bounds imply \(|P_X-1|,|R_Y-c|<.0101,\ |B_Z-c|<.023,\ .97<|z|<1.04\). For example \(|P_Z-1|\le .0101+.000002+.001\) by the displayed addition formula, and the analogous bound holds on the other side.

Introduce the five variables \(f_u,f_w,f_X,f_Y,y\) by
\[
 U=c\gamma_u f_u,\quad W=c\gamma_w f_w,\quad
 R=c\gamma_X f_X,\quad P=\gamma_Y f_Y,\quad x=ry.
\]
For fixed \(a,b\) and \(c\), their update map is
\[
 \begin{aligned}
 f'_u&=cL_u,& f'_w&=cL_w,\\
 f'_X&=(c L_X/P_X-k f_u q_v)/q_u,&
 f'_Y&=(L_Y/R_Y-j c f_w p_v)/p_w,\\
 y'&=\sqrt{\frac{L_v B_Z}
  {L_X L_Y(1-kz L_u/L_X)(1-j L_w/(z L_Y))}} .                    \tag{3}
 \end{aligned}
\]
The first four fixed-point equations are exactly (2) on those four rows. For the last one, the elementary angle identity in [the paper on page 18](../paper.pdf#page=18) gives
\[
  \frac{B_vB_Z}{B_XB_Y}
          = (1-z B_u/B_X)(1-B_w/(z B_Y)).
\]
Substitute the first four equations and \(\gamma_v/(\gamma_X\gamma_Y)=1/y^2\). All divisions are by nonzero values in the stated bounds. This proves equivalence, also backwards. Equations (3) imply \(7/8<f_i,y<9/8\) at every failure by the preceding estimates. For instance \(|f_u-1|,|f_w-1|<.024\), then \(|f_X-1|<.09,\ |f_Y-1|<.04\) and \(.94<y^2<1.07\).

## 4. Tail bounds and the finite proof

For a solution, the normalized coefficient of a lattice vector \(z\) is bounded by \(\|z\|_1^2\) by subadditivity. For (3) applied to the entire real state box and \(a,b\in[-1,1]\), use the signed angle formulas above to define \(B_z\), including at \(a,b=\pm1\) by polynomial continuation. To bound derivatives, take the complex polydisc of radius .01 about any point of these seven variable ranges. There \(|x|<1/32\). All four normalized ratios \(P,W,U,R\) have modulus under .001 from the bounds for the \(\gamma_i\). Thus the signed cosine roots are analytic there. For \(J=\|z\|_1\), the \(J\)-term sine addition expansion on each side is a sum of at most \(2^J\) products, each with an odd number of sine factors. On dividing by the extreme sine its residual power is even and is evaluated as a power of \(1-a^2\) or \(1-b^2\). Each product has modulus at most \(3^J\), since \(|a|,|b|<1.02\) and all other factors are bounded by 3. Hence \(|B_z|\le36^J\).

For each integer rate \(\nu\ge176\), one has \(J\le\sqrt{3\nu/25}\le\nu/30\) and at most \(\nu^2\) contributing vectors by the coordinate box estimate. Thus \(36^J\le2^{\nu/5}\). Each \(E_i\) and each first derivative in the seven variables is bounded by
\[
    100\cdot10^{20}\sum_{\nu\ge176}\nu^4\,2^{\nu/5}\,2^{-5(\nu-105)}
                                                    <10^{-60}.    \tag{4}
\]
Here 100 is the Cauchy factor, \(\nu^2\) bounds every entry of \(V(\nu)\), and the ratio of successive summands is below \(1/2\). The script uses twice the first term rounded up in the exponent \(176/5\) to 36. The same estimate without derivatives or complex extension applies before (3) was introduced, with the initial normalization.

The checker evaluates (3) with first derivatives on the **entire** state box, both full parameter intervals and both signs. The tail occurrences may use independent errors in (4). To avoid dependency loss it evaluates each ratio \(L_u/L_X,L_w/L_Y,L_v/L_X\) by \(1+(E_{\rm denominator}-E_{\rm numerator})/L_{\rm denominator}\), and \(B_Z/L_Y=1+E_Y/L_Y\). Fixed-denominator integer interval operations round outwards at scale \(10^{75}\), including reciprocals and square roots.

* The image is strictly interior. The state derivative has maximum absolute row sum below .048. There is exactly one fixed point at every parameter, depending smoothly on it.
* For a parameter derivative, if \(J_0\) is the state derivative of (3) and \(\psi\) its partial derivative in that parameter, the true derivative solves \(D=J_0D+\psi\). Start from the enclosure of radius \(2\max\|\psi\|_\infty\), then apply that affine update twelve times. For both lists \(c y_a>0,\ c y_b<0\) throughout the closed square.
* Consequently the exact minimum and maximum in \(x\) occur only at \((-c,c)\) and \((c,-c)\). Neither corner is physical because the extreme sines must be nonzero. For each corner, start with the full state box and apply the interval update forty times. Every resulting box contains the fixed point. The output \(ry\) gives the table in §1. Both intervals are inside the range of starts under consideration.

Every interior \(x\) in either interval arises from an interior parameter pair, by continuity along the open diagonal joining those corners. The cosine choices then reconstruct the original phases, with \(P_*,Q_*>0\). A direct check is that \(|B_Z-c|<.023\) on the box. Thus there are different full profiles. Finally \(I-J_0\) is invertible and \(y_b\ne0\). Replacing the last state coordinate by \(b\) at fixed \(x\) therefore retains full rank. All equation changes in (2)–(3) use nonzero multipliers and elimination by other equations, while the position changes are regular on the open square. This proves transversality for the original readings.
