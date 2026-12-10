# Proof notes on first coefficient crossing

Use the shortcut map $T(x)=(3x+1)/2$ for odd $x$ and $T(x)=x/2$ for even $x$. The parity word of a length-$k$ segment records the parity of each input, starting at $n\ge2$. Write $a_j$ for the number of odd inputs in the first $j$ steps and $\rho_j=3^{a_j}/2^j$. The first coefficient crossing is the first $K\ge1$ with $\rho_K<1$, when one exists.

For a fixed word the affine formula is $2^k T^k(n)=3^{a_k}n+C_k$. Starting from $C_0=0$, an odd input at step $i$ changes $C_i$ to $3C_i+2^i$ and an even input leaves it unchanged. Hence

$$\frac{C_k}{3^{a_k}}=\sum_{\substack{0\le i<k\\\text{odd input at }i}}\frac{1}{3\rho_i}.$$

At first crossing, write $a=a_K$, $A=3^a$, and $\Delta=2^K-A>0$. The coefficient is at least 1 before crossing, so $C_K/A\le a/3$. Strict descent at $K$ is equivalent to $\Delta n>C_K$. A fixed length-$k$ parity word specifies one residue class modulo $2^k$, by successive lifting one bit at a time. For $\Delta>0$ it suffices to check the least representative with $n\ge2$.

The first two proofs use the published lower bound $|m\ln2-a\ln3|>1/(484a^{13.3})$ for integers $a\ge1$ and $m$. Thus $\Delta/A=e^{K\ln2-a\ln3}-1>1/(484a^{13.3})$ at first crossing. The scripts check the arithmetic certificates below. The logarithmic-form estimate is an external theorem. [Lagarias, proof of Lemma 2.2](https://arxiv.org/pdf/math/0512006#page=11) · [Rozier–Terracol, Proposition 6.3](https://arxiv.org/html/2502.00948v5#S6)

## Repetition of an arbitrary parity word

**Claim.** Suppose the actual first-crossing word has the form $V^r0^s$, where $V$ is a nonempty binary word, $r\ge2$, and $s\ge0$. Then $T^K(n)<n$.

Let $p=|V|$, $q$ be its odd count, and $a=rq$. The multiplier through the first copy is strictly greater than 1. This follows from $p<K$, no earlier crossing, and the inequality of positive powers of 2 and 3. Consequently $q\ge1$, the repeat itself stays above coefficient 1, and $s\ge1$. The value $x=T^p(n)$ is strictly larger than $n$. Its first $(r-1)p$ parities coincide with those of $n$, so $x-n\ge2^{(r-1)p}$. Each step increases $x+1$ by a factor at most $3/2$. Therefore

$$n+1>2^{(r-\log_2 3)p}>2^{rp/5}\ge2^{a/5}.$$

The middle inequality uses $r\ge2$ and $3^5<2^8$. Failure of strict descent would give $n\le C_K/\Delta<(484/3)a^{14.3}$. For $a\ge1024$, the integer checks $3^5 2^{1024}>(3+484\cdot1024^{15})^5$ and $2\cdot1024^{75}>1025^{75}$ establish and propagate $2^{a/5}>1+(484/3)a^{15}$.

For $2\le a<1024$, two exact comparisons remove entire cases. First exclude $a$ if $2^a(3\Delta)^5>(3\Delta+aA)^5$. For each remaining $a$, take $rq=a$ and $q\le p<q\log_2 3$. Let $A_V=3^q$ and $D=A_V-2^p$. The repeat congruence gives $Dn+C_V\ge2^{rp}$, and the prefix bound gives $C_V\le q A_V/3$. Thus a shape is excluded if $(3\cdot2^{rp}-q A_V)\Delta>a A D$. The verifier leaves 22 budgets after the first comparison, 12 shapes after the second, and replays all 15 eligible binary bases in those shapes. All descend at the first crossing. [Verifier](checks/binary_repeated_prefix_audit.py)

The starting congruence is the same one used for initial squares by De Jesús. Here the whole overlap of the $r$ copies is used and an explicit finite check closes the family. [De Jesús, §§4–5](https://hexagonmath.org/pdf/2611.00459v4)

## At most twenty copies of `1110`

**Claim.** Let $H=110$ and $J=1110$. Suppose the actual first-crossing word is a nonempty concatenation of $H$ and $J$, followed by the shortest even tail that lowers the cumulative coefficient below 1. If it has at most twenty $J$ blocks, then $T^K(n)<n$.

In the shifted coordinate $Y=x+5$ the block maps are $H(Y)=(9/8)Y$ and $J(Y)=(27/16)Y-9/4$. Each block and each of its nonempty prefixes has coefficient greater than 1. Write the growth word as $H^{u_0}JH^{u_1}\cdots JH^{u_j}$ with $j$ copies of $J$ and $h=\sum u_i$. It has $a=2h+3j$ odd inputs. The full normalized offset satisfies $C_K/A<5$, since the shifted affine offsets of both block maps are nonpositive.

Let $S_i=\sum_{\ell<i}u_\ell$. At the entrance $x_i$ to the $i$th $H$ run, the repeated block has integral output, so $8^{u_i}$ divides $x_i+5$. All values are positive. Multiplying through earlier blocks in the shifted coordinate gives

$$8^{u_i}\le x_i+5\le (27/16)^i(9/8)^{S_i}(n+5).$$

Use $\log_2(9/8)<7/40$ and $\log_2(27/16)<1$. Set $w_i=127^{j-i}120^i$, $M=\sum_i w_i$, $R=\sum_i i w_i$, and $D=3\cdot120^j$. For every $i$ the coefficient identity $3w_i-(7/40)\sum_{\ell>i}w_\ell=D$ holds. The weighted inequalities give $M\log_2(n+5)\ge Dh-R$. With $k=\lceil M/D\rceil$ and $c=\lceil R/M\rceil$, this implies $(n+5)^k\ge2^{h-kc}$. The implication also holds when $h-kc<0$, since $n+5>1$.

Failure would imply $n<2420a^{14}$. For each $j$ the script finds a long-range anchor where $2^{h-kc}>(5+2420a^{14})^k$ and $2a^{14k}>(a+2)^{14k}$. The second comparison propagates the first to every larger $h$, since $a$ increases by 2 and the successive ratio on the right decreases. Below the anchor the script computes $N_h=\lfloor 5A/\Delta\rfloor$ exactly and excludes a whole row when $2^{h-kc}>(N_h+5)^k$. Across $0\le j\le20$ all surviving rows satisfy $n\le4888$. Steps up to the first crossing are replayed for every integer $2\le n\le4888$. In every case the first crossing equals the first strict descent. [Verifier](checks/fixed_insertions_batch_audit.py)

## Delayed descent from $n+4$

Suppose a growth word is formed from $H,J$ as above and its minimal even tail first crosses the coefficient threshold at $n+4$. The following two families have a bounded delay from that crossing to a value strictly below $n$.

| Beginning of the growth word | Further hypothesis | Maximum shortcut steps after crossing |
| --- | --- | ---: |
| $H^4JH^{12}J$ | Any continuation of the growth word over $H,J$ | 111 |
| $H^4JH^{11}JH^{10}JH^6J$ | At least eight $J$ blocks in total | 219 |

The hypothesis of at least eight blocks in the second row may be used without loss for an actual $n+4$ crossing in this family, since the previous result excludes a first crossing at $n+4$ with at most twenty $J$ blocks.

Write a fixed growth prefix of length $p$ as $Y\mapsto (A Y-E)/2^p$ in the shifted coordinate, with $A$ odd. Its deficit $E/A$ is unchanged when an $H$ is appended, and strictly increases when a $J$ is appended. The normalized offset of the full word is $5(1-F^{-1})$ minus the full deficit, where $F$ is the multiplier of the growth word before the even tail. At $n+4$ the normalized offset exceeds 4, since the first-crossing coefficient is smaller than 1. This requires $E<A$ at every growth prefix.

If $Y_*$ is the actual shifted value at the fixed prefix boundary, the crossing point $v=n+4$ satisfies

$$v-\left(\frac EA-1\right)=\frac{2^pY_*}{A}.$$

An actual following run $H^r$ implies $2^{3r}\mid Y_*$. The rational value $E/A-1$ therefore shares at least $p+3r$ input parities with $v$. Congruence for rationals with odd denominator is taken by inverting that denominator modulo the indicated power of 2. A common step loses at most one bit of precision, which proves the parity agreement by induction. If a later block follows immediately, the current actual value is odd, and the shifted boundary is even. If the following run is $H^rJ$, the input to $J$ has shifted value $12\bmod16$, giving at least $p+3r+2$ shared bits.

The checkers follow the rational trajectory and evaluate each candidate contracting word on the actual input $n+4$. If the witness word has multiplier numerator $B$, offset $C'$ and length $g$, the exact criterion is $(2^g-B)n>4B+C'$. This proves the long-gap branches once the shared prefix has at least $g$ bits. The remaining shorter gaps extend the specified block prefix by another $J$, unless it is already terminal. For the 111-step family, each short terminal possibility is checked by the exact equation $\Delta n=C_K-4\cdot2^K$ and, when it yields a candidate, by the actual parities. For the 219-step family every visited prefix ends at or before the seventh $J$, so there is always another $J$ under the stated hypothesis.

The 111-step verifier checks 46 nodes and 58 short terminal possibilities. The 219-step verifier covers the entire fourth-$J$ prefix in the table, with 71 nodes. It verifies the rational-word witnesses by evaluating their integer residue classes. [111-step verifier](checks/q12_shadow_audit.py) · [219-step verifier](checks/collatz_five_gap_shadow_audit.py)

## A finite contraction window after a small overshoot

**Claim.** Let $n\ge 2^{158}$, and start counting shortcut steps at a value $v=n+d$ on a real orbit, with $0\le d\le4$. If some prefix of length at most $2777155680644301964114339$ has coefficient smaller than 1, the orbit falls strictly below $n$ by that step.

Suppose a length-$g$ contracting prefix still has every state at least $n$, and let $b$ be its odd count. The all-even case already descends on the first step. Otherwise multiply the actual step ratios. Each odd input $x\ge n$ contributes a factor $1+1/(3x)\le 1+1/(3n)$ in addition to the affine multiplier. Thus a necessary inequality is

$$0<g\ln2-b\ln3\le A+bC,\qquad A=\ln(1+4/n),\quad C=\ln(1+1/(3n)).$$

For each $b$ the smallest possible $g$ is $g_b=\lceil b\log_2 3\rceil$. Write $E_b=g_b\ln2/b-\ln3$. The necessary comparison is $E_b\le C+A/b$. Its right side decreases with $b$. If a denominator $b$ satisfies it, then so does the most recent denominator $q\le b$ that set a strict record for the smallest positive error, since $E_q\le E_b$ and $C+A/b\le C+A/q$. The function $g_b$ increases with $b$. Therefore the first record that satisfies the comparison gives the earliest possible time under this arithmetic condition.

The record fractions are the best one-sided upper approximations of the first kind to $\log_2 3$. The checker enumerates them from the Stern–Brocot bounds $1/1<\log_2 3<2/1$. Between neighbors with unit determinant, every strictly interior fraction has denominator at least the sum of the neighbor denominators. The mediant achieves that minimum. Updating the upper neighbor therefore sets the next upper record. Updating the lower neighbor extends the denominator interval covered by the current upper record. [Hančl–Turek, Theorem 4.5(ii)](https://arxiv.org/pdf/1809.01013#page=9)

At $n=2^{158}$, the checker rejects the first 101 records. The first pair that satisfies the necessary comparison is $(g,b)=(2777155680644301964114340,1752190149218482586763461)$. The comparison only gets stricter as $n$ increases, so the preceding steps are certified for every $n\ge2^{158}$. An independent small check at $n=256$ finds $(46,29)$ by comparing integer powers for every smaller denominator. The remaining arithmetic pairs still need actual orbit realizations, and the theorem is conditional on a contracting prefix occurring. [Verifier](checks/small_overshoot_audit.py)
