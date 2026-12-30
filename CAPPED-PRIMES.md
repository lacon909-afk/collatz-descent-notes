# 逐个素数限制幂次后，真实奇轨段能容许多大的素数集？

设 $y_0,\ldots,y_{q-1}>1$ 为真实连续奇输入，允许重复访问。对 $i<q-1$ 有 $2^{e_i}y_{i+1}=3y_i+1$，其中 $e_i=v_2(3y_i+1)$。令

$$
 h_i=\ln y_i,\qquad J=\sum_{i<q}\frac1{h_i},\qquad T=\frac q{1+J}.
$$

看完一整段后选 $s\ge1$ 个素数构成 $S$，为每个素数选正整数上限 $m_p$。这些选择在段内保持不变。对正整数 $W$ 定义

$$
 C(W)=\sum_{p\in S}\min(v_p(W),m_p)\ln p .
$$

**结论。** 设 $q\to\infty$，$J=o(q)$。如果

$$
 B=\sum_{p\in S}\ln(1+m_p),\qquad
 R=\sum_{p\in S}\min\{\ln(1+m_p),\ln(2s)\},\qquad
 B\ln(2s)+RJ=o(q),
$$

则

$$
 \frac1q\sum_{i<q}\frac{C(y_i)+C(3y_i+2)}{h_i}\longrightarrow0. \tag{1}
$$

给定 $s,B,R$ 的上界，只要上界满足同样的增长条件，收敛就对所有合格选择一致。证明只用整数递推和初等不等式。

- **每个素数只计第一份。** 取 $m_p=1$，即使 $p^2\mid W$ 也计一份 $\ln p$。只需 $s\ln(2s)=o(q)$ 且 $s=o(T)$。如果各奇输入互异，小于 $\sqrt q$ 的最多 $\sqrt q$ 个，故 $J=O(q/\ln q)$，此时 $s=o(\ln q)$ 已足够。
- **上限可以很大。** 仍取互异输入，令 $s=\lfloor\sqrt{\ln q}\rfloor$，每个 $m_p=2^{\lfloor\sqrt q\rfloor}$。此时 $B=O(\sqrt{q\ln q})$，$R=O(\sqrt{\ln q}\ln\ln q)$，两项都满足条件。这里把乘在 $J$ 前面的系数从 $B$ 降到 $R$ 很重要。
- **全部幂次。** 要直接用 (1) 计入全部幂次，可令 $m_p$ 等于 1 与两种观测中该素数在全段的最高赋值的最大值，再检验预算。另见[无需限制幂次的估计](SEGMENT-PRIMES.md)，它用定量子空间定理，允许 $s=o(\ln T/\ln\ln T)$，不限制实际最高赋值。

## 1. 有限段估计

分别取 $W(Y)=Y$ 和 $W(Y)=3Y+2$，记 $W_i=W(y_i)$。固定 $0<\delta<1$，置 $u=s/\delta$。对一个素数 $p$ 写

$$
 z_i=\min(v_p(W_i),m_p),\qquad d_i=z_i\ln p .
$$

略去 $d_i/h_i<1/u$ 的位置。所有列合计略去的归一化贡献不超过 $\delta q$。其余按 $2^r\le z_i<2^{r+1}$ 分层。令 $n_p$ 为这一列非空层数，$n_p\le 1+\lfloor\log_2 m_p\rfloor$。下文证明

$$
 \sum_{i<q}\frac{C(W_i)}{h_i}
 \le \delta q+
 (3+2\ln(6u))\sum_{p\in S} n_p
 +5J\sum_{p\in S}\min\{n_p,1+\lfloor\log_2(48u)\rfloor\}. \tag{2}
$$

因此实际出现的赋值只占少数几层时，(2) 还可直接节省层数。对固定 $\delta$，后两项合计为 $O_\delta(B\ln(2s)+RJ)$。把两种 $W$ 的估计相加，除以 $q$ 取上极限，再让 $\delta$ 趋零就得到 (1)。

## 2. 一层中两个位置的真实约束

固定一层，写 $t=2^r\ln p$。由 $y_i\ge3$ 得 $W_i\le y_i^{5/2}$，故 $d_i/h_i\le5/2$。用稍宽的 $W_i\le y_i^3$ 和 $t\le d_i<2t$，这一层保留的位置满足

$$
 a=t/3\le h_i\le b=2ut .
$$

取这一层保留下来的相邻两笔 $i<j$。令 $g=j-i$，$E_l=\sum_{v<l}e_{i+v}$，$E=E_g$。展开奇步得到

$$
 2^E y_j=3^g y_i+c,\qquad c=\sum_{l=0}^{g-1}3^{g-1-l}2^{E_l}.
$$

若 $W(Y)=\alpha Y+\beta$，则

$$
 \Delta=2^E W_j-3^g W_i=\alpha c+\beta(2^E-3^g).
$$

因为 $p^{2^r}$ 同时整除 $2^E W_j$ 和 $3^g W_i$，所以它也整除差 $\Delta$。为界定这个差，令 $r_l=W_{i+l}-3^l2^{-E_l}W_i$。有 $r_0=0$，$\Delta=2^E r_g$。写 $e=e_{i+l}$，由递推直接得到

$$
 r_{l+1}=\begin{cases}
 (3r_l+1)/2^e & (W(Y)=Y),\\
 2+3(r_l-1)/2^e & (W(Y)=3Y+2).
 \end{cases}
$$

对 $l\ge1$ 归纳得 $0<r_l\le2^l$。事实上，当 $0\le r_l\le1$ 时两式都落在 $(0,2]$，当 $r_l\ge1$ 时两式都不超过 $(3r_l+1)/2\le2r_l$。再用 $3y_v+1\le(10/3)y_v$，得 $2^E y_j\le(10/3)^g y_i$，因此

$$
 p^{2^r}y_j\le\Delta y_j\le(20/3)^g y_i,
 \qquad t<h_i-h_j+2g. \tag{3}
$$

## 3. 只计附近高度的代价

在 $[i,j)$ 内只对落在扩大区间 $[a/4,2b]$ 的高度求和，记

$$
 K=\sum_{\substack{i\le v<j\\a/4\le h_v\le2b}}\frac1{h_v}.
$$

关键是保留带符号的高度变化量。我们有

$$
 \frac{d_i}{h_i}\le 2\ln(h_i/h_j)+5K. \tag{4}
$$

记 $\lambda=\ln(5/3)<5/9$。每步都有 $h_{v+1}\le h_v+\lambda\le2h_v$。把 $\ln h$ 截到 $[\ln A,\ln D]$，即先把 $h$ 限制在 $[A,D]$ 再取对数。截断后的正增量只能出现在 $A/2\le h_v\le D$，且至多为 $\lambda/h_v$。取 $[A,D]=[a,b]$，两端的高度都未被改变，故 $\ln(h_j/h_i)\le\lambda K$。

若曾低于 $a/4$，回到 $h_j\ge a$ 时，截到 $[a/2,a]$ 的对数高度累计正增量至少为 $\ln2$。若曾高于 $2b$，从 $h_i\le b$ 出发，截到 $[b,2b]$ 也有同一下界。这两种越界的正增量都只使用 $K$ 中的位置，故越界必有 $K\ge\ln2/\lambda>1$。

若 $K\ge2/3$，则 $2\ln(h_i/h_j)+5K\ge(5-2\lambda)K>70/27>5/2$，足以证明 (4)。

若 $K<2/3$，则没有越界。由柯西不等式和 $h_{i+l}\le h_i+l\lambda$，

$$
 K\ge\frac{g^2}{\sum_{v=i}^{j-1} h_v}
 \ge\frac{g}{h_i+\lambda(g-1)/2},
 \qquad \frac{g}{h_i}\le\frac{K}{1-\lambda K/2}<\frac{27}{22}K .
$$

结合 $d_i<2t$、(3) 和 $1-x\le-\ln x$，可得

$$
 \frac{d_i}{h_i}\le2(1-h_j/h_i)+4g/h_i
 \le2\ln(h_i/h_j)+5K .
$$

## 4. 在各层之间求和

在同一层相邻两笔间，半开区间 $[i,j)$ 两两不交。(4) 的对数项相消后合计至多 $2\ln(b/a)=2\ln(6u)$。最后一笔另计至多 3，只有一笔时也成立。故每个非空层的贡献至多

$$
 3+2\ln(6u)+5\sum_{\substack{v<q\\t/12\le h_v\le4ut}}\frac1{h_v}.
$$

对固定的 $p,v$，要使 $1/h_v$ 被计入，必须有 $h_v/(4u)\le 2^r\ln p\le12h_v$。两端之比为 $48u$，故至多有 $1+\lfloor\log_2(48u)\rfloor$ 个这样的层，也至多有 $n_p$ 个。这就证明了 (2)。

## 5. 适用边界与整数复算

对任意 $W>0$，记 $\operatorname{rad}(W)$ 为所有不同素因子之积。所选素数尚未计入的份额满足

$$
 0\le\sum_{p\in S}v_p(W)\ln p-C(W)
 \le\ln(W/\operatorname{rad}(W)).
$$

若另能证明右端除以 $h_i$ 的按位置平均趋零，就可从只计第一份的结论转到全部幂次。以上初等证明没有给出这个额外估计，也未推出轨道必然下降。

运行 `python -I -B checks/capped_primes.py`。[程序](checks/capped_primes.py) 检查 134 段真实轨道共 2680 个位置，每段按两种观测和五组素数与上限设置复算。共检查 5686 对同层相邻命中，含后一次原始赋值更高的 173 对。另有 5 次恰好等于截断阈值。计数含重复测试。

程序用整数幂判定层和高度区间，用 $x^{32}$ 的位数夹住 $\log_2 x$。核验 (4) 时用 $1-h_j/h_i$ 下界代替 $\ln(h_i/h_j)$，并用 $\ln2<7/10$ 低估 $K$。另用两列人工高度检查向上和向下越界的求和，这两列只检验截断步骤。所有有限检查都与一般证明分开。
