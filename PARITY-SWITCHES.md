# 首次倍率低于 1 时，未下降的轨道需要多少次奇偶切换？

取正整数 $n>1$，每次奇输入走 $(3x+1)/2$，偶输入走 $x/2$。记前 $k$ 步的奇输入数为 $a_k$，令 $K$ 为首次满足 $3^{a_k}<2^k$ 的时刻。本文只看 $K$ 存在且 $T^K(n)\ge n$ 的情况，称为**未下降**。令 $a=a_K$，$w$ 计这 $K$ 个输入中相邻两位的奇偶改变次数，终点本身不再贡献一位。

**不限制奇偶排列。** 沿任何满足上述条件而 $n\to\infty$ 的序列，有

$$
\liminf\frac{w}{\ln n\,\ln\ln n}\ge
\frac{2}{\nu C_b\ln(1+g\rho_*)}.
\tag{1}
$$

| 对数逼近输入 | $\nu$ | 下界向下截取 |
|---|---:|---:|
| Rhin 的经典界 | 13.3 | 0.0308690070 |
| 另接受 [OpenAI 第 382 组的周期域结论](LOG-GAPS.md) | 取极限 1 | 0.4105577934 |

这里 $\lambda=\log_2 3$，$g=\lambda-1$，$f(d)=(d+1)\ln(d+1)-d\ln d$，且

$$
C_b=\ln4+2f(12),\qquad
\rho_*=\frac{25+\lambda}{24-\lambda(1+\lambda)}.
$$

两行都是渐近必要条件。它们不能排除高频切换，也没有断言这类起点无穷多。若另限定 [H/J 增长词](BLOCK-SWITCHES.md)，可以数整块之间的切换，该计数与这里逐位的 $w$ 不同。

[Weaver 143/v1，推论 6](https://rstation.ai/problems/collatz/papers/143/v1) 已由 [Weaver 15/v2，定理 9](https://rstation.ai/problems/collatz/papers/15/v2) 得到同量级的限制，且同时涉及起点和奇步数。本文不主张量级首创。下文直接用已发表的定量子空间定理推导明确系数，借鉴了上述预印本按高度区间估计的方法。

## 1. 将一串奇步和紧接的偶步配对

首次越线前，轨道的仿射式截距非负，倍率至少为 1。连同末端假设，每个状态都至少为 $n$。首位只能是奇输入，末位只能是偶输入，所以输入字唯一写成

$$
1^{u_1}0^{e_1}\cdots 1^{u_R}0^{e_R},
\qquad u_i,e_i\ge1,\qquad w=2R-1.
$$

最后一串恰在 $K$ 截断，允许终点仍是偶数。令 $x_0=n$，第 $i$ 对结束时为 $x_i$，其峰值为 $p_i=2^{e_i}x_i$。逐对利用 $2^{u_i}(p_i+1)=3^{u_i}(x_{i-1}+1)$，得

$$
\begin{aligned}
0<\Lambda&=K\ln2-a\ln3\\
&=\ln\frac{n+1}{x_R}+\sum_{i<R}\ln(1+1/x_i)-\sum_{i=1}^R\ln(1+1/p_i)
<R/n .
\end{aligned}
\tag{2}
$$

这让误差上界只需按奇串数计。尤其不要求终点与起点相差有界。

## 2. 每组只用一个坐标记录一对

从头起每 $m$ 对一组，余下不足 $m$ 对留作尾组。暂取 $m\ge2$ 且 $2m\le n$。在满组内重新编号，入口为 $x$，$A_i,E_i$ 为前 $i$ 对累计奇、偶步数，$A=A_m$，$E=E_m$，$P=A+E$，$E_0=0$。展开上节逐对等式并合并相邻的移位项，得到

$$
\begin{aligned}
z_0&=3^A(x+1),\\
z_i&=(2^{e_i}-1)2^{A_i+E_{i-1}}3^{A-A_i}\quad(1\le i<m),\\
z_m&=-2^{A+E_{m-1}},\qquad \sum_{i=0}^m z_i=2^P x_m .
\end{aligned}
\tag{3}
$$

非首项的二进赋值严格递增，任何非空非首项子和都不为零。为排除含首项的零子和，设 $r_{i-1}=1+\sum_{1\le j<i}z_j/z_0$。截到第 $i$ 对的同一等式给出

$$
r_{i-1}=\frac{2^{A_i+E_i}(x_i+2^{-e_i})}{3^{A_i}(x+1)}.
$$

于是 $|z_i|/z_0\le r_{i-1}/n$，包括末项。因此 $\sum_{i>0}|z_i|/z_0\le(1+1/n)^m-1<1$。

首串之后是偶输入，所以 $v_2(x+1)=u_1$。末项是负的纯 2 幂，故公因数恰为 $2^{u_1}$。置 $y_i=z_i/2^{u_1}$，射影高度为 $\mathcal H=y_0$，总和介于 0 与 $2\mathcal H$ 之间。组前已经历 $t$ 次奇输入时，置

$$
B=\log_2(n+1)+gt,\quad L=\log_2\mathcal H.
$$

奇步把 $x+1$ 乘 $3/2$，偶步使其减小，故 $\log_2(x+1)\le B$。由此

$$
\lambda A\le L=\lambda A+\log_2(x+1)-u_1\le B+\lambda A .
\tag{4}
$$

## 3. 固定有限个指数系统

采用 [Evertse–Ferretti，Annals 177 (2013)，推论 1.3](https://annals.math.princeton.edu/wp-content/uploads/annals-v177-n2-p04-p.pdf#page=5)，参见[式 (1.2)、(1.6)、(1.7) 与推论后的说明](https://arxiv.org/html/1008.2340v1#S1)。这里列明使用的特例，方便与下一篇对照。

在 $\mathbb Q$ 上用实、2、3 三个位置。每处取 $h$ 个独立形式，选自各坐标和坐标总和。每个形式的局部绝对值除以该处的最大坐标绝对值，要求所得比值不超过 $\mathcal H^{d_{iv}}$。若固定实指数皆非正且总和为 $-h-\varepsilon$，$0<\varepsilon\le1$，则排除例外子空间后，解的高度或小于 $h^{h/\varepsilon}$，或落入至多

$$
I(h,\varepsilon)=\lfloor10^6\,4^h h^{12}\varepsilon^{-2}\ln(6h/\varepsilon)\rfloor
$$

个区间 $[H_i,H_i^\omega)$，其中 $\omega=2h\varepsilon^{-1}\ln(6h)$。例外空间中的向量至少有一个非空坐标子和为零。区间位置不必已知。

这里 $h=m+1$。实处、3 处用坐标，2 处把首坐标换为总和。两个有限处的最大范数都为 1，实处为 $\mathcal H$。首项实指数为 0，2 和 3 处的指数分别位于 $[-2,0]$、$[-1,0]$。由 (3)，

$$
\mathcal H|\mathcal H|_3\left|\sum_i y_i\right|_2\le 2^{B-P}.
$$

因此首项归一化后的指数和至多 $-1+(B-P)/L$。其余坐标写成

$$
U_i=(A_i-u_1)/L,\quad V_i=E_{\min(i,m-1)}/L,\quad
c=\lambda(A-u_1)/L.
$$

$U_1=V_0=0$，$V_m=V_{m-1}$，$0\le c\le1$，且由末项 $U_m+V_{m-1}\le1$。按实、2、3 处顺序，各指数分别不超过

$$
c-gU_i+V_i-1,\qquad -U_i-V_{i-1},\qquad \lambda U_i-c .
$$

这里实处使用 $2^{e_i}-1<2^{e_i}$，其额外三进因子只会使第三项更小。末项三式取等。

取 $D=24m,\ D'=m^2$。将 $U_i,V_i$ 向下取到 $1/D$ 网格，记作 $\widehat U_i,\widehat V_i$。令 $c_-=\lfloor D'c\rfloor/D'$，$c_+=c_-+1/D'$。依次使用

$$
\min(0,c_+-g\widehat U_i+\widehat V_i+1/D-1),\quad
-\widehat U_i-\widehat V_{i-1},\quad
\min(0,\lambda(\widehat U_i+1/D)-c_-).
$$

首坐标的两个有限处指数向上取到 $1/D'$ 网格。将所有坐标相加，$\widehat V_i-\widehat V_{i-1}$ 之和至多 $E_{m-1}/L$，故整体指数和至多

$$
-(m+1)-\frac{A-B+e_m}{L}+\frac{1+\lambda}{24}+\frac{m+2}{m^2}.
$$

固定 $\rho>\rho_*$。长组指 $A\ge\rho B$ 的满组。由 (4)，

$$
\frac{A-B}{L}\ge\frac{\rho-1}{1+\lambda\rho}>\frac{1+\lambda}{24}.
$$

取 $\varepsilon=\tfrac12((\rho-1)/(1+\lambda\rho)-(1+\lambda)/24)$。充分大的 $m$ 下，将放宽后的指数同乘一个不超过 1 的正数，就能让总和等于 $-h-\varepsilon$，缩放只依赖取整结果。

两列网格各有 $m-1$ 个非负增量，合计格数至多 $D$，另有三个细网格数，所以系统数至多

$$
(2D'+1)(D'+1)^2\binom{D+2m-2}{2m-2}.
$$

由 (3) 排除了全部非空零子和。所有系统的大高度区间总数至多 $\exp(C_bm+O_\rho(\ln m))$，这里用 $\binom{26m}{2m}\le\exp(2mf(12))$。

## 4. 对数区间的长度与起点

每个奇串的长度至多为该串入口加一的二进对数，故 $B'=B+gA\le\lambda^m B$。长组还满足 $B'\le(1/\rho+g)A\le L$ 及 $L\le(\lambda/g)\lambda^m B$。因此落在同一大高度区间的所有 $[\ln B,\ln B']$ 都位于

$$
[\ln\log_2 H_i-\ln((\lambda/g)\lambda^m),\ \ln\log_2 H_i+\ln\omega].
$$

这些实际组区间内部互不重叠。每个大区间只需计 $m\ln\lambda+O_\rho(\ln m)$ 的长度，所有小高度合计 $O_\rho(\ln m)$。短组的长度至多为 $\ln(1+g\rho)$，尾组至多为 $m\ln\lambda$。于是

$$
Z=\ln\left(1+\frac{ga}{\log_2(n+1)}\right)
\le \frac Rm\ln(1+g\rho)+m\ln\lambda+\exp(C_bm+O_\rho(\ln m)).
$$

求 (1) 的下极限，只需考虑比值有界的子列，否则已成立。沿该子列 $\ln R=o(\ln n)$。因为 $K=\lceil\lambda a\rceil\le2a$，[Rhin 界，见 Rozier–Terracol 命题 6.3](https://arxiv.org/html/2502.00948v5#S6) 给出 $\Lambda\ge(2a)^{-13.3}$。另接受[周期域的无理性指数声明](LOG-GAPS.md)时，对每个固定 $\delta>0$ 则有 $\Lambda\gg_\delta a^{-1-\delta}$。两种情形结合 (2) 均给 $\liminf Z/\ln n\ge1/\nu$，其中先取 $\nu=13.3$ 或 $1+\delta$。

固定 $0<\xi<1$，选 $m=\lfloor(1-\xi)\ln\ln n/C_b\rfloor$。此时最终满足 $2m\le n$，尾组与长组总长度为 $o(\ln n)$。利用 $w=2R-1$，先令 $n\to\infty$，再令 $\xi\downarrow0$ 和 $\rho\downarrow\rho_*$，即得 (1)。条件版本最后才令 $\delta\downarrow0$。

## 5. 一个只用经典结果的显式门槛

设 $X=\ln n$，$t=\ln X$。本节给出一个很大的充分条件

$$
t\ge10000\quad\Longrightarrow\quad w>0.0275\,X t .
\tag{5}
$$

固定 $\rho=3/2$。对 $32\le m\le n/2$，第三节留给指数和的余量大于 $5/34-13/120-34/32^2>1/1000$，这里用了 $\lambda<8/5$。取 $\varepsilon=1/1000$，写 $h=m+1$，

$$
\begin{aligned}
N_m&=(2m^2+1)(m^2+1)^2\binom{26m-2}{2m-2},\\
F_m&=(m-1)\ln\lambda+\ln(1000h\log_2 h)\\
&\quad+N_m I(h,\varepsilon)\ln((\lambda^{m+1}/g)\omega),\\
D_s&=\ln(1+3g/2).
\end{aligned}
$$

合并 (2)、Rhin 界和第四节各区间长度，得到

$$
\ln\left(1+\frac{g(n/R)^{10/133}}{2\log_2(n+1)}\right)
< Z \le (R/m)D_s+F_m .
$$

对 $m\ge32$，有 $F_m<\exp(8.44m+20\ln m+42)$。具体地，二项式至多 $(13^{26}/12^{24})^m$，前因子至多 $12m^6$。因 $h\le2m$、$\ln(6000h)<m$，有 $I(h,\varepsilon)\le2^{14}10^{12}4^m m^{13}$。又 $\lambda/g<4$，对数因子至多 $m+\ln(16000m^2)<2m$。前两个加项各小于 $m$。合并后用 $2+24\cdot2^{14}10^{12}<e^{42}$ 和 $C_b<8.44$ 即得。

取 $m=\lceil25t/216\rceil$。此时 $1158\le m\le t<n/2$，且

$$
t-(8.44m+20\ln m+42)>m/5-216/25-20\ln m-42>16
$$

（右侧在 $m\ge1150$ 递增，且 $\ln1150<8$）。故 $F_m<2^{-16}X$，由 $X>t^3/6$ 也有 $4t<2^{-16}X$。若 $R\ge X^2$，(5) 直接成立。否则用 $\log_2(n+1)<2X$、$g>1/2$ 和 $R<X^2$，得 $Z>(10/133)X-2t$。因为 $3^{200}<2^{317}$、$e^{0.63}>1.8775$，有 $D_s<0.63$，从而

$$
0.63 R/m>Z-F_m>(10/133-2^{-15})X>3X/40.
$$

于是 $w=2R-1>(125/4536)Xt-1>0.0275Xt$。这个门槛没有使用第 382 组声明，对目前可直接枚举的起点没有数值优势。

[复算程序](checks/switch_constants.py) 用有理区间夹住系数，另重放 14,760 个真实短段，检查 (3)、公因数和峰值恒等式。这些短段用于核对代数关系，无须满足首次越线条件。程序没有验证外部定理或完成 Lean 形式化。
