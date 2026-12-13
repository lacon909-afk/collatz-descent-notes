# 两种增长块的切换次数与显式起算点

采用[快捷映射](PARITY-SWITCHES.md)，用 1 表示奇输入，0 表示偶输入。考虑真实轨道上由 $H=110$ 和 $J=1110$ 任意拼成的非空增长词，再只走偶步直到累计倍率首次低于 1。令 $w$ 为增长词内从 $H$ 到 $J$ 或反向的切换次数。例如 $HHJJH$ 有三串、两次切换。**本页只数块的切换，不计块内的奇偶变化。**

若此时轨道值仍至少为起点 $n$，沿任何这样的 $n\to\infty$ 的序列都有

$$
\liminf\frac{w}{\ln n\,\ln\ln n}\ge
\frac{1}{\nu C d},
\quad
C=\ln4+\ln26+25\ln(26/25),\quad
d=\ln(1+\tfrac65(\tfrac34\log_2 3-1)).
\tag{1}
$$

- 用经典 Rhin 界可取 $\nu=13.3$，右端大于 $0.0654803523$。
- 另接受[第 382 组曲线周期域声明](LOG-GAPS.md)时，可以令 $\nu$ 趋于 1，给出大于 $0.8708886857$ 的下界。

**一个显式例子。** 只用经典结果，$\ln\ln n\ge3603$ 时，未下降要求 $w\ge0.06\ln n\,\ln\ln n$。这个充分门槛极大。在较小的给定高度，仍应使用[直接整数证书](LOG-GAPS.md)。

[Weaver 15/v2，定理 1 式 (1)](https://rstation.ai/problems/collatz/papers/15/v2) 已给同量级的路径，词典如何对应见[固定串数引理第三节](RUN-SUBSPACE.md)。这里直接用定量子空间定理。下文利用两种倍率必定交替这一点，将取整后的两列增量合在一起计数，以求出可复算的系数。

## 1. 增长段的尺度

前四节只要求 $n\ge25$ 和上述增长词，不需要末尾的偶步。记增长词总步数为 $L$，奇输入数为 $a$，末点为 $y$。置

$$
\lambda=\log_2 3,\quad \alpha=2\lambda/3,\quad \gamma=3\lambda/4,\quad
g_*=(2\lambda-3)/4,\quad b(x)=\log_2(11(x+5)),\quad Z=\ln\frac{b(y)}{b(n)} .
$$

$H$ 使 $x+5$ 乘 $9/8$，$J$ 使其乘 $27/16-9/(4(x+5))>3/2$。逐块取二进对数可得

$$
\max\{(\alpha-1)L,(\lambda-3/2)a\}\le b(y)-b(n)\le(\gamma-1)L.
\tag{2}
$$

同类相邻块合成一串。$H^u$ 要求 $8^u\mid x+5$，$J^u$ 要求 $16^u\mid11x+19$。故串长按快捷步计至多为 $b(x)$，而 $b$ 经一串至多乘 $\alpha$ 或 $\gamma$。

从头每 $m\ge4$ 串组成一组，剩余不足 $m$ 串单独保留。满组入口 $x$、出口 $x'$，长 $P$ 步。若 $P<6b(x)/5$，则 $\ln(b(x')/b(x))<d$。以下对其余长组估计。

## 2. 长组的整数坐标

组内第 $i$ 串结束时累计 $P_i$ 步、$A_i$ 个奇输入，$A=A_m$。令 $c_i$ 在 $H$ 串取 55，在 $J$ 串取 19。两种块在 $11x+c_i$ 坐标下都是纯乘法，换型时加上下一移位与原移位之差。于是

$$
z_0=3^A(11x+c_1),\quad z_i=(c_{i+1}-c_i)2^{P_i}3^{A-A_i}\quad(1\le i<m),\quad
\sum_i z_i=2^P(11x'+c_m).
$$

非首项移位差为 $\pm36$，二进赋值 $P_i+2$ 互异。又有 $\sum_{i>0}|z_i|/3^A\le36\sum_{i\ge1}(8/9)^i=288<294\le11x+c_1$，故没有非空零子和。

除公因数后记坐标为 $y_i$，高度 $\mathcal H=y_0>1$，总和在 0 与 $2\mathcal H$ 之间。公因数只有 2、3 因子。实处和 3 处取坐标，2 处用总和代首坐标。每个非首坐标的三处绝对值乘积为 1。未除局部最大范数的形式乘积满足

$$
(2\mathcal H)^{-1}\le Q=\mathcal H|\mathcal H|_3\left|\sum_i y_i\right|_2\le 2^{b(x)-P}.
$$

下端用正整数 $t$ 满足 $|t|_2\ge1/t$，上端可在除公因数前直接计算。因此 $P-b(x)-1\le\log_2\mathcal H\le b(x)+\gamma P$。长组有 $P\ge12$，$\gamma<6/5$，所以

$$
P/12\le\log_2\mathcal H\le61P/30,\quad Q\le\mathcal H^{-5/61},\quad
b(x')\le13\log_2\mathcal H .
\tag{3}
$$

## 3. 只数一列网格增量

归一化后的乘积为 $\mathcal H^{-m} Q$。为使用[定量子空间定理的区间形式](PARITY-SWITCHES.md)，需要有限多组固定的指数上界。写 $y_i=\pm2^{p_i}3^{q_i}$，$i>0$，令

$$
u_i=p_i\log_{\mathcal H}2,\quad v_i=q_i\log_{\mathcal H}3,\quad s_i=1-u_i-v_i .
$$

三者非负。置 $\Delta_i=v_i-v_{i+1}$，$1\le i<m-1$。相邻坐标的公因数和 36 相消，所以

$$
u_{i+1}-u_i=\Delta_i/\beta_i,\qquad
s_{i+1}-s_i=(1-1/\beta_i)\Delta_i,
$$

其中 $\beta_i$ 由第 $i+1$ 串确定，在 $\alpha,\gamma$ 间交替。将 $j<i$ 的 $\Delta_j$ 按 $\beta_j$ 分成两列分别累加。两列从零开始，合计 $v_1-v_i\le1$。

令 $D=25m$，$D'=mD$。将两列**累计量**分别向下取至 $1/D$ 网格，$u_1,s_1$ 向下取至 $1/D'$ 网格，代入累加式求 $\widehat u_i,\widehat s_i$。两者均不超过真值，且合计误差至多 $\eta=2/D+2/D'$，因为各累计量的两个系数非负且相加为 1。实、2、3 处真实指数 $(-s_i,-u_i,-v_i)$ 可以逐项放宽到

$$
-\widehat s_i,\quad-\widehat u_i,\quad\min(0,\widehat u_i+\widehat s_i-1+\eta).
$$

首项实指数为 0，2、3 两处分别在 $[-2,0],[-1,0]$，向上取至 $1/D'$ 网格。总损失至多 $(m-1)\eta+2/D'=2/25$。由 (3)，余量 $5/61-2/25=3/1525>1/1000$。同乘一个正数向零缩放，使指数和为 $-m-1/1000$。

每一步只有一列可能改变。给定起首类型，知道两列取整后的合计增量就确定每列的增量，零增量也不例外。$m-2$ 个非负整数增量之和至多 $D$。连同四个细网格数，系统数至多

$$
N_m=2(2D'+1)(D'+1)^3\binom{26m-2}{m-2}.
$$

## 4. 不需要确定高度区间在哪里

由 [Evertse–Ferretti 推论 1.3](https://arxiv.org/html/1008.2340v1#S1) 及其关于例外空间的说明，第二节已排除例外空间。每个系统的高度小于 $m^{1000m}$ 或落在至多 $I_m$ 个 $[H_i,H_i^{\omega_m})$ 内，其中

$$
I_m=\lfloor10^{12}4^m m^{12}\ln(6000m)\rfloor,\quad
\omega_m=2000m\ln(6m),\quad L_m=(1+\gamma/g_*)\gamma^m .
$$

由 (2) 和单串界，$g_*P\le b(x')-b(x)$，$b(x')\le\gamma^m b(x)$，故 $\log_2\mathcal H\le L_m b(x)$。结合同一高度区间内的 (3)，所有对应的 $[\ln b(x),\ln b(x')]$ 都包含在

$$
[\ln\log_2 H_i-\ln L_m,\ \ln\log_2 H_i+\ln(13\omega_m)] .
$$

实际组的区间内部互不重叠。所有小高度合计只需计到 $\ln(13000m\log_2 m)$。把短组和尾组加回，对任意整数 $m\ge4$ 均有

$$
Z\le\frac{w+1}{m}d+F_m,\qquad
F_m=m\ln\gamma+\ln(13000m\log_2 m)+N_m I_m\ln(13L_m\omega_m).
\tag{4}
$$

为给出可直接选取的 $m$，用 $F_m\le10^{20}m^{22}\exp(Cm)$。事实上，细网格及首串因子至多 $2\cdot51\cdot26^3m^8$，二项式至多 $\binom{26m}m\le(26^{26}/25^{25})^m$。再用 $\ln(6000m)\le3m$、$1+\gamma/g_*<31$ 及 $\ln(13L_m\omega_m)\le14+2\ln m+m/5\le5m$，乘积的常数小于 $3\cdot10^{19}$，足以留出两个加项。

设 $t=\ln Z\ge200$，取 $m=\lfloor(t-23\ln t-47)/C\rfloor\ge4$。因 $m\le t$、$20\ln10<47$，有 $F_m\le Z/t$，即

$$
w+1\ge \frac{Z}{d}(1-1/t)\left\lfloor\frac{t-23\ln t-47}{C}\right\rfloor .
\tag{5}
$$

这给 $\liminf w/(Z\ln Z)\ge1/(Cd)$。当 $t\ge3600$，用 $\ln3600<8.2$、$C<45/8$、$d<41/200$ 和 $\ln t/t$ 递减，右端超过 $0.801Z\ln Z$，故 $w\ge0.8Z\ln Z$。

## 5. 代入首次越线条件

现在才加上最短实际偶尾。由两种块在 $x+5$ 上的倍率上界，$T^K(n)<(3^a/2^K)(n+5)$。未下降给出 $0<K\ln2-a\ln3<5/n$。因此若有对数下界 $\gg a^{-\nu}$，则 $\liminf\ln a/\ln n\ge1/\nu$。由 (2) 得 $\liminf Z/\ln n\ge1/\nu$，代入 (5) 得 (1)。[两种外部输入的区别](LOG-GAPS.md)在这里才起作用，条件版本先固定 $\nu=1+\delta$，最后让 $\delta\downarrow0$。

最后验证开头的具体门槛。[Rhin 界](https://arxiv.org/html/2502.00948v5#S6) 给 $n<5(2a)^{13.3}$。写 $u=\ln\ln n\ge3603$，有 $b(n)\le2\ln n$、$\lambda-3/2>1/12$，于是

$$
Z\ge\ln(a/(12 b(n)))>\tfrac{10}{133}\ln n-u-5\ge0.0751\ln n .
$$

末步用 $10/133-0.0751>10^{-5}$ 与 $e^u\ge u^3/6>10^5(u+5)$。因此 $\ln Z>u-3\ge3600$，又 $0.8\cdot0.0751\cdot3600/3603>0.06$，结论成立。

[复算程序](checks/switch_constants.py) 检查系数和显式门槛中的数值比较，并用 $x=163465979$ 的真实前缀 $H^2J^2H^3J^4$ 核验长组向量及两列增量。此例只用于复核局部计算。
