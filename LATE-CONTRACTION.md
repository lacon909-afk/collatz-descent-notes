# 首次严格下降前，任意一次倍率收缩的对数界

令 $x_0=n\ge2$，偶数走 $x/2$，奇数走 $(3x+1)/2$。考察任意时刻 $t$，要求 $x_j\ge n$ 对 $0\le j\le t$ 都成立。设前 $t$ 步有 $q$ 个奇输入，依次为 $y_0,\ldots,y_{q-1}$。同一个数出现多次就计多次。记

$$
D_t=t\ln2-q\ln3,\qquad
R_t=\sum_{i<q}\ln\left(1+\frac1{3y_i}\right),\qquad
A_t=\frac1q\sum_{i<q}\frac n{y_i}.
$$

**结论。** 若 $D_t>0$，即累计倍率低于 1，则对任何这样的轨段序列，沿 $n\to\infty$ 有

$$
\limsup\frac{3nD_t}{q}\ \le\
\limsup\frac{3nR_t}{q}=\limsup A_t .
$$

| 采用的对数逼近结果 | $\limsup A_t$ 的严格上界 |
|---|---:|
| Bondareva、Luchin、Salikhov 的定理 1 | 0.694851548142 |
| 另接受 OpenAI 第 382 组的曲线周期域声明 | 0.603653062711 |

$t$ 可以是首次收缩，也可以是任意晚的一次收缩，期间允许重复状态。无需限制 $q/n$。例如，落在 $[n,1.1n]$ 的奇输入所占比例至多为 $1.1A_t$，因此其上极限在两种假设下分别小于 0.764337 和 0.664019。这里没有给出具体的生效门槛，也没有证明这样的轨段存在或不存在。

关键在于把奇输入分成**块内没有重复值**的短段。每段从自己的首个奇数重新计时，再用末个奇数归一化。这能消去段首高度的影响，因而即使轨道先升得很高，各段也可使用同一套窗口估计。

## 1. 一个收缩或一次返回都需要足够多的奇输入

每个奇步带来一个因子 $1+1/(3y_i)$，所以 $x_t=n\exp(R_t-D_t)$。终点条件给出 $0<D_t\le R_t<q/(3n)$，特别地 $q\ge1$。又由 $0\le u-\ln(1+u)\le u^2/2$ 得

$$
0\le A_t-3nR_t/q\le 1/(6n).
$$

设对所有正整数 $v$ 和满足 $s\ln2-v\ln3>0$ 的整数 $s$ 有

$$
s\ln2-v\ln3\ge c v^{-\nu},\qquad
\kappa=\frac{1}{1+\nu},\quad c>0,\quad \nu>0. \tag{1}
$$

取 $(s,v)=(t,q)$ 得 $q>(3cn)^\kappa$。如果两次出现相同的奇输入，设相隔 $s$ 步、$v$ 个奇输入，计入前一次、略去后一次。对两端相等的这段用乘积公式，得到

$$
0<s\ln2-v\ln3=\sum_{\text{段内奇输入 }y}\ln(1+1/(3y))<v/(3n).
$$

故同样有 $v>(3cn)^\kappa$。这里无需找出最小周期。

取 $L=\lceil(3cn)^\kappa\rceil$，把 $q$ 个奇输入均分成 $\lceil q/L\rceil$ 块，长度相差至多 1。每块长度 $r$ 满足 $\lfloor L/2\rfloor\le r\le L$。同一块的编号差至多 $L-1$，块内奇输入必然互异。不同块可以重复任意多次。

## 2. 末项归一化的有限误差

本节只要求一块连续奇输入均不低于 $n$。块内重新编号，奇输入时刻为 $0=\tau_0<\cdots<\tau_{r-1}$，记 $X=y_0$。定义

$$
w_i=\frac{2^{\tau_i}}{3^i},\qquad
F=\frac{y_{r-1}w_{r-1}}n,\qquad
b_i=\frac{w_i}{F}.
$$

由 $2^{\tau_{i+1}-\tau_i}y_{i+1}=3y_i+1$ 得

$$
y_i w_i=X+\frac13\sum_{j<i} w_j,\qquad
b_i=\frac n{y_i}\prod_{j=i}^{r-2}\left(1+\frac1{3y_j}\right)^{-1}.
$$

所以 $0<b_i\le n/y_i\le1$，末项为 $n/y_{r-1}$。各因子离 1 的距离至多 $1/(3n)$，乘积离 1 的距离至多是它们的和。于是

$$
0\le\sum_{i<r}\frac n{y_i}-\sum_{i<r} b_i\le\frac{r(r-1)}{6n}. \tag{2}
$$

取 $\lambda=\log_2 3$、$\sigma=\log_2 F$。记 $\theta_i=\lbrace i\lambda+\sigma\rbrace$ 为小数部分，$d_i=\lfloor i\lambda+\sigma\rfloor-\tau_i$。则

$$
b_i=2^{-d_i-\theta_i},\qquad d_i\ge0,\qquad
y_i\le n\,2^{d_i+\theta_i}<2^{d_i}H,\qquad H=2n .
$$

这里 $X$ 没有上限。整块只平移一次，相邻奇输入时刻之差保留不变。末值若恰为 $n$，则末相位及末提前量均为零。

## 3. 从相位窗口到整条轨段

以下有限不等式只要求块内奇输入互异且均不低于 $n$。选取[加权相位证明](WEIGHTED-PHASE.md)第 2 节的两组参数。

| 行 | $p$ | $\eta$ | $\bar\rho$ | $P$ | $\kappa$ 的取值 |
|---|---:|---:|---:|---:|---:|
| 2 | 0 | 57/10 | 0.063705 | 75 | $1000000/5116201$ |
| 3 | 3 | 5/2 | 0.25507 | 1144 | $1/(2+\varepsilon)$，$0<\varepsilon\le1/2$ |

置 $k=\lceil\log_3(2n)\rceil$，$Q=r-k+1$，$a=\eta(1-2^{-p-1})/2$，$S_r(\sigma)=\sum_{i<r}2^{-\theta_i}$。当 $Q>0$ 时，

$$
\sum_{i<r} b_i\le S_r(\sigma)-
\frac Q{\eta k}\left[\ln\frac Q{Qe^{-ak}+Pk e^{\bar\rho(k-1)}}\right]_+ .\tag{3}
$$

方括号取与 0 的较大值。若 $Q\le0$，保留 $\sum b_i\le S_r(\sigma)$。

说明平移后为何仍能用原证明。窗口内首个 $d_j=u\le p$ 的位置称为锚点。它前面有 $\ell$ 项，从它开始还剩 $m=k-\ell$ 项。固定 $\theta_j$ 所在的相位格和后缀各提前量，日期差就是 $\lfloor h\lambda+\theta_j\rfloor+u-d_{j+h}$。计入末奇输入后，奇偶词长为 $B=\lfloor(m-1)\lambda+\theta_j\rfloor+u-d_{j+m-1}+1$。同一词的两个起点之差乘 $3^m/2^B$ 是整数，故它们同余模 $2^B$。可选锚值数至多为

$$
1+2^uH/2^B\le1+H3^{1-m}2^{d_{j+m-1}}\le4\cdot3^\ell 2^{d_{j+m-1}} .
$$

固定 $\ell$ 后，块内每个锚值至多对应一个窗口。原证明第 3 节的转移估计对所有初相位都成立。于是第 4 节对窗口损失 $\sum(2^{-\theta_i}-b_i)$ 作指数加权、求和与 Jensen 估计的步骤逐项适用，出现重数可取 1，得到 (3)。这里没有假定局部倍率收缩，也没有假定块尾高于块首。

为说明极限对所有块一致，取 $\lambda$ 的任一收敛分数 $h/d$。每组 $d$ 项与相应平移的等距格点的圆距逐项小于 $1/d$。任一半开弧两端各扩张 $1/d$，再计格点取整误差，该弧内点数至多比弧长乘 $d$ 多 3。对补弧同理。对 $2^{-x}$ 的水平集积分，函数值域宽度为 $1/2$，末尾不足 $d$ 项单独估计，故

$$
\left|\frac{S_r(\sigma)}r-\frac1{2\ln2}\right|\le\frac3{2d}+\frac d{2r}.
$$

先固定任意大的 $d$，再使最短块增长。各块都有 $r\asymp n^\kappa$、$Q/r\to1$，并且 $a>\kappa\ln3>\bar\rho$，所以

$$
e^{-ak}+\frac{Pk}Qe^{\bar\rho(k-1)}
\le \exp\left(-(\kappa\ln3-\bar\rho-o(1))k\right).
$$

在 (3) 中除以 $r$，再用 (2)，按块长加权平均。(2) 的总误差除以 $q$ 不超过 $(L-1)/(6n)\to0$，与块数无关。由此

$$
\limsup A_t\le \frac1{2\ln2}-\frac{\kappa\ln3-\bar\rho}{\eta}. \tag{4}
$$

更一般地，只要所有奇输入均不低于 $n$，且 $\liminf \ln q/\ln n\ge\kappa$，(1) 给出的返回长度仍有效。若 $q<L$，取一个块即可。最短块仍有 $r\ge n^{\kappa-o(1)}$，足以得到 (4)。比较 $D_t$ 与 $R_t$ 另需终值至少为实际起点。

## 4. 外部输入、适用范围与复算

- [Bondareva、Luchin、Salikhov，定理 1，印刷页 18](https://www.mathnet.ru/php/getFT.phtml?jrnid=cheb&option_lang=eng&paperid=619&what=fullt#page=4) 给出充分大高度时指数 $4.116201$ 的线性对数形式下界。取系数 $(s,-v,0)$。正差下若 $s\le2v$，高度至多 $2v$，否则差大于 $v\ln(4/3)$。有限例外吸收到 $c$，得到 (1) 的 $\nu=4.116201$。
- [OpenAI 算术张量几何第 382 组](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/382.md) 的[无理性指数声明](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/CurvePeriods/ApproximationAndSubspace.lean#L59-L65)适用于曲线周期域内的实无理数。在乘法群上从 1 分别积分 $dx/x$ 至 2、3，故 $\lambda=\ln3/\ln2$ 属于该域，素因数唯一分解保证它无理。若接受该声明，对每个固定的 $\varepsilon>0$，充分大的 $v$ 及任意整数 $s$ 都有 $|\lambda-s/v|\ge v^{-2-\varepsilon}$。乘以 $v\ln2$，得到 $\nu=1+\varepsilon$。先固定 $\varepsilon$ 对同一族轨段取上极限，再令 $\varepsilon\downarrow0$，仅在 (4) 的右端取 $\kappa=1/2$。没有使用 $\nu=1$ 的一致下界。本仓库未重编完整 Lean 依赖链，第二行保留为条件推论。

**与已有结果的关系。** [Hercher，定理 27 的证明](https://cs.uwaterloo.ca/journals/JIS/VOL26/Hercher/hercher5.pdf#page=20) 对整圈按连续奇步的段落控制倒数和。[Weaver，rStation 224](https://rstation.ai/problems/collatz/papers/224) 研究首次失败及无重复轨段上的仿射余项。[Nikzad、Frinkle、Bagherzadeh 的预印本](https://hexagonmath.org/pdf/2611.00033v1#page=1) 对每个大于 1 的奇值只计一次时给出倒数和估计。这里每次出现都计入，控制的是按起点和奇输入数缩放的平均值。上述三篇的数值结论均未用作证明前提。

**为何保留对数。** 从 $x_t=e^{-D_t}(n+W/3)$ 得 $W=3n(e^{R_t}-1)$。若 $q=o(n)$，则 $R_t=o(1)$，(4) 的上界也适用于 $\limsup W/q$。但若假设有一个最小值为 $n>1$ 的正周期，从该点连走 $j$ 圈，每圈含 $v$ 个奇输入且对数修正为 $\Delta>0$，则 $R_t/q=\Delta/v$，而 $W/q=3n(e^{j\Delta}-1)/(jv)$ 随 $j$ 无界。这个固定 $n$ 的例子只说明两种量的差异。

用 Python 3.8 或更新版在仓库根目录运行

~~~sh
python -I -B checks/weighted_phase.py
python -I -B checks/late_contraction.py
~~~

[第一项](checks/weighted_phase.py) 验证 (3) 所用的转移估计及参数。[第二项](checks/late_contraction.py) 用有理区间核验 (4) 的常数，另在真实奇输入块上检查平移、舍入边界与 (2)。有限检查无法验证外部定理或代替上述极限论证。
