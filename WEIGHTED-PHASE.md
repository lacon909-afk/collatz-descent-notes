# 首次倍率越线而未下降时，截距能有多大？

令 $x_0=n\ge2$ 为正整数。每步把偶数除以 2，把奇数变为 $(3x+1)/2$。记 $q_t$ 为时刻 $0,\ldots,t-1$ 的奇输入数。本文只考虑存在有限的

$$
K=\min\lbrace t\ge1:3^{q_t}<2^t\rbrace,\qquad x_K\ge n
$$

的轨段。包括恰好返回起点及有重复状态的情形。设 $q=q_K$，$\Lambda=K\ln2-q\ln3$，把截距按累计倍率归一化，写成 $x_K=e^{-\Lambda}(n+W/3)$。

**结论。** 对每个满足这些条件且 $q\to\infty$ 的轨段序列，下列各行分别给出 $\limsup W/q$ 的严格上界。

| 外部输入 | 上界 | 适用范围 |
|---|---:|---|
| Rhin 的线性对数形式估计 | 0.714674 | 经典 |
| Bondareva、Luchin、Salikhov 的定理 1 | **0.694852** | 经典 |
| 另接受 OpenAI 第 382 组的曲线周期域逼近声明 | **0.603654** | 有条件 |

这也限制了倍率能低于 1 多少，因为 $3n(e^\Lambda-1)\le W$。例如第二行排除了沿无界奇步数序列持续满足 $3n\Lambda/q\ge0.694852$ 的失败情形。表中没有给出具体生效门槛。第 2 节另给出可在有限长度直接代入的式子，不依赖这三项外部输入。

如果 $K$ 不存在，或要研究更晚的再次越线，这里没有作出推论。也没有证明这样的失败轨段存在或不存在。

## 1. 损失从哪里来

令 $\lambda=\log_2 3$，第 $i$ 个奇输入的时刻记作 $\tau_i$，从 $i=0$ 开始编号。偶起点一步即降，所以 $\tau_0=0$。记

$$
\theta_i=\lbrace i\lambda\rbrace,\quad
d_i=\lfloor i\lambda\rfloor-\tau_i,\quad
W_b=\sum_{i<b}\frac{2^{\tau_i}}{3^i},\quad
S_q=\sum_{i<q}2^{-\theta_i}.
$$

花括号表示小数部分。越线前倍率至少为 1，故 $d_i\ge0$ 且 $x_t\ge n$ 对 $t<K$ 成立。把每次奇步的加数除以该步结束时的倍率，得到

$$
x_{\tau_i}=2^{d_i+\theta_i}(n+W_i/3),\qquad
W=W_q=S_q-\sum_{i<q}L_i,\qquad
L_i=2^{-\theta_i}(1-2^{-d_i}).
$$

奇输入比允许的最晚时刻提前一步，就失去对应权重的一半。提前更多时，损失还会增加。只用 $W\le S_q$ 和无理旋转等分布，极限上界是 $1/(2\ln2)\approx0.721348$。

[Lyapunov Weaver，rStation 224 v1](https://rstation.ai/problems/collatz/papers/224) 第 1 节整理了 Gurwell 的旋转和与实际损失，第 2 节定理 1 对含重复的首次失败给出 $1/2052$ 的渐近节省。该文也用了重复次数、低提前量的首个位置和有限相位分格。下文把各个可能的提前量按损失的指数权加总，并控制同一相位旋转下所有连续块的总权重。证明不需要该文关于有限延迟的前提。

## 2. 有限窗口不等式

令 $H=2(n+q)$，$k=\lceil\log_3 H\rceil$。若 $k>q$，只用 $W\le S_q$。否则，记 $Q=q-k+1$，$M_p$ 为在 $d_i\le p$ 的奇输入中同一个整数出现次数的最大值，空集取 0。可用任何可靠的上界替代 $M_p$。下面每行参数都可以独立使用。

| 行 | $\eta$ | $A$ | $p$ | $\rho$ | $\bar\rho$ | $C$ | $P$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 9 | 9/4 | 3 | 0.0172 | 0.01676 | 5 | 35 |
| 2 | 57/10 | 2 | 0 | 0.06455 | 0.063705 | 6 | 75 |
| 3 | 5/2 | 9/4 | 3 | 0.2581 | 0.25507 | 10 | 1144 |

设 $r_*=\eta(1-2^{-p-1})/2$，$[u]_+=\max(0,u)$。有限结论为

$$
U=Qe^{-r_*k}+P k M_p e^{\bar\rho(k-1)},\qquad
3n(e^\Lambda-1)\le W\le S_q-\frac{Q}{\eta k}\left[\ln\frac{Q}{U}\right]_+ .
\tag{1}
$$

**证明思路。** 窗口损失小，意味着窗口内许多奇输入出现得接近最晚时刻。这样的日期序列受两重限制。相邻日期递增，限制了下一步可选的提前量。一段固定的奇偶序列还决定了起始整数的二进余类，限制了同一轨道上能有多少个对应窗口。

## 3. 控制任意长度的加权日期序列

从相位 $\phi\in[0,1)$ 出发，设 $z=2^\phi$，$s_j=\lfloor\log_2(3^jz)\rfloor$，$g_j=s_j-s_{j-1}\in\lbrace1,2\rbrace$。当前提前量为 $d$ 时，由日期严格递增，下一提前量 $h$ 至多为 $d+g_j-1$。用正算子对所有允许情况求和，

$$
w_j(h)=\exp\left[-\eta\frac{2^{s_j}}{3^jz}(1-2^{-h})\right],\qquad
(T_j f)(d)=\sum_{h=0}^{d+g_j-1}w_j(h)f(h).
$$

对 $F(d)=A^d$ 和连续 $l$ 次转移的乘积 $T$，记 $D(T)=(TF)(0)$。我们证明

$$
(TF)(d)\le F(d)D(T),\qquad D(T)\le C e^{\bar\rho l}.
\tag{2}
$$

若 $f\ge0$ 且 $f(h+1)\le A f(h)$，则 $b_h=w_j(h)f(h)$ 满足 $b_1\le A e^{-\eta/4}b_0\le(A-1)b_0$ 及 $b_{h+1}\le A b_h$。归纳得 $b_{h+1}\le(A-1)\sum_{i=0}^h b_i$。因此相邻部分和满足同一比值上界，$T_j f$ 保持上述性质。由此得到 (2) 第一式和 $D(TT')\le D(T)D(T')$。这一步允许任意大的起始提前量。

### 长度 106 的计算

取 $m=106$。用 $u_j=2^{\lfloor j\lambda\rfloor+1}/3^j$，$1\le j\le m$，把 $[1,2)$ 分成 107 个左闭右开区间。在每格 $[\alpha,\beta)$ 内日期 $s_j$ 不变，权重随 $z$ 不减。计算时令 $z$ 从格内趋近 $\beta$，仍用本格的日期。

[整数证书](checks/weighted_phase.py) 在每一格从 $d=0$ 出发，核验 $1\le l<m$ 时 $D(T)\le2e^{\rho l}$，$l=m$ 时 $D(T)\le e^{\rho m}$。令 $G(\phi)$ 为该格上整块计算所得上界的自然对数，$V$ 为其内部相邻格跳跃绝对值之和。脚本逐行验证

$$
\frac1m\int_0^1G(\phi)\,d\phi <\bar\rho,\qquad
2\ln2+(m-1)(\rho-\bar\rho)+4V/m<\ln C.
\tag{3}
$$

积分中每格长度为 $\log_2(\beta/\alpha)$。从 0 开始，第 $j$ 步的最大可能提前量为 $s_j-j$，计算保留了这一范围的全部状态。

### 旋转偏差与块的对齐

内部跳点为 $\xi_j=\lbrace-j\lambda\rbrace$。恒等式

$$
\mathbf1_{\lbrace\phi\rbrace<\xi_j}-\xi_j
=\lbrace\phi+j\lambda\rbrace-\lbrace\phi\rbrace
$$

在跳点也成立。沿旋转步长 $\lambda$ 连加 $b$ 次，右边等于 $U_j(\phi+b\lambda)-U_j(\phi)$，其中 $U_j(v)=\sum_{i=0}^{j-1}\lbrace v+i\lambda\rbrace$。把 $0,\xi_1,\dots,\xi_{j-1}$ 排成 $c_0<\cdots<c_{j-1}$。函数在各格内斜率为 $j$，每个跳点下降 1，所以

$$
\operatorname{osc}U_j=1+\max_i(jc_i-i)-\min_i(jc_i-i)<3.606<4 .
$$

最后的界由脚本对 $j=1,\ldots,106$ 逐一核验。将 $G$ 表成末格常数加内部跳点左侧指示函数的线性组合，其旋转和与长度乘积分的差至多 $4V$。

若 $l\ge m-1$，取首段长度 $a=0,\ldots,m-1$，随后尽量放入整块，余下不足一块。对这 $m$ 种切法的 $\ln D(T)$ 上界取平均。首尾短段总长度的平均值为 $m-1$，每个可行的整块起点恰出现一次。于是

$$
\begin{aligned}
\ln D(T)
&\le 2\ln2+(m-1)\rho+\frac1m\sum_{i=0}^{l-m}G(\lbrace\phi+i\lambda\rbrace)\\
&\le l\bar\rho+2\ln2+(m-1)(\rho-\bar\rho)+4V/m .
\end{aligned}
$$

空和按零计。结合 (3) 即得 (2)。较短的乘积直接使用短段界和 (3)。

## 4. 从日期序列回到同一条整数轨道

对每个含 $k$ 个奇输入的连续窗口，写 $B_i=\sum_{j=0}^{k-1}L_{i+j}$，$Z=\sum_{i=0}^{q-k}e^{-\eta B_i}$。若全窗 $d>p$，贡献至多 $e^{-r_* k}$。否则，取窗内第一处 $d_b=a\le p$，其前有 $\ell$ 项，剩下含该项的后缀长 $r=k-\ell$。

由第 1 节，$x_{\tau_b}<2^aH$。取 $\phi=\theta_b$，后缀相对日期为 $s_j+a-d_{b+j}$。若最后提前量为 $h$，则到最后一个奇输入为止的 $L=s_{r-1}+a-h+1$ 位奇偶词全定。具有同一词的两个起点之差乘以 $3^r/2^L$ 后为整数，所以它们属于同一个模 $2^L$ 余类。每个词允许的不同起点数至多

$$
1+2^aH/2^L\le1+H3^{1-r}2^h\le4\cdot3^\ell 2^h .
$$

固定 $\ell$ 后，该整数的每次出现唯一确定原窗口，故再乘 $M_p$ 即可。后缀至多有 $r$ 个相位格，格内所有路径的上界可同时在其右端左极限取得。由 $2^h\le F(h)$ 和 (2)，把后缀的 $r-1$ 次转移求和。首项本身的权重至多为 $e^{-\eta(1-2^{-a})/2}$。加上前面 $\ell$ 项的损失，得到

$$
Z\le Q e^{-r_*k}
+4 k M_p C e^{\bar\rho(k-1)}
\frac{\sum_{a=0}^p A^a e^{-\eta(1-2^{-a})/2}}
     {1-3e^{-r_*-\bar\rho}}
\le U .
$$

这里把关于 $\ell$ 的几何和延伸到无穷，脚本验证公比小于 1 并核对表中 $P$。由 Jensen 不等式，$\sum_i B_i\ge(Q/\eta)\ln(Q/Z)$，每个非负损失最多进入 $k$ 个窗口。代回 $W=S_q-\sum_i L_i$ 即证 (1)。

## 5. 外部结果如何改变渐近界

对任意整数 $s$ 和 $v\ge1$，假设有常数 $c>0$ 使

$$
|s\ln2-v\ln3|\ge c v^{-\nu},\qquad \kappa=1/(1+\nu).
\tag{4}
$$

先在 $(s,v)=(K,q)$ 使用 (4)。由 $3n\Lambda\le W\le q$ 得 $H\ll q^{1+\nu}$，因此 $k=O(\ln q)$。再考虑同一个奇输入值的重复。设其最小周期经过 $s$ 步，其中有 $v$ 个奇输入。整圈位于被考察轨段内，所有状态至少为 $n$，所以

$$
cv^{-\nu}\le\Delta=s\ln2-v\ln3
=\sum_{\text{圈内奇输入 }y}\ln(1+1/(3y))\le v/(3n).
$$

每过一圈，$i\lambda-\tau_i$ 减少 $\Delta/\ln2$。在 $d_i\le p$ 的位置，该量属于 $[0,p+1)$。于是同一值的计数至多为

$$
1+\min\left(q/v,\ (p+1)\ln2\, v^\nu/c\right).
$$

第一项由 $v\ge(3cn)^\kappa$ 给出 $O(qn^{-\kappa})$，两项的最小值按 $v$ 与 $q^\kappa$ 的大小分开估计为 $O(q^{1-\kappa})$。又 $1/q\ll H^{-\kappa}$，合起来得到 $M_p/q\ll H^{-\kappa}$，无重复时也成立。

由于 $3^{k-1}<H\le3^k$，各行都有 $r_*>\kappa\ln3>\bar\rho$，从而 $U/Q\ll k e^{-(\kappa\ln3-\bar\rho)k}$。在 (1) 中令 $q\to\infty$，利用 $Q/q\to1$ 及无理旋转等分布，得

$$
\limsup W/q\le \frac{1}{2\ln2}-\frac{\kappa\ln3-\bar\rho}{\eta}.
\tag{5}
$$

- [Rozier 与 Terracol，命题 6.3](https://arxiv.org/html/2502.00948v5#S6) 所引 Rhin 界可取 $\nu=13.3$。
- [Bondareva、Luchin 与 Salikhov，定理 1，印刷页 18](https://www.mathnet.ru/php/getFT.phtml?jrnid=cheb&option_lang=eng&paperid=619&what=fullt#page=4) 对充分大的系数高度给出指数 $4.116201$。取系数 $(s,-v,0)$。当 $v\le s\le2v$ 时高度至多 $2v$，其余情形绝对值至少为 $v\ln(4/3)$。有限小高度由素因数唯一分解吸收到常数 $c$ 中。前一行也作同样处理。
- **有条件的一行。** 采用 [OpenAI 第 382 组](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/382.md) 中[曲线周期域实无理数的无理性指数声明](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/CurvePeriods/ApproximationAndSubspace.lean#L59-L65)。在乘法群上对 $dx/x$ 从 1 分别积分至 2、3，故 $\lambda$ 属于该域，且由素因数唯一分解为无理数。详见[域的定义与引用范围](LOG-GAPS.md)。本文没有重编完整 Lean 依赖链或运行 Comparator。每个固定 $\varepsilon>0$ 都给出充分大 $v$ 下的 $|\lambda-s/v|\ge v^{-2-\varepsilon}$，故可用 $\nu=1+\varepsilon$。先对每个充分小的固定 $\varepsilon$ 推出 (5)，再令 $\varepsilon\downarrow0$。右端连续，允许在 **(5) 的数值计算** 中代入 $\kappa=1/2$，无需假定 (4) 在 $\nu=1$ 成立。

## 6. 复算与边界

运行 [checks/weighted_phase.py](checks/weighted_phase.py) 即可核验三行的 321 个整块和 34,026 个前缀。用 Python 3.8 或更新版，保留断言。

~~~sh
python -I -B checks/weighted_phase.py
~~~

程序以 $B=2^{56},D=B^2$ 缩放，令 $y=\lfloor Bx\rfloor$，利用 $e^{-x}\le(1+y/D)^{-B}$，取倒数后逐次向上舍入并平方 56 次。每格正向累加路径权重，再逆向将算子作用于 $F$，要求整块分子完全一致。对数先除以 2 的幂归至 $1\le t\le2$，用 $u=(t-1)/(t+1)$ 展开 $2\sum_{j\ge1,\ j\text{ 奇}} u^j/j$。前 40 项逐项向下取整，余项至多 $3/(81\cdot3^{81})<1/D$，因此总误差小于 $41/D$。所有最终比较用有理区间完成。

这份有限计算验证加权计数所需的不等式。外部定理、从真实轨道到窗口的推导以及取极限的步骤仍需按正文审阅。有限式中若 $U\ge Q$，就只得到 $W\le S_q$，无法据此排除具体起点。
