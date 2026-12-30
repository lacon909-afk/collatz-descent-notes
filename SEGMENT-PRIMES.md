# 看完一段奇轨道后，能挑出多少贡献大的素数？

设 $y_0,\ldots,y_{q-1}>1$ 是连续的正奇输入，满足

$$
 2^{e_i}y_{i+1}=3y_i+1,\qquad e_i=v_2(3y_i+1).
$$

允许每段换起点、重复访问。写

$$
 h_i=\ln y_i,\qquad J=\sum_{i<q}\frac1{h_i},\qquad T=\frac{q}{1+J},
 \qquad D_S(u)=\sum_{p\in S}v_p(u)\ln p .
$$

**结论。** 设 $q\to\infty$ 且 $J=o(q)$，即每个固定高度以下的访问占比趋零。若非负整数 $s$ 可随段变化且 $s=o(\ln T/\ln\ln T)$，则

$$
 \max_{|S|\le s}\frac1q\sum_{i<q}
 \frac{D_S(y_i)+D_S(3y_i+2)}{h_i}\longrightarrow0. \tag{1}
$$

这里可以看完整段再选一组素数，组内没有大小限制，全段使用同一组。等价地，把每个素数在全段的归一化贡献加起来再排序，前 $s$ 名的合计占比趋零。[固定素数的证明](FIXED-PRIMES.md)允许更一般的仿射式，本篇只处理这两个式子。证明使用经典定量子空间定理。

若 $q$ 个输入互异，按大小排序后至多 $\sqrt q$ 个低于 $\sqrt q$，故 $J\ll q/\ln q$。此时可直接取 $s=o(\ln\ln q/\ln\ln\ln q)$。这也适用于任何假想的永不重复的正奇轨道。

在同样的互异条件下，若每个素数在每个数中只计第一份，初等方法就允许 $s=o(\ln q)$。详见[逐个素数限制幂次的估计](CAPPED-PRIMES.md)，其中还给出了各素数上限不同时的有限段不等式。

## 1. 计数目标

分别取 $W(Y)=Y$ 和 $W(Y)=3Y+2$。两式均为奇数，可从 $S$ 去掉 2。给定 $0<\delta\le1$，若 $D_S(W(y_i))\ge\delta h_i$ 就标记 $i$。设标记总数为 $M$。下文证明，对任意整数 $k\ge\max(2,|S|)$ 有

$$
 M\ll_\delta |S|\ln(2k)\lceil q/k\rceil+
             \exp(C_\delta k)(1+J). \tag{2}
$$

所有常数都与素数大小和轨段无关。关键是区分两类标记。若 $k$ 步后对数高度已降至原来的 $\delta/2$ 以下，定量子空间定理限制这种急降能从哪些高度出发。其余标记在同一个短块里高度可比，重复出现的素数幂受一个非零整数的大小限制。

## 2. 急降标记的坐标

考虑 $i+k<q$ 且 $h_{i+k}\le\delta h_i/2$ 的标记。先略去 $h_i<100 k^2/\delta$ 的位置，至多略去 $100 k^2J/\delta$ 个。写 $Y=y_i$，

$$
 E_j=\sum_{\ell=0}^{j-1}e_{i+\ell},\quad E_0=0,\qquad
 C_j=\sum_{\ell=0}^{j-1}3^{j-1-\ell}2^{E_\ell},
 \qquad 2^{E_j}y_{i+j}=3^jY+C_j .
$$

取 $n=k+1$ 维整向量 $x=(x_0,u_0,\ldots,u_{k-1})$，两种情形分别为

| $W$ | $x_0$ | $u_0$ | $u_j,\ 1\le j<k$ |
|---|---|---|---|
| $Y$ | $3^kY$ | $3^{k-1}$ | $3^{k-1-j}2^{E_j}$ |
| $3Y+2$ | $3^{k-1}(3Y+2)$ | $-3^{k-1}$ | $3^{k-1-j}2^{E_j}$ |

两行的坐标和都是 $2^{E_k}y_{i+k}$。因 $u_0$ 与 $u_{k-1}$ 互素，向量本原。每个非空坐标子和都非零。第二行唯一负项的绝对值小于 $x_0$，且它是奇数，其余 $u_j$ 都是偶数。

令 $H=\max_a |x_a|$ 为射影高度。由 $2^{E_j} y_{i+j}\le4^jY$ 得

$$
 h_i\le\ln H\le h_i+k\ln4+\ln2\le2h_i. \tag{3}
$$

## 3. 高度区间的个数与素数大小无关

使用 [Evertse–Ferretti，Annals of Mathematics 177 (2013)，式 (1.2)、(1.6)、(1.7) 及推论 1.3](https://annals.math.princeton.edu/wp-content/uploads/annals-v177-n2-p04-p.pdf#page=5)。在 $\mathbb Q$ 上取处集 $\{\infty,2\}\cup S$。每处取坐标形式，唯独在 2 处把 $x_0$ 换成坐标和。每处这 $n$ 个形式均线性无关。

对各处各形式 $L$，设

$$
 b(L,v)=-\frac{\ln(|L(x)|_v/\|x\|_v)}{\ln H}.
$$

有限处最大范数为 1，实处为 $H$。若一组**预先固定**的非负数 $a(L,v)$ 满足 $\sum a=n+\epsilon$，$0<\epsilon\le1$，则对满足 $b(L,v)\ge a(L,v)$ 的向量可用推论 1.3，原文指数取 $-a(L,v)$。例外真子空间由坐标子和消失刻画，已在第 2 节排除。余下高度或小于 $n^{n/\epsilon}$，或在至多

$$
 \left\lfloor 10^6\,4^n n^{12}\epsilon^{-2}\ln(6n/\epsilon)\right\rfloor
 \quad\text{个}\quad [A,A^\omega)\quad\text{内},\qquad
 \omega=2n\epsilon^{-1}\ln(6n).
$$

区间端点可以随 $S$ 和指数系统改变。下文只使用个数与宽度。

为了得到足够少的固定系统，记 $t_j=E_j\ln2/\ln H$。下表给出 $b$ 的下界，未列项取零。

| 处 | 形式 | 下界 |
|---|---|---|
| $\infty$ | $u_j$，$0\le j<k$ | $\max(0,1-t_j-\delta/(40k))$ |
| $2$ | $u_j$，$0\le j<k$ | $t_j$ |
| $2$ | 坐标和 | $t_k$ |
| $p\in S$ | $x_0$ | $v_p(W(Y))\ln p/\ln H$ |

第一行用 $k\ln3/\ln H\le\delta/(40k)$。前两行之和至少为 $k-\delta/40$。由急降条件和标记条件，后两行之和至少为

$$
 \frac{h_i+k\ln3-h_{i+k}+\delta h_i}{\ln H}
 \ge 1+\frac{\delta}{3}.
$$

末步用 (3) 中的加法上界与 $h_i\ge100 k^2/\delta$。把每项向下舍入到 $\eta=\delta/(100k)$ 的整数倍，损失至多 $(3k+1)\eta$。总和仍大于 $n+\delta/4$。按固定次序将多余部分从各项扣至恰好 $n+\delta/4$，每项最多扣到零。于是可取 $\epsilon=\delta/4$。

只需 $\exp(O_\delta(k))$ 组系统。事实上 $0\le t_0\le\cdots\le t_{k-1}\le1$，前两行分别单调，每行舍入后至多有 $\binom{k+\lfloor1/\eta\rfloor}{k}$ 种。由 (3) 和 $2^{E_k}\le4^kY$ 得 $t_k\le2$。最后一行总和不超过 1，故按素数从小到大排好后，至多有 $\binom{|S|+\lfloor1/\eta\rfloor}{|S|}$ 种。这里使用了 $|S|\le k$。先列出所有可能系统再用推论，避免让定理中的指数依赖单个解。

## 4. 把高度区间换成访问次数

小高度 $H<n^{n/\epsilon}$ 贡献至多 $(n/\epsilon)\ln n\, J$ 个位置。对一个大高度区间 $[A,A^\omega)$，令 $a=\ln A$，由 (3) 得 $a/2\le h_i\le\omega a$。定义

$$
 F(h)=\min(\ln(4\omega),\max(0,\ln(4h/a))).
$$

若从该区间出发且 $h_{i+k}\le h_i/2$，就有 $F(h_i)-F(h_{i+k})\ge\ln2$。把 $F(h_i)-F(h_{i+k})$ 对所有 $0\le i<q-k$ 求和，中间项相消后总和至多为 $k\ln(4\omega)$。其中负项的绝对值之和至多是单步上升量之和的 $k$ 倍，因为每一步至多属于 $k$ 个窗口。又有

$$
 (F(h_{j+1})-F(h_j))_+\le\ln(1+\ln2/h_j)\le(\ln2)/h_j
$$

这里用到 $y_{j+1}\le2y_j$。所以从一个区间出发的急降标记数至多是 $k\ln(4\omega)/\ln2+kJ$。对系统和区间求和，得到 (2) 右边的第二项。整个论证无需计算区间端点。

## 5. 其余标记的素数幂如何重复

末尾缺少 $k$ 步的至多 $k$ 个位置单独略去。把原段按顺序切成长度 $k$ 的块，不足一块的尾段已包含在略去的位置中。设整块末位为 $r$，记 $b=h_r$。若 $b<12k^2$，整块略去，所有这类块合计至多 $12 k^3J$ 个位置。

对保留的块，令 $I$ 为块内尚未处理的标记，满足 $h_{i+k}>\delta h_i/2$。因 $i\le r<i+k$ 且单步对数高度至多增加 $\ln2$，有

$$
 \tfrac12 b\le h_i\le4b/\delta\qquad(i\in I).
$$

固定 $p\in S$，置 $d_i=v_p(W(y_i))\ln p$。对 $i<j$ 都在 $I$ 中，令 $\ell=j-i$，从 $i$ 重新计算 $E=E_\ell,C=C_\ell$。写 $W(Y)=\alpha Y+\beta$，则

$$
 \Delta=2^E W(y_j)-3^\ell W(y_i)=\alpha C+\beta(2^E-3^\ell)\ne0 .
$$

当 $W(Y)=Y$ 时 $\Delta=C>0$，当 $W(Y)=3Y+2$ 时 $\Delta\equiv2^{E+1}\pmod3$。由 $C\le3^\ell 2^E$ 和 $2^E y_j\le4^\ell y_i$ 得

$$
 |\Delta|\le7\cdot3^\ell 2^E\le7\cdot12^\ell y_i/y_j .
$$

因为 $\gcd(W(y_i),W(y_j))\mid\Delta$ 且 $7\cdot12^\ell\le84^\ell<\exp(6\ell)$，所以

$$
 \min(d_i,d_j)\le\ln|\Delta|\le h_i-h_j+6k. \tag{3a}
$$

因此当 $t\ge b/k\ge12k$ 时，把所有 $d_i\ge t$ 的位置按时间排列，相邻两笔的对数高度至少下降 $t/2$。这样的笔数至多为 $1+8b/(\delta t)$。又 $d_i\le h_i+\ln5\le5b/\delta$。对计数函数积分得到

$$
 \sum_{i\in I}d_i
 \le k\,\frac bk+\int_{b/k}^{5b/\delta}
       \left(1+\frac{8b}{\delta t}\right)\,dt
 \ll_\delta b\ln(2k).
$$

对 $p\in S$ 求和。每个标记至少贡献 $\delta b/2$，故 $|I|\ll_\delta |S|\ln(2k)$。求和并把多项式费用并入指数项，得到 (2)。

## 6. 取极限与边界

固定 $\delta$，把 (2) 中的 $C_\delta$ 增大到至少 1。取 $k=\lfloor\ln T/(2C_\delta)\rfloor$。充分大时 $k\ge\max(2,s)$，且

$$
 \frac{M}{q}\ll_\delta \frac{s\ln(2k)}{k}+T^{-1/2}\longrightarrow0.
$$

在未标记处归一化贡献小于 $\delta$，在标记处至多为 $1+\ln5/h_i$。先对所有合格的 $S$ 取上界，令 $q\to\infty$，再令 $\delta\downarrow0$。两种 $W$ 相加即得 (1)。

结论没有控制每个位置各选一组素数的情形，也没有控制全部重复素因子的合计，更不能推出轨道必然下降。式 (1) 及 (2) 均不需要 abc 或截断 Vojta 猜想。

## 7. 对真实奇步上连续三数的应用

写 $N_i=3y_i+1=2^{e_i}y_{i+1}$，$B_i=(N_i-1)N_i(N_i+1)$。同样对 $|S|\le s$ 一致地有

$$
 \frac1q\sum_{i<q-1}\left|
 \frac{D_S(B_i)}{h_i}
 -\mathbf1_{\{2\in S\}}\left(1-\frac{h_{i+1}}{h_i}\right)
 \right|\longrightarrow0 .
$$

事实上 $B_i=3y_i\cdot2^{e_i}y_{i+1}\cdot(3y_i+2)$。由 (1) 和 $h_{i+1}/h_i\le 1+\ln2/\ln3$，三个奇数因子 $y_i,y_{i+1},3y_i+2$ 的平均贡献都趋零。其余用 $e_i\ln2=h_i-h_{i+1}+\ln(3+1/y_i)$，误差为 $O(J/q)$。

再用 [OpenAI 预印本中中心项权重的定义](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/build/main.tex#L12985-L12994)。记 $w_m=0$（$0\le m\le2$），$w_m=3.09+1.801(m-3)$（$m\ge3$）。则

$$
 \frac1q\sum_{i<q-1}\left|
 \frac{\sum_{p\in S} w_{v_p(N_i)}\ln p}{h_i}
 -1.801\,\mathbf1_{\{2\in S\}}\left(1-\frac{h_{i+1}}{h_i}\right)
 \right|\longrightarrow0 .
$$

对所选集合 $S$ 中的奇素数求和，用 $0\le w_m\le1.801m$ 和上面的 $y_{i+1}$ 项即可。仅当 $2\in S$ 时，另用 $w_{e_i}=1.801e_i+O(1)$。这样不会引入依赖所选奇素数大小的误差。此推论仅使用该文的定义。

## 8. 一个实际触发急降条件的例子

取 $p=277\cdot2^{1200}+1$，$Y=(p-2)/3$。程序用整数模幂验证 $3^{(p-1)/2}\equiv-1\pmod p$。任一素因子 $r\mid p$ 都是奇素数，3 模 $r$ 的阶整除 $p-1$ 却不整除 $(p-1)/2$，所以 $2^{1200}\mid r-1$，从而 $r>\sqrt p$。故 $p$ 为素数。

实际奇步是 $Y\to277\to13$，除二次数为 $1200,6$。取 $k=2,\delta=1/2,S=\{p\}$ 和 $W(Y)=3Y+2$。有 $\ln Y>1200\ln2>800$，$13^4<Y$，而 $W(Y)=p$。按第 3 节表格顺序，舍入后以 $1/400$ 为单位的下界依次为 $(397,0,0,396,398,399)$，把第一项减至 57 后总和为 $1250/400=3+1/8$。

[整数复算程序](checks/segment_primes.py)还检查坐标、局部赋值和块内间隔。为精确核验第 4 节的求和步骤，它在单步增量至多为 1 的整数高度 $\lfloor\log_2 y_i\rfloor$ 上对截断后的比值作有理数连乘。有限复算不承担定量子空间定理或极限论证的证明。
