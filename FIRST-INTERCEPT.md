# 首次倍率收缩时的截距与奇步数

令 $x_0=n\ge2$ 为整数。快捷映射把偶数变成 $x/2$，把奇数变成 $(3x+1)/2$。记 $q_t$ 为前 $t$ 步的奇输入数。设

$$
 K=\min\{t\ge1:3^{q_t}<2^t\},\qquad
 q=q_K>0,\qquad
 x_K=\frac{3^q}{2^K}(n+W/3).
$$

只对这样的有限时刻作结论。$K$ 是**累计倍率**首次低于 1 的时刻，$x_K$ 仍可能需要与 $n$ 比较。下文分别研究两种情形。

* **允许末步跌破起点。** 第 1 至 3 节用初等不等式证明，沿 $q/n\to\infty$ 的序列有 $W/q\to0$，允许奇值重复。若 $n\ge32$，则 $q\ge17n$ 时 $W/q<0.59$，$q\ge40n$ 时 $W/q<0.49$，$q\ge64n$ 时 $W/q<0.45$。这些界没有使用对数逼近定理。
* **要求 $x_K\ge n$。** 沿 $n\to\infty$ 的序列，如果 $\lambda=\log_2 3$ 有随 $n$ 选取的收敛分母 $Q$ 满足 $\ln Q/\ln n\to1/2$，第 4 节证明 $\limsup W/q<0.598474468$。例如取各 $Q$ 对应的 $[Q^2/16,4Q^2]$ 的并集即可。若接受第 382 组给出的无理性指数输入，范围扩至所有高度，改进[此前的条件界](WEIGHTED-PHASE.md)。

本文没有断言存在满足上述极限条件的无限轨段序列，也没有证明所有起点都能严格下降。

## 1. 首次收缩给出的逐项约束

按出现顺序记前 $K$ 步的奇输入为 $y_i=x_{\tau_i}$，$0\le i<q$。令

$$
 w_i=\frac{2^{\tau_i}}{3^i},\qquad
 u_i=n+\frac13\sum_{h<i}w_h\quad (0\le i\le q).
$$

每个输入都在 $K$ 以前，故 $0<w_i\le1$。将 $x_t$ 乘以 $2^t/3^{q_t}$，每过一个偶步该量不变，每过第 $i$ 个奇步它增加 $w_i/3$。于是

$$
 y_i w_i=u_i,\qquad y_i\ge u_i\ge n,\qquad
 \frac{u_{i+1}}{u_i}=1+\frac1{3y_i},\qquad W=\sum_{i<q}w_i=3(u_q-n).
$$

最后一式允许 $K$ 落在一串偶步中。下文不使用第 $q+1$ 个奇输入。

## 2. 互异段与重复的整圈

对任意连续的 $l$ 个互异奇输入 $y_a,\ldots,y_{a+l-1}$，从小到大排列后第 $j$ 项至少为 $u_a+2j$，从 $j=0$ 起算。对 $z>1$ 有

$$
 6\ln(1+1/(3z))<2/z<\ln((z+1)/(z-1)).
$$

右侧不等式由对数的正项展开得到。按排序后的下界连乘，分子分母依次消去，给出

$$
 \left(\frac{u_{a+l}}{u_a}\right)^6
 \le \prod_{j=0}^{l-1}\frac{u_a+2j+1}{u_a+2j-1}
 =1+\frac{2l}{u_a-1}. \tag{1}
$$

若没有重复，取 $b=q$。若有重复，由奇到奇映射的确定性，序列从某个下标 $j$ 开始绕一个最小奇周期为 $L$ 的圈。令 $q=j+JL+r$，$0\le r<L$，取 $b=j+r$。这样前 $b$ 项互异，后面恰为 $J$ 圈，最后 $L$ 项也互异。设一整圈的乘积 $\prod(1+1/(3y))$ 为 $c>1$，不随圈的起点改变。故 $u_q=c^Ju_b=c\,u_{q-L}$。

置 $D=n/(n-1)$。对 $c\ge1$ 有 $6c\ln c\le c^6-1$，因为取 $s=\ln c$ 后，$e^{5s}-e^{-s}-6s$ 在非负半轴上凸，在零点的值和导数均为零。对最后一圈应用 (1)，得到

$$
 u_q\ln c\le\frac{u_{q-L}}6(c^6-1)
 \le\frac L3\frac{u_{q-L}}{u_{q-L}-1}\le\frac{DL}3.
$$

乘以 $J$ 后有 $u_q\ln(u_q/u_b)\le D(q-b)/3$。无重复时两边均为零。

## 3. 消去圈前长度

记 $x=q/n$，$A=W/q$，$Y=u_q/n=1+Ax/3$，$Z=1+2Db/n$。前 $b$ 项用 (1) 得 $(u_b/n)^6\le Z$。保留后面整圈的长度 $q-b$，两段相加给出

$$
 6Y\ln Y\le Y\ln Z+2Dx-(Z-1).
$$

用 $\ln Z\le\ln Y+(Z-Y)/Y$，右侧对 $Z$ 的依赖恰好消去，因而

$$
 5Y\ln Y+Y-1\le 2Dx,\qquad
 \boxed{5(A+3/x)\ln(1+Ax/3)+A\le6D.} \tag{2}
$$

当 $q/n\to\infty$ 时，$D\le2$，(2) 强制 $A\to0$。更精确地，若 $A\ge(\ln x)^{-2}$，则 $\ln(1+Ax/3)\ge\ln x-2\ln\ln x-\ln3$，其余情形 $A\ln x\to0$。因此在 $n$ 也趋于无穷时有 $\limsup A\ln(q/n)\le6/5$。

(2) 左侧对 $A>0$ 递增，固定 $A$ 时对 $x>0$ 也递增。后一个导数的符号由 $Ax/3-\ln(1+Ax/3)>0$ 决定。故对 $n\ge32$，只需在表中各行的门槛处把左侧与 $6\cdot32/31$ 比较。

| $q/n$ 下界 | 待排除的 $A$ 下界 | 左侧减 $6\cdot32/31$ 的严格下界 |
|---:|---:|---:|
| 17 | 0.59 | 0.024806 |
| 40 | 0.49 | 0.001080 |
| 64 | 0.45 | 0.121697 |

## 4. 把局部均值界用于首次截距

本节另设 $x_K\ge n$，并假设 $\ln Q/\ln n\to1/2$。由 $u_q/n=\prod_{i<q}(1+1/(3y_i))$ 得

$$
 0<K\ln2-q\ln3\le\ln(u_q/n)<q/(3n).
$$

若 $y_i=y_{i+v}$，对这两次访问之间的 $s$ 个快捷步也有 $0<s\ln2-v\ln3<v/(3n)$。令

$$
 B=\lfloor\min(\sqrt n,Q/2)\rfloor,\qquad
 M=\min\big(\{B\}\cup\{v\ge1:\exists s\in\mathbb Z,\quad
 0<s\ln2-v\ln3<v/(3n),\ v\in\mathbb Z\}\big).
$$

若 $1\le v\le B$，由收敛分数 $P/Q$ 既约且 $|\lambda-P/Q|<1/Q^2$，$v\lambda$ 到最近整数的距离至少为 $1/(2Q)$。故 $M=n^{1/2+o(1)}$，$q\ge M$。把 $q$ 个输入均分为 $\lceil q/M\rceil$ 个连续块，各块长度 $m$ 介于 $\lfloor M/2\rfloor$ 与 $M$ 之间，块内奇值互异。

由第 3 节，只需处理 $q<17n$。对下标从 $a$ 开始的每一块，取整数高度 $h=\lfloor u_a\rfloor$。块内有

$$
 n\le h\le(20/3)n,\qquad
 h\le u_i<h+1+m/3,\qquad y_i\ge h,\qquad
 0\le w_i-\frac{h}{y_i}=\frac{u_i-h}{y_i}\le\frac{1+m/3}{h}.
$$

所以只需局部估计 $h/y_i$ 的均值。这里 $m\le\sqrt h$，$m=h^{1/2+o(1)}$ 且 $\ln Q/\ln h\to1/2$。同一个 $Q$ 对所有块有效。

为明确局部估计的适用条件，取块末下标 $e=a+m-1$，另置 $b_i=w_i h/u_e$。于是 $y_e b_e=h$，$y_i b_i$ 逐项增加 $b_i/3$，$0<b_i\le h/y_i\le1$。这正是[固定平移对证明第 2 节](SHIFT-PAIRS.md#2-切成互异的奇输入块)在高度 $h$ 的末项归一化。块内相对日期为 $\tau_i-\tau_a$，初相位可任意。此后证明仅用连续奇输入、块内互异、上述长度、分母和归一化条件，不要求块首等于 $h$ 或块尾再次收缩。按[分层截止证明第 2 至 5 节](LAYER-SHIFTS.md#2-一个匹配的收敛分母就足够)，块内 $h/y_i$ 的均值上极限至多为 $0.598474467989213$。

每条轨段选取 $w_i$ 均值最大的一块，沿该块序列仍有 $h\to\infty$，且上面的逐项误差一致趋于零。全段均值不超过所选块的均值。合并 $q\ge17n$ 的初等界，得到

$$
 \limsup_{n\to\infty}\frac Wq\le0.598474467989213<0.598474468 .
$$

若采用 OpenAI [第 382 组的曲线周期域定理声明](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/CurvePeriods/ApproximationAndSubspace.lean#L59-L65)，则 $\lambda$ 的无理性指数为 2，因而全部趋于无穷的高度都有所需的分母，推导见[分层截止证明第 1 节](LAYER-SHIFTS.md#1-结论与高度范围)。此处引用锁定版本，未重新编译 Lean 依赖链。

**首次条件的作用。** 若允许任意迟到的收缩，$w_i\le1$ 会失效。例如从 1 出发沿 $1\to2\to1$ 走 $j$ 圈，则 $W/q=3((4/3)^j-1)/j$ 无界。这个固定起点的例子只说明两个量的区别。对任意迟到的收缩，[此前的估计](LAYER-SHIFTS.md)仍针对 $n/y_i$ 的均值。

## 5. 复算

[有理数程序](checks/first_intercept.py)以 $z=(Y-1)/(Y+1)$ 计算 $2\sum_{i=0}^{31}z^{2i+1}/(2i+1)<\ln Y$，核对表中三个严格余量。它另重放 5、7、27 的实际轨道，这三例都在首次收缩时下降。63 组人工乘积仅测试整圈切口和端点索引，不代表真实周期。[分层截止程序](checks/layer_shifts.py)核对第 4 节所引的压力积分与指数比较。两程序均不验证一般解析证明。

~~~sh
python -I -B checks/first_intercept.py
python -I -B checks/layer_shifts.py
~~~
