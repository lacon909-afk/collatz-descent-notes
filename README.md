# Collatz descent notes · 冰雹猜想阶段性研究

这里整理了关于真实正整数轨道的严格下降、合流和有限筛选结果及其复算程序。本文采用快捷步，奇数走 $(3x+1)/2$，偶数走 $x/2$。起点取 $n\ge2$。经过 $k$ 步且其中有 $a$ 个奇输入时，累计倍率为 $3^a/2^k$。

- **一个素数能在前后多少行内保持独有？** 每行取连续奇输入 $y$ 和 $3y-1,3y+2,6y+1$。只要 $2^{4423}-1$ 整除一格，它就不会整除同一行或前后各 89 行内的其他格。[两种初等证明和整数复算](WINDOW-PRIMES.md)还给出 179 行的真实例子，中心四格各有一个独有且恰出现一次的素数，合计贡献超过四格对数总和的四分之一。
- **过去两行能删光五格的独有素因子吗？** 可以。对相邻奇输入 $y,z$ 和 $3y-1,3y+2,6y+1$，即使连续六个奇输入都超过任意给定下界，五格中各自恰一次的素数 $p>3$ 也可能全部在过去两行出现，且没有一个在各自未来两行出现。[构造、四行最小入口与整数复算](EDGE-PRIMES.md)还在第 385 组预印本假设下，给出长轨段的例外边数上界。
- **高奇轨段上两个缩放值能隔多近？** 若所有奇输入均不低于 $2^{71}$，两项分别乘非负次的 2 幂后相差至多 2，则两项至少相隔 72,057,431,991 个奇步。若首项不被 3 整除，半径不超过 36,028,715,995 的窗口都无法缩放出连续三数。[证明与有理区间证书](HIGH-WINDOWS.md)还给出首项修正和周期推论。
- **缩放三个奇输入能否得到连续三数？** 在 $q$ 个互异的连续奇输入中，允许各项分别乘 $2^u3^v$，其中 $u,v$ 为任意整数。半径取 $\lfloor q^{0.2036}\rfloor$ 时，能在窗口内选出三项并缩放为连续正整数的中心只有 $o(q)$ 个。对指数坐标不共线的情形，半径可取 $\lfloor\sqrt q\rfloor$。[证明与三份整数复算](SCALED-TRIPLES.md)给出计数上界和实际命中样例。
- **连续三数中的独有素因子（有条件）。** 假设第 385 组预印本的三项乘积下界成立。若真实长奇轨段中低位访问稀少、平均除二次数有界，几乎每行的 $8y_i+3,8y_i+4,8y_i+5$ 至少有一项，其恰出现一次且避开窗口其余各格的素数乘积超过该项的 $1/36$ 次幂。[证明与两份整数复算](TRIPLETS.md)给出例外行数上界，也允许每行的组数与双侧半径同时增长。
- **双侧窗口中只出现一次的素数。** 对真实长奇轨段，考察 $y_i$ 和 $3y_i+2$ 中恰出现一次且避开邻近各行两列的素数。低位访问稀少、平均除二次数有界时，普通 abc 蕴含多数行两列同时保留几乎全部对数高度。[有限仿射族的充要条件与整数复算](AFFINE-WINDOWS.md)允许窗口增长，给出无条件的碰撞构造，并在第 383 组假设下另用首尾对数高度比控制统一半径。
- **全部完全幂的零密度（有条件）。** 假设第 383 组的一般截断 Vojta 不等式成立。对每个固定的奇步距离和固定的同一指数 $k\ge3$，两端 $3y+2$ 同为 $k$ 次幂的起点只有有限多个。若每个固定高度以下的访问占比趋零，$3y+2$ 为任意完全幂的位置占比也趋零，允许各位置的指数不同。[证明与整数复算](PERFECT-POWERS.md)另给出不依赖预印本的有限结论，任意 97 个连续奇位置中，立方根小于 60000 的命中至多三次。
- **从一个立方出发的三步上界（有条件）。** 假设第 383 组预印本在固定平面上的四直线截断估计成立。当 $3y_0+2=m^3$ 时，随后三次奇迭代的除二总次数 $E$ 满足 $\limsup_{m\to\infty} E/\log_2m=1$。若第三步后再次命中立方，则不同起点只有有限多个。对 $q$ 个连续奇输入 $y_i>1$，若 $\sum_{i<q}1/\ln y_i=o(q)$，命中比例的上极限至多为 $1/4$。[条件证明、例外集排除与整数复算](FOUR-LINES.md)。
- **相隔三次奇迭代的两个立方。** 假设 $3y_0+2=m^3$ 和 $3y_3+2=n^3$，其中 $y_i$ 为连续奇输入。若三步总除二次数为 3 的倍数，前两步合计除二 $\ell$ 次，则 $m<2^{6\ell}$。[证明与整数复算](THREE-STEPS.md)用 Voutier 的显式逼近定理和两项有限检查排除整个相反范围。
- **相隔一两次奇迭代的两个立方。** 记 $U(y)=(3y+1)/2^{v_2(3y+1)}$。对 $g=1,2$，使 $3y+2$ 和 $3U^g(y)+2$ 同为完全立方的正奇数 $y$ 只有有限多个。对 $q$ 个连续奇输入 $y_i>1$，若 $\sum_{i<q}1/\ln y_i=o(q)$，则 $3y_i+2$ 为立方的比例上极限至多为 $1/3$。[证明与整数复算](CUBE-PAIRS.md)使用 Padé 逼近和经典子空间定理，没有给出最大例外起点。
- **逐个素数限制幂次。** 对 $q$ 个互异的连续奇输入 $y_i>1$，看完整段后任选 $o(\ln q)$ 个素数。每个素数在每个数中至多计一份，得到的 $y_i$ 和 $3y_i+2$ 的素因子对数和除以 $\ln y_i$ 后，按位置平均一致趋零。[初等证明与整数复算](CAPPED-PRIMES.md)还给出允许重复访问、逐个素数提高幂次上限的估计。
- **看完整段再选素数。** 令 $T=q/(1+\sum_{i<q}1/\ln y_i)\to\infty$。对任意一组 $o(\ln T/\ln\ln T)$ 个素数，计入 $y_i$ 和 $3y_i+2$ 中的全部幂次，除以 $\ln y_i$ 后的平均对数贡献一致趋零。这一组可以按整段数据选出。[按段选择的证明和整数检查](SEGMENT-PRIMES.md)使用经典定量子空间定理。
- **固定素数的全部幂次。** 在越来越长、每个固定高度以下的访问占比趋零的真实奇轨段上，预先选定任意有限素数集。它在 $y_i$ 和 $3y_i+2$ 中的全部幂次所贡献的对数，除以 $\ln y_i$ 后按位置平均趋于零。[经典证明与一般仿射式分类](FIXED-PRIMES.md) 还说明了为什么 $3y_i+1$ 计入素数 2 时可达 1。
- **固定距离的最大公因数。** 在越来越长、每个固定高度以下的访问占比趋零的真实奇轨段上，固定 $r\ge1$，$\ln\gcd(y_i,y_{i+r})/\ln y_i$ 按位置的平均趋于零。[经典子空间定理证明](SPARSE-GCD.md) 去掉了这一结论对截断 Vojta 不等式的依赖，并给出把后项换成固定多项式时的间距词频率公式。
- **固定间距的精确极值。** 给定连续奇输入之间每次除以 2 的次数，可以精确计算[射影高度损失的上确界](FIXED-GAPS.md)，也能求出保证整条等差数列达到最大公因子的最小步长。对 $\ell\ge3$ 个奇输入，用末次间距之前的累计除二次数乘 $\ln2$ 来估计高度损失，最小统一系数为 $\lfloor\ell^2/4\rfloor$。这些是无条件的算术结论。
- **长轨段上多数奇输入的一次素因子。** 假设第 383 组预印本的截断 Vojta 不等式成立。对越来越长的真实奇轨段，若每个固定高度以下的访问占比都趋零，则对每个固定 $\xi>0$，除占比趋零的位置外，每个奇输入 $y$ 中恰出现一次的大于 3 的素因子之积都超过 $y^{1-\xi}$。[按访问次数的条件证明](ODD-VISITS.md) 允许换起点和重复访问。[固定间距的加强](SHARED-PRIMES.md) 表明，对任意固定 $s$，即使再删去随后 $s$ 个奇输入中出现的素数，结论仍成立。
- **每个位置的公因子与整份素幂。** 在正周期上，若 $\Delta=|2^k-3^a|>1$，每个轨道值 $x$ 都满足 $\gcd(x,\Delta)<\Delta^{37/100}$。对首尾相差至多 4 的轨段，$k\ge24728$ 也足够。[逐点证明与奇输入平均](GAP-FACTORS.md) 还估计了遇到共同素因子时扣掉它在 $\Delta$ 中全部幂次的损失。两项结论均无需 abc。
- **两种素因子平均。** 让轨段长度和最低点同时趋于无穷，仍可使重复素因子造成的对数缺损占比下极限至少为 $1/7$。[五步构造与平均估计](PRIME-MEANS.md) 用整数恒等式给出这个反例，并单独讨论假设 abc 时固定轨道前缀和高周期整圈的结论。
- **奇输入与周期截距的共同素因子。** 令 $\Delta=|2^k-3^a|$。沿任意 $a\to\infty$ 的真实轨段，除 $O(a^{3/4})$ 个奇位置外，其余奇输入 $y$ 均满足 $\gcd(y,\Delta)\le\Delta^{a^{-1/4}}$。这一界无需 $abc$。[证明与复算](ROTATED-INTERCEPTS.md) 还给出周期截距的逐点界，并单独说明采用第 383、385 组预印本时的推论。
- **奇输入均值低于 0.60 的条件界。** 在首次严格下穿前，取任意一次累计倍率低于 1 的时刻，计算此前所有奇输入 $y$ 的 $n/y$ 平均值，重复照计。[固定平移对估计](SHIFT-PAIRS.md) 结合[分层截止频率](LAYER-SHIFTS.md)，给出沿 $n\to\infty$ 的上极限严格小于 **0.598474468**。对全部高度使用 $\log_2 3$ 的无理性指数为 2 这一假设，可由第 382 组声明推出。在收敛分母 $Q$ 对应的 $[Q^2/16,4Q^2]$ 区间的并集上，无须这个假设。
- **同一轨段上的无环性。** 对 $41\le n\le797161$，在全程不低于 $n$ 的奇轨段中，取入口在 $[n,3n)$、长度相同的窗口。首尾各取至少 7 个间距，两端等长且不重叠，所得词对组成的简单二部图无环。若分别固定两端间距和，门槛降到 5。[有限证明与两个临界反例](ENDPOINT-FORESTS.md) 给出完整复算。
- **整数入口的投影集中度。** 将奇数入口按真实奇步间距赋权。[连续尺度的四角限制](MULTISCALE.md) 调整了[前篇](RECTANGLES.md)的辅助分母尺度，将单格总权和格权平方和的指数节省从 0.0000004 提高到 **0.000507**。若接受第 382 组的无理性指数声明，所需分母条件对全部充分增长的高度成立。这项估计针对整张入口表。
- **99 个起点区间的有限界。** 若 $2^{71}\le n<2^{170}$，截至任意一次累计倍率低于 1 时轨道都未跌破起点，则此前所有奇输入 $y$ 的 $n/y$ 平均值严格小于 0.655489717716。重复照计，步数不限。[有限证明与验证程序](FINITE-CONTRACTION.md) 不依赖渐近假设。
- **首次收缩的奇步数和总步数。** 对起点 $n\ge N$，在奇步数 $q\le64\lfloor\sqrt N\rfloor$ 范围内，若首次倍率低于 1 时仍未下降，则 $N=2^{71}$ 和 $2^{158}$ 两档分别只剩 584 和 586 对可能的步数。[有限筛选证明与逐行表](CROSSING-PAIRS.md) 允许重复状态。每一对的可实现性仍需另证。
- **单参数压力估计。** 对上述奇输入均值的上极限，使用经典对数逼近结果可得严格上界 0.694638325031。另接受第 382 组声明时，[单参数估计](PRESSURE.md) 给出 0.602373640865，并说明只调整此参数为何无法达到 0.60。
- **经典两对数间隔的复核。** [独立推导与有理数证书](TWO-LOGS.md)比较了原论文印刷参数下的两个局部峰。改用另一组参数和实积分估计，证明上述经典界所需的 $\|d\log_2 3\|\gg d^{-4.116201}$。证明仅涉及齐次情形。
- **连续奇步的段数。** 若累计倍率首次低于 1 时轨道仍不低于起点，$n\ge2^{71}$ 时至少有 109 段连续奇步，$n\ge2^{158}$ 时至少有 240 段。若终点严格高于起点，两档分别至少为 110、241 段。[奇数串下界与整数证书](ODD-RUNS.md) 允许任意奇偶排列，使用 Rhin 的显式估计。
- **首次倍率收缩的截距。** 把此时的值写成 $3^q(n+W/3)/2^K$，其中 $q>0$ 为奇输入数。[初等估计](FIRST-INTERCEPT.md)证明 $q/n\to\infty$ 时 $W/q\to0$，允许重复。若 $n\ge32$ 且 $q\ge17n$，就有 $W/q<0.59$。若收缩后仍不低于起点，[加权相位证明](WEIGHTED-PHASE.md)给出经典渐近上界 $0.694852$。在本文首项的分母条件下，新的分块证明把 $\limsup W/q$ 压到 $0.598474468$ 以下。
- **重复奇偶模式。** 若轨道先完整重复同一个非空奇偶模式至少两遍，再只走偶步直到累计倍率首次低于 1，那么同一步的轨道值严格小于起点。模式长度、排列和重复次数都没有上界。
- **有界数量的插入块。** 若增长段由 `110` 和 `1110` 任意拼接，`1110` 至多出现 20 次，且实际轨道随后只走偶步直到累计倍率首次低于 1，那么同一步严格下降。`110` 的个数没有上界。
- **任意奇偶排列的切换下界。** 在累计倍率首次低于 1 的时刻，若轨道仍不低于起点 $n$，则对 $\ln\ln n\ge10000$ 的起点，输入的奇偶切换次数超过 $0.0275\ln n\,\ln\ln n$。这一充分门槛极大。[逐位切换证明](PARITY-SWITCHES.md) 另列出经典结果和采用新周期域声明时的渐近系数。
- **增长块之间的切换下界。** 若增长词由两种块组成，随后只走偶步至首次倍率低于 1 而仍未下降，则在 $\ln\ln n\ge3603$ 时，两种块的切换至少有 $0.06\ln n\,\ln\ln n$ 次。[定量推导](BLOCK-SWITCHES.md) 和[固定串数引理](RUN-SUBSPACE.md) 分别给出显式门槛和较短的定性证明。
- **相邻两串的具体下界。** 对同一类增长词，若首次倍率低于 1 时仍未下降，两种块在 $n\ge2^{71}$ 时至少切换 378 次，在 $n\ge2^{158}$ 时至少切换 908 次。[配对证明与整数证书](PAIRED-BLOCKS.md) 覆盖回到起点及高出 1 至 4 的情形。
- **对数逼近与块数下界。** 若 $n\ge2^{158}$ 且上述轨道在首次倍率低于 1 时恰好到达 $n+4$，则 `110` 和 `1110` 分别至少出现 607 和 1,841 次。[证明与整数证书](LOG-GAPS.md) 另列出采用曲线周期域定理得到的渐近推论。
- **比起点高 4 的特定分支。** 在上述两种块组成的增长段中，对证明笔记列出的起始模式，若首次累计倍率低于 1 时轨道恰到 $n+4$，则在随后 111 步或 219 步内下降，具体上限取决于模式。
- **小幅上冲后的条件下降。** 对 $n\ge 2^{158}$，从 $n+d$（$0\le d\le4$）重新计时。若前 2777155680644301964114339 个快捷步内出现累计倍率低于 1 的前缀，轨道就在该步或更早降到 $n$ 以下。这个有限窗口由单侧连分数证书给出。
- **逆前驱筛。** 对访问 $n+4$ 的候选，十层奇到奇逆推在两条基余类中给出 1,191 个模 $3^{10}$ 的较小起点合流证书。另一构造给出任意长的真实有限轨段，避开深度至多 24 的指定小源筛。对允许任意拼接的块族，该筛首次在深度 25 有命中。详见 [逆前驱筛笔记](INVERSE-SIEVES.md)。
- **相差 4 的奇数同步合流。** 设 $x>1$ 为奇数，从 $x$ 到合流时的奇点都不低于 $x$。若 $x$ 和 $x+4$ 走相同次数的奇到奇映射后相遇，至少需 22 步。恰好 22 步的起点有五个模 $2^{35}$ 的余类。在其中一个子类上，逆查 23 个奇点各 23 层，只有最后一点的第 23 层有更小的奇源。详见 [最短合流时间与唯一较小奇源](ODD-MEETINGS.md)。
- **快捷步合流与最小祖先。** 对奇数 $x>1$，若从 $x$ 出发直到与 $x+4$ 同步合流都不低于 $x$，则最早在第 34 个快捷步合流，恰有五个模 $2^{34}$ 的余类。其中两类各有超过 15.3% 的起点满足一项更强的条件。即使允许任意晚到达，$x$ 和 $x+4$ 仍是能到达共同终点的最小两个不同正整数。详见 [五类起点与相对自然密度](SHORTCUT-MEETINGS.md)。
- **合流后的排名。** 在这两类中，从合流点 $q$ 再走一个奇步就可能出现更小的祖先。指定任意固定长度的连续奇输入再接一个偶输入，仍有超过 15.3% 的类内参数保持前两名。再接第二个偶输入，则 $(q-1)/2<x$ 必能到达该目标。详见[合流之后的最小祖先](AFTER-MEETING.md)。
- **入口两点筛。** 对 $n\ge28$ 的奇三倍数，从 $n+4$ 及其下一点逆推，至多 12 组便在模 $3^{12}$ 的 177,147 个候选余类中覆盖 73,045 个。这里的合流允许结束于偶点。详见 [入口两点筛](INVERSE-SIEVES.md#对任意足够大的奇三倍数检查入口和下一步)。
- **22 步联合筛。** 若原轨道实际到达 $n+4$，从这里再走 22 个快捷步，结合直接下降、较小源合流与入口三进筛，剩余约 3.05628% 的 $n\equiv3\pmod{12}$ 候选余类。详见 [联合筛与复算](INVERSE-SIEVES.md#从入口再走-22-个快捷步的联合筛)。
- **四个偏移的步数下界。** 采用 Oliveira e Silva (2010) 表 7 中一条首降纪录，任意 $n\ge28$ 在首次严格下穿前若能到达 $n+1$ 至 $n+4$ 中任一点，至少需要 10,439,860,591 个快捷步，其中至少有 6,586,818,670 个奇输入。对 $n\ge2^{60}$ 的证明独立于该表。详见 [最优相对间隔与步数下界](ADJACENT-GAPS.md)。只采用 1999 年表 4 的 [较短时限证明](OFFSET-CLOCK.md) 也保留供复算。
- **下穿前的最优相对间隔。** 若 $n\ge2^{60}$，尚未严格下穿且上述两个门槛中至少一个尚未达到，则当前值至少高出起点 110,358,067。这里从第一个快捷步算起。一般相邻分数给出仿射下界，并有无穷多个真实起点取等。详见 [一般定理与取等构造](ADJACENT-GAPS.md#一般形式)。
- **更高起点的步数下界。** 若 $n\ge2^{67}$，首次严格下穿前到达 $n+1$ 至 $n+4$ 中任一点至少需要 114,208,327,604 个快捷步和 72,057,431,991 个奇输入。这项证明不使用外部首降纪录。对全程不低于 $2^{67}$ 且终点不低于起点的非空轨段，只要上述两项中有一项未达门槛，终点就至少高出起点 680,645,784。详见 [整块估计和间隔证明](HIGH-SEGMENTS.md)。
- **任意两点的间隔。** 若全程不低于 $2^{67}$，且快捷步数小于 114,208,327,604 或奇输入数小于 72,057,431,991，则任意两个不同时刻的值至少相差 50,209,382，允许中间下降和任意长度的偶尾。另给出 $2^{60}$ 这一档的结果，以及窄区间访问次数和所有状态的倒数和上界。详见 [双侧间隔证明](TWO-SIDED.md)。
- **特定余类的独立复算。** 单用本仓库的计算，对 $n\ge28$ 且 $n\equiv3\pmod{12}$，首次下穿前若能到达 $n+4$，至少需要 $\max\{301994,v_2(n+1)+31\}$ 个快捷步。在前 524,288 步中，这套独立筛选仅留下第 301,994 步、190,537 个奇输入。允许先下穿时，最早入口是 $171$ 的第 27 步。详见 [起点上界与独立复算](INVERSE-SIEVES.md#从原起点到入口的最早时刻)。
- **任意晚的偏移访问。** 在任意 $2^{64}$ 个连续正整数中，首次严格下穿前曾到达 $n+1$ 至 $n+4$ 中任一点的起点 $n\ge28$ 占整个区间不到 0.15%。对任意有限偏移集合还有随区间长度和集合大小变化的一致上界。详见 [偏移访问计数](OFFSET-COUNTS.md)。
- **预定逆深的局限。** 对任意固定逆深，可构造无穷多个真实轨段，使从 $n+4$ 开始的前七个目标均无该深度内的较小奇源。详见 [有限深度的入口轨段](INVERSE-SIEVES.md#任意预定逆深都能避开的入口轨段)。
- **提前合流。** 在四个指定二进余类上，从 $n+4$ 起可在第 171、182、209 或 217 步给出较小起点的精确合流证书。短词恒等式只需要固定合流前的奇偶位。详见 [提前合流的余类与复算](INVERSE-SIEVES.md#直接在较短的快捷轨段上检验)。
- **越线前的奇步数下界。** 若轨道在首次倍率越线时到达 $n+4$，对两个指定增长前缀，核验所得下界分别约为 $7.92\times10^{41}$ 和 $1.20\times10^{60}$ 个奇步。三个指定二进余类的共同下界约为 $9.24\times10^{60}$。复算使用真实前缀的截距、起点余类和单侧逼近。详见 [越线长度笔记](CROSSING-LENGTH.md)。

这些结论涉及特定轨段、有限排除和起点计数。一般起点是否必然下降仍是开放问题。阶段性证明和复算由 AI 辅助完成。

## 复算

需要 Python 3.9 或更新版本，只用标准库。请用普通模式运行，复算条件通过 `assert` 检查。

```sh
python checks/binary_repeated_prefix_audit.py
python checks/fixed_insertions_batch_audit.py
python checks/q12_shadow_audit.py
python checks/collatz_five_gap_shadow_audit.py
python checks/small_overshoot_audit.py
python checks/inverse_sieves_audit.py
python checks/first_odd_meeting_audit.py
python checks/unique_source_audit.py
python checks/shortcut_meetings_audit.py
python checks/shortcut_rank_audit.py
python checks/rank_after_meeting_audit.py
python checks/log_gap_audit.py
python checks/paired_blocks.py
python checks/paired_blocks_replay.py
python checks/weighted_phase.py
python checks/late_contraction.py
python checks/pressure.py
python checks/two_logs.py
python checks/rectangles.py
python checks/multiscale.py
python checks/endpoint_forests.py
python checks/shift_pairs.py
python checks/layer_shifts.py
python checks/first_intercept.py
python checks/finite_contraction.py
python checks/crossing_pairs.py --check-table
python checks/odd_runs.py
python checks/run_subspace_audit.py
python checks/switch_constants.py
python checks/earlier_source_audit.py
python checks/entry_inverse_audit.py
python checks/short_prefix_audit.py
python checks/forward_entry_audit.py
python checks/entry_clock_audit.py
python checks/entry_phase_audit.py
python checks/offset_counts_audit.py
python checks/offset_clock_audit.py
python checks/adjacent_gaps_audit.py
python checks/high_segments_audit.py
python checks/two_sided_audit.py
python checks/entry_tail_audit.py
python checks/anchor_inverse_audit.py
python checks/crossing_length_audit.py
python checks/odd_visits.py
python checks/shared_primes.py
python checks/fixed_gaps.py
python checks/sparse_gcd.py
python checks/fixed_primes.py
python checks/segment_primes.py
python checks/capped_primes.py
python checks/cube_pairs.py
python checks/three_steps.py
python checks/four_lines.py
python checks/perfect_powers.py
```

完整命题、解析证明与外部定理依赖见 [Proof notes](PROOFS.md)。

用 `python checks/entry_phase_audit.py --native` 复算前 524,288 步内仅剩一种可能的结论，需要 `g++`。单独复算 262,144 步的排除可用 `python checks/entry_clock_audit.py --native --steps 262144`。

## English summary

For the four entries $y,3y-1,3y+2,6y+1$ at each odd input, a divisor $2^{4423}-1$ cannot recur in another entry of the same row or within 89 odd steps in either direction. [Window primes](WINDOW-PRIMES.md) gives two elementary proofs and a 179-row example. Four distinct primes occur exactly once each in the middle row and nowhere else in the window. Their logarithms sum to more than a quarter of the sum of the four entry logarithms.

For consecutive odd inputs $y,z$, consider $y,z,3y-1,3y+2,6y+1$. On arbitrarily high six-row segments, all five cells can have simple prime factors above 3, with every such prime also dividing a cell in the preceding two rows and none dividing any cell in the following two rows of its own window. [Edge primes](EDGE-PRIMES.md) gives an unconditional construction, two certified minima for four rows and a conditional bound on exceptional edges along long segments.

On an odd segment with all inputs at least $2^{71}$, two inputs that differ by at most 2 after independent multiplication by nonnegative powers of 2 must be at least 72,057,431,991 odd steps apart. [High windows](HIGH-WINDOWS.md) gives a rational certificate, a consequence for consecutive triples and the correction for an initial multiple of 3.

The prime set may also be chosen **after observing the entire segment**. Write $T=q/(1+\sum_{i<q}1/\ln y_i)\to\infty$. The mean contribution below tends uniformly to zero for sets of size $o(\ln T/\ln\ln T)$, with the same set used at every position. [Segment-dependent primes](SEGMENT-PRIMES.md) gives the proof and a worked example.

For every fixed finite set of primes, count their full multiplicities in $y_i$ and $3y_i+2$. On long odd segments with a vanishing fraction of visits below each fixed bound, the mean of their log contribution divided by $\ln y_i$ tends to zero. [A classical proof and sharp classification for affine forms](FIXED-PRIMES.md) also explain the exceptional role of 2 in $3y_i+1$.

For each fixed lag $r\ge1$, the mean of $\ln\gcd(y_i,y_{i+r})/\ln y_i$ tends to zero on long odd segments where the fraction of visits below every fixed bound tends to zero. [A proof using the classical Subspace Theorem](SPARSE-GCD.md) removes the truncated Vojta assumption for this gcd estimate. It also gives a frequency formula for polynomials in subsequent odd inputs.

For prescribed gaps between consecutive odd inputs, [the exact projective height loss](FIXED-GAPS.md) has a computable supremum. We also determine the least step of an arithmetic progression on which the coordinate gcd is maximal for all sufficiently large starts. Both results are unconditional.

Assuming the truncated Vojta inequality in OpenAI's group 383, consider long segments of odd inputs on which the fraction of visits below each fixed bound tends to zero. For any fixed number of subsequent odd inputs, [primes occurring once at the current input](ODD-VISITS.md) and [absent from all those subsequent inputs](SHARED-PRIMES.md) account for a fraction tending to one of its log height, averaged equally over visits. This is a conditional result and gives no descent criterion on its own.

The [fixed-shift pair estimate](SHIFT-PAIRS.md) with a [layer-dependent Fourier cutoff](LAYER-SHIFTS.md) bounds the limsup of the average of $n/y$ over odd inputs before any coefficient contraction that precedes strict descent. Repeated visits count. The bound is strictly below **0.598474468** as $n\to\infty$, assuming irrationality exponent 2 for $\log_2 3$ as implied by the statement in OpenAI's group 382. The same bound holds without this assumption along the union of $[Q^2/16,4Q^2]$ over convergent denominators $Q$ of $\log_2 3$.

The [endpoint forest certificate](ENDPOINT-FORESTS.md) covers $41\le n\le797161$. On a single odd orbit segment staying at or above $n$, take windows of any common length starting in $[n,3n)$. Join the first and last $r$ odd-step gaps as two words in a simple bipartite graph, with no overlap between the two ends. The graph is a forest for $r\ge7$, or for $r\ge5$ if the two gap sums are fixed separately. Explicit four-cycles show that both thresholds are sharp in this finite range.

The [multiscale rectangle argument](MULTISCALE.md) changes the auxiliary denominator scale in the [earlier proof](RECTANGLES.md). It improves the exponent saving from 0.0000004 to **0.000507** for both the maximum cell weight and the sum of squared cell weights. The table uses actual odd-step spacings. The irrationality exponent statement in OpenAI's group 382 would supply the required denominators.

For $2^{71}\le n<2^{170}$, a [finite proof across 99 bands](FINITE-CONTRACTION.md) bounds the mean of $n/y$ over all odd inputs $y$ strictly below 0.655489717716 at any coefficient contraction before strict descent. Repetitions count, and the number of steps is unrestricted.

For starts $n\ge N$ with at most $64\lfloor\sqrt N\rfloor$ odd inputs at a first coefficient crossing without strict descent, a [finite sieve](CROSSING-PAIRS.md) leaves 584 candidate pairs of odd and total step counts for $N=2^{71}$ and 586 for $N=2^{158}$. The table allows repeated states. Realizability of the surviving pairs remains open.

The [one-parameter pressure estimate](PRESSURE.md) gives an upper bound of 0.694638325031 for this limsup using a classical Diophantine estimate. The group 382 assumption gives 0.602373640865 with that method. The same note proves a limitation of this one-parameter approach.

The [two-logarithm note](TWO-LOGS.md) compares two competing maxima for the parameters printed by Bondareva, Luchin and Salikhov. A different parameter choice and a real integral estimate prove the homogeneous bound $\|d\log_2 3\|\gg d^{-4.116201}$ used here. The note includes a rational arithmetic certificate.

If the orbit has not descended at its first finite coefficient crossing, it has at least 109 [maximal runs of odd steps](ODD-RUNS.md) for $n\ge2^{71}$ and at least 240 for $n\ge2^{158}$. A strict overshoot raises each lower bound by one. The proof uses Rhin's explicit bound and an integer certificate.

At the first coefficient crossing write $x_K=3^q(n+W/3)/2^K$, where $q>0$ counts odd inputs. An [elementary estimate](FIRST-INTERCEPT.md) gives $W/q\to0$ as $q/n\to\infty$, including repeated states. For $n\ge32$ and $q\ge17n$ it gives $W/q<0.59$. If $x_K\ge n$, the [weighted phase bound](WEIGHTED-PHASE.md) gives $\limsup W/q<0.694852$ as $n$ grows. Under the same denominator condition used for the odd-input average above, the new block argument gives $\limsup W/q<0.598474468$.

Suppose the orbit is still at or above its starting value at the first coefficient crossing. With no restriction on the parity word, [parity changes](PARITY-SWITCHES.md) exceed $0.0275\ln n\,\ln\ln n$ when $\ln\ln n\ge10000$. For growth words built from `110` and `1110` followed by the shortest even tail to the crossing, [changes of block type](BLOCK-SWITCHES.md) number at least $0.06\ln n\,\ln\ln n$ when $\ln\ln n\ge3603$. Both thresholds are extremely large. A [qualitative proof](RUN-SUBSPACE.md) uses the classical subspace theorem.

For these growth words, if the first crossing ends at or above the start, the [paired-run certificate](PAIRED-BLOCKS.md) requires at least 378 block switches for $n\ge2^{71}$ and 908 for $n\ge2^{158}$. At the higher threshold, a crossing ending at $n+4$ also requires at least 607 copies of `110` and 1,841 copies of `1110`. The [logarithmic gap certificate](LOG-GAPS.md) separates the numerical bounds from a conditional application of the irrationality exponent for ratios of curve periods.

The [ranks after a meeting](AFTER-MEETING.md) can change in one odd step. In each of the two classes studied, prescribe any fixed positive number of consecutive odd inputs from the meeting point followed by an even input. More than 15.3% of starts with this prefix retain the two ranks throughout. A second consecutive even input always gives a target with a smaller ancestor.

For odd $x>1$, the [earliest synchronous shortcut meeting](SHORTCUT-MEETINGS.md) of $x$ and $x+4$ occurs after 34 steps if the orbit of $x$ stays at or above $x$ through the meeting. Exactly five residue classes modulo $2^{34}$ attain this minimum. In each of two classes, the starts for which $x$ and $x+4$ are the two least distinct positive ancestors of the meeting point have relative natural density greater than 15.3%. Ancestors may arrive at any time.

For odd $x>1$, suppose the odd orbit of $x$ stays at or above $x$ through its meeting with the orbit of $x+4$ after equally many odd-to-odd steps. The [sharp minimum is 22 steps](ODD-MEETINGS.md), attained on exactly five residue classes modulo $2^{35}$. On one subprogression the only smaller positive odd source among the first 23 positions and inverse depths 1 through 23 occurs at position 22, depth 23.

For $n\ge2^{67}$, a [finite-segment estimate](HIGH-SEGMENTS.md) raises the lower bounds for visits to offsets 1 through 4 before strict descent to 114,208,327,604 shortcut steps and 72,057,431,991 odd inputs, without importing stopping-time records.

The [two-sided bounds](TWO-SIDED.md) apply to any segment staying above the specified floor, even when its last value is lower than its first. They bound pairwise separation, visits to short intervals and the sum of reciprocals including both endpoints.

Combining a published stopping-time record of Oliveira e Silva (2010, Table 7) with a [sharp pre-descent gap](ADJACENT-GAPS.md), any visit from $n\ge28$ to one of $n+1,\ldots,n+4$ before strict descent requires at least 10,439,860,591 shortcut steps and 6,586,818,670 odd inputs. For $n\ge2^{60}$ the argument is independent of that table. Separately, [offset counts](OFFSET-COUNTS.md) bound the number of starts that reach any of a prescribed set of positive offsets before descent, with no time limit.

These notes study strict descent for specified families under the shortcut Collatz map. They cover a repeated parity word followed by an even tail, growth words over `110` and `1110` with at most twenty copies of `1110`, particular delayed-descent branches ending at $n+4$ at first coefficient crossing, and a conditional contraction window for a small overshoot. Further notes give smaller-source certificates, arbitrarily long finite trajectories that avoid a specified bounded-depth screen, and lower bounds on the number of odd inputs before some $n+4$ crossings. Exact-arithmetic scripts check the finite parts of the proofs.
