# 首次指定惰性下降的文献基线

独立复核 · 2026 年 12 月 13 日 · 固定提交 [832a4c399c9d](https://github.com/FanShuwi/radical-isogeny-sqrt/tree/832a4c399c9d466f846b293347f2e6a23d95c091)

**在查到的材料里，能直接对齐完整输出的最强旧上界是 $\ell^{1/2+o(1)}d$ 位运算。** 这是固定提交中单块定理的换算。外部文献中，未找到在所给区间内从相同输入出发、完成指定分支且达到期望位成本 $\ell^{1+o(1)}d^{-1/3}$ 的定理。新界目前是待核主张。本文不作首创认定，也没有给出一般算法的下界。

## 哪些算法能直接比较

设 $\ell$ 在实际自同态环处惰性，$j\in\mathbb F_p\setminus\{0,1728\}$，$p=\ell^{O(1)}$。扩张次数 $d=\operatorname{ord}_\ell(p)$ 为奇数，满足 $\ell^{12/25}\le d\le\sqrt\ell$。所有成本从给定数据开始计算。旧稿定理按原陈述引用。

输入为显式幂基 $K=\mathbb F_{p^d}$、普通 Tate 曲线、确切阶为 $\ell$ 的标记 $P$ 和合法根 $\alpha\in K$。没有目标曲线、已知下降、预存核多项式或辅助扭点像。输出包括规范 Vélu 商、同一个 $\alpha$ 决定的下一点的两个坐标、Tate 参数和坐标变换。无需展开次数 $\ell$ 的有理映射。

| 方法 | 实际得到的对象 | 本题位成本 |
|---|---|---|
| 固定提交的单块算法 | 完整指定输出 | $d\sqrt{\ell}\cdot\ell^{o(1)}$ |
| 平方根 Vélu 加小扭点插值 | 规范商、带符号正向映射的紧凑表示 | $d\sqrt{\ell}\cdot\ell^{o(1)}$ |
| 每条轨道取一个代表 | 商和少量正向像，或展开核多项式 | $\ell^{1+o(1)}$ |
| 先给出目标或下降映射 | 重构、求值、取对偶或搬运 | 另有输入，须补首次构造费 |
| 新摘要中的算法 | 声称完成指定输出 | $\ell^{1+o(1)}d^{-1/3}$，待核 |

表中第二、三行是将原文工具用于本题后的计价。这两行都计入了完成所列正向任务的首次准备费。取 $d=\ell^\theta$，旧、新位指数分别为 $1/2+\theta$ 与 $1-\theta/3$。在 $\theta=12/25$ 处是 $49/50$ 与 $21/25$，在 $\theta=1/2$ 处是 $1$ 与 $5/6$。若新界成立，节省因子从 $\ell^{7/50}$ 到 $\ell^{1/6}$，均忽略 $\ell^{o(1)}$ 因子。

## 旧界与分支的出处

[选根稿 Theorem 1](https://github.com/FanShuwi/radical-isogeny-sqrt/blob/832a4c399c9d466f846b293347f2e6a23d95c091/selected-root-isogenies.md) 取单块 $N=\ell$，为 $\widetilde O(\sqrt{\ell})$ 次 $K$ 运算，包含依赖输入的准备。显式幂基上一乘或一逆可用 $d^{1+o(1)}(\log p)^{1+o(1)}$ 位完成。这里 $p=\ell^{O(1)}$。[旧复核](https://github.com/FanShuwi/radical-isogeny-sqrt/blob/832a4c399c9d466f846b293347f2e6a23d95c091/PREPRINT_REVIEW_2026-12-13.md) 的剩余因子技巧在 $G=\gcd(\ell,p^d-1)=\ell$ 时只剩 $B=1$。[惰性粘合笔记](https://github.com/FanShuwi/radical-isogeny-sqrt/blob/832a4c399c9d466f846b293347f2e6a23d95c091/inert-gluing.md) 的首次代价含 $(\log |K|)^{O(1)}$，不能据此消去 $d$。

[Decru 2026/2595](https://opencryptology.org/2026/2595.pdf#page=8) 的 Theorem 3.1(1)–(3)、Proposition 3.2、Lemma 2.2 和 §3.4 固定了 $\alpha=-\beta$、带符号点及 Tate 变换。[2026/2661，Proposition 4.1](https://eprint.iacr.asia/2026/2661.pdf#page=15) 的奇数次 $N\ge 11$ Tate 步给出 $10N$ 次乘法的公式。已给定根，仍须计算该根对应的点。

# 为什么能在小域上计算指定商

沿用固定提交中“惰性”的局部条件，即 $\mathcal O=\mathrm{End}(E)$ 在 $\ell$ 处为非分歧二次扩张的极大整环。因此 $\mathcal O/\ell\mathcal O\simeq\mathbb F_{\ell^2}$。如果仅知 $\ell$ 在 CM 域惰性，仍须排除 $\ell$ 整除实际自同态环的导子。以下是对输入承诺的独立推论。

## 曲线模型和 Frobenius

因 $j\in\mathbb F_p\setminus\{0,1728\}$ 且 $d$ 为奇数，在 $\mathbb F_p$ 上取同 $j$ 的短模型及其二次扭曲，恰有一个与输入在 $K$ 上同构。先配方、平移，再由短模型系数比求缩放因子的平方。非平方元在奇次扩张中仍为非平方元。平方测试、抽平方根和坐标搬运都要计费。这里可用 [Doliskani–Schost，Theorem 1](https://cs.uwaterloo.ca/~eschost/publications/sqrt-paper.pdf) 取 $t=2,s=1$，配合快速模复合，期望 $d^{1+o(1)}\ell^{o(1)}$ 位。这里沿用惰性笔记的 $p>3$。下面的判别式约束也排除了渐近参数中的小特征。

记选定模型为 $E_0$，把标记仍记为 $P$，$\pi$ 为 $p$ 次 Frobenius。$E_0[\ell]$ 是 $\mathcal O/\ell\mathcal O$ 上的一维空间。$\pi^d$ 固定非零的 $P$，故 $\pi^d=1\bmod\ell$。因 $d\mid\ell-1$，$\pi\bmod\ell$ 属于 $\mathbb F_\ell^\times$，是标量 $\lambda$。行列式给出

$$
\lambda^2=p\bmod\ell,\qquad \operatorname{ord}(\lambda)=d,\qquad
H=\langle-1,\lambda\rangle=\langle-1,p\rangle,\qquad |H|=2d.
$$

每条核线都在 $\mathbb F_p$ 上稳定，且每个非零核点的横坐标轨道恰有 $d$ 个元素，因为 $d$ 为奇数。横坐标轨道总数为 $m=(\ell-1)/(2d)$。规范商和正向映射可在小域定义，标记本身仍在大域。求商的输入只用到核线，指定根在此步没有带来额外加速。回到原 Tate 模型需在商端配合源端的变量变换，保持微分归一化和原根的坐标约定。

## 合法根进一步约束了 $p$

由 [Decru，Theorem 3.1 和 Lemma 3.13](https://opencryptology.org/2026/2595.pdf#page=17)，取几何点 $R$ 使 $\phi(R)=P'_\alpha$，则 $[\ell]R=P$。令 $U=(\pi^d-1)/\ell\in\mathcal O$。由于 $P'_\alpha$ 在 $K$ 上有理，$U(P)=(\pi^d-1)R\in\langle P\rangle$，故 $U\bmod\ell$ 也是标量。这只是存在性推导，不要求构造 $R$。

写 $\pi=a+\ell Z$，其中 $a$ 是 $\lambda$ 的整数提升。模 $\ell$ 有 $U=(a^d-1)/\ell+da^{d-1}Z$，且 $da^{d-1}$ 是单位。因此 $\pi$ 在 $\mathcal O$ 中模 $\ell^2$ 为标量。由判别式公式得

$$
\ell^2\mid[\mathcal O:\mathbb Z[\pi]],\qquad
\ell^4\mid 4p-t_p^2,\qquad p\ge \ell^4/4,\quad t_p=\operatorname{tr}(\pi).
$$

这里用到 $\pi\in\mathbb Z+\ell^2\mathcal O$，故 $\mathbb Z[\pi]\subseteq\mathbb Z+\ell^2\mathcal O$。这也解释了为何把一般可下降问题的 $O(\sqrt p)$ 级估计搬来，给不出这里的目标界。没有假设满足这些承诺的样本能高效生成。

# Frobenius 与平方根 Vélu 能否直接合用

## 平方根 Vélu 已经给出带符号正向像

[Bernstein–De Feo–Leroux–Smith，arXiv:2003.10118v1](https://arxiv.org/pdf/2003.10118#page=8) 的 Definition 4.6、Lemma 4.9、Algorithm 2、Theorem 4.11 和 Example 4.12 用加法分解 $S=(I\pm J)\sqcup D$ 求核多项式的值。代价为 $\widetilde O(\max\{|I|,|J|,|D|\})$ 次工作域运算，另计所需倍点。标准选择将三者控制在 $O(\sqrt\ell)$。

Example 4.13 允许固定阶导数。§5.1 明写了 Montgomery 模型的纵坐标恢复，§5.2 计算商。对短 Weierstrass 规范映射 $X=F(x)$，有 $Y=yF'(x)$，可用 [Bostan–Morain–Salvy–Schost，Proposition 4.1](https://www.ams.org/mcom/2008-77-263/S0025-5718-08-02066-8/S0025-5718-08-02066-8.pdf#page=8) 核对。给定一个正向输入点，符号本身不会带来新的渐近障碍。指定根要求找出对偶纤维中的那一个点。

## §4.14 的索引条件是关键

[原文 §4.14，Irrational generators](https://arxiv.org/pdf/2003.10118#page=9) 已提出把两边索引各写成完整 Frobenius 轨道的并，以便在基域组装结果式。这要求加法分解同时适应乘法轨道。原文没有给出覆盖本题参数的构造。

**一个可直接检验的限制。** 对 Example 4.12 每对正负只取一个代表的 $S$，若 $I,J$ 都非空且各由完整横坐标轨道组成，则无重复分解必须满足

$$
2d^2\le 2|I||J|=|I\pm J|\le |S|=(\ell-1)/2.
$$

所以 $d>\sqrt{\ell-1}/2$ 时，这个直接套法已经不可能。较小 $d$ 时该不等式只是必要条件。进一步，若 $|I|=du$、$|J|=dv$，则余项数恰为 $d(m-2duv)$。想用小域结果式取得改进，还要给出这样的索引、生成代价以及处理余项的代价。此限制不排除换基域、带重数求和或拆轨道。[Otsuki–Onuki–Takagi，Theorem 2 和 Remark 3](https://www.jstage.jst.go.jp/article/jsiaml/15/0/15_61/_pdf/-char/en#page=3) 在 Edwards 模型中用覆盖后除去多余因子，另述 Montgomery 模型的无穷远点处理。覆盖与修正都要计费。

## 直接按轨道取范数

[Banegas–Gilchrist–Le Dévéhat–Smith，§§4.7、5.1–5.3，Algorithms 5–6](https://opencryptology.org/2023/995.pdf#page=11) 在基域点上求正向横坐标。取 $M=\mathbb F_\ell^\times/\{\pm1\}$，其特定短加法链要求 $M=\langle2,3,\lambda\rangle$。一般轨道恒等式没有此限制。§4.7 讨论了乘法枚举与加法索引的差别。即使把范数做快，逐个生成 $m$ 个代表、每个在 $K$ 上工作，计价仍是 $\ell^{1+o(1)}$ 位。以 $m$ 个扩域对象为基准，不能直接对任意代表集合套上 $\sqrt m$。

[Lin 等，2024/584，Theorem 2](https://opencryptology.org/2024/584/versions/20260428T172000Z.pdf) 改进分块乘法数。[Chávez-Saab 等，Theorem 3.7、Proposition 3.9](https://eprint.iacr.org/2024/851.pdf) 研究多核开销和加速比。两者均未给出这里需要的顺序位成本界。

# 核多项式、迹与大扩域点像

## 求商只用少数幂和

[Vélu 1971，英译本式 (7)–(11) 及 Remarks 2–3](https://aghitza.github.io/publications/translation-velu.pdf)、[Kohel 博士论文 §2.4，式 (2.3)–(2.4)](https://www.i2m.univ-amu.fr/perso/david.kohel/pub/thesis.pdf#page=21) 和 [BMSS，Proposition 4.1 后的商公式](https://www.ams.org/mcom/2008-77-263/S0025-5718-08-02066-8/S0025-5718-08-02066-8.pdf#page=10) 给出以下换算。令 $E_0:y^2=x^3+Ax+B$，$\mathcal R$ 为 $H$ 的陪集代表。把正负都计入，令

$$
s_i=\sum_{Q\in\langle P\rangle\setminus\{O\}}x(Q)^i
=2\sum_{r\in\mathcal R}\operatorname{Tr}_{K/\mathbb F_p}\big(x([r]P)^i\big).
$$

则 $A'=A-5(3s_2+(\ell-1)A)$，$B'=B-7(5s_3+3As_1+2(\ell-1)B)$。此处幂和的轨道重写是本次推导。完整核多项式的输出量不能下推成只求商的时间下界。

## 按不可约因子逐个生成

- [Tsukazaki 2013，Propositions 3.4.1–3.4.3、§3.5](https://wrap.warwick.ac.uk/id/eprint/57568/1/WRAP_THESIS_Tsukazaki_2013.pdf#page=40) 给出等次分解、由一个因子及标量作用恢复其余因子的方法和判据。这也是 [AprèsSQI，§2.5、式 (4)、Remark 4](https://eprint.iacr.org/2023/1559.pdf#page=10) 所循的早期来源。后者区分了基域输入的范数与一般扩域点上的求值。
- [Eriksen–Panny–Sotáková–Veroni，§4.3，Algorithms 3–4，Lemma 16、Remark 17](https://opencryptology.org/2023/106.pdf#page=16) 从低次因子或非有理生成元横坐标恢复整条核多项式。以 $d$ 代入因子和输入扩域次数，原界为 $O(d^2+\ell d)+\widetilde O(\ell)$ 次基域运算。
- [Cai–Chen–Petit，Definition 9、Lemma 10、Heuristic 11、Lemmas 13、15 及 Remark 16](https://opencryptology.org/2024/1852/versions/20260428T172000Z.pdf#page=10) 用**同陪集**的互素标量做多项式 gcd，Definition 9 还要求二者模 $\ell$ 均为原根。Algorithm 3 的界为 $O(k^2)+\widetilde O(\ell^3/k^2+\ell)$，调用的 Algorithm 2 分析依赖 Heuristic 11。原设定侧重超奇异曲线。即使把标量作用移用并取 $k=d$，也不满足改进区间 $k^3>\ell^2$。

## 给旧算法配上更快的模复合

[Kedlaya–Umans，Corollary 7.2、Theorem 7.7、§8.4](https://users.cms.caltech.edu/~umans/papers/KU08-final.pdf#page=25) 支持近线性位成本的模复合、幂投影和期望最小多项式计算。故每个代表的最小多项式可按 $d^{1+o(1)}\ell^{o(1)}$ 位计。$m$ 个代表再做乘积树，共 $\ell^{1+o(1)}$ 位。这是对旧路线的加强估计。

[EPSV，Algorithm 5、Lemma 19、Remark 20](https://opencryptology.org/2023/106.pdf#page=17) 给定有理映射，输出像子群的定义多项式，原界为 $O(k^2)+\widetilde O(n)$ 次基域运算，$k$ 为输入子群多项式的次数。对已知次数 $n$ 的小域稠密映射和显式扩域点，可先模横坐标的最小多项式取余，再模复合回原幂基，含导数和纵坐标的期望位界为 $(n+d)^{1+o(1)}\ell^{o(1)}$。此为单点的换算，$n=\ell$ 时仍有线性项。

# 首次构造、已知映射与搬运

## 小域先求少量像，随后在大域求值

[Robert 2022/1068，Remark 1.1、Theorem 1.2](https://eprint.iacr.org/2022/1068.pdf) 已区分预计算与后续求值。从核方程构造的原文界是 $\widetilde O(\ell\log q+\log^2 q)$，从有理生成元出发是 $\widetilde O(\sqrt\ell\log q+\log^2 q)$。标记 $P$ 在 $K$ 上有理，必须给生成元版本代入 $q=p^d$。因 $d\le\sqrt\ell$，有 $\widetilde O(\sqrt\ell\,d+d^2)=\widetilde O(\sqrt\ell\,d)$。若代入 $q=p$，则须先构造核方程或另给小域插值数据。

[Robert 综述，2024-11-08 版](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/isogeny_survey.pdf#page=34) 的 §3.2.2、Proposition 3.3 按生成元和评价点的合成域计费。Theorem 5.19 明确要求已知互素辅助阶 $N>\ell$ 的 CRT 基及其像。Remark 5.20、Corollary 5.22 和 Proposition 6.4 说明如何转换和取对偶。Remark A.2 说明了嵌入的预计算假设。

**把准备费加回来。** 取若干 $s=O(\log\ell)$ 的不同小素数使乘积超过 $\ell$，避开 $2,p,\ell$。每份 $E_0[s]$ 所需次数至多 $|\mathrm{GL}_2(\mathbb F_s)|<s^4$。分别构造，和 $K$ 配合时每份至多 $d\,\mathrm{polylog}(\ell)$ 维。先在小域构造辅助点，和 $K$ 配合时可用张量积幂基。对互素阶非零点，各分量都避开核。映射定义在 $\mathbb F_p$ 上，算出的像落在辅助域中，直接读取 $K$ 幂基的常数项即可。算出**同一规范化**的带符号基像后，可在小域上做固定维转换。随后对 $K$ 中一点求值，算术部分按 $d\,\mathrm{polylog}(\ell)$ 次基域运算计，嵌入和模型变换仍须落实。用普通平方根 Vélu 取得这些像，合计 $d\sqrt\ell\cdot\ell^{o(1)}$ 位。[Corte-Real Santos–Piasecki–Wesolowski，Proposition 4.3、Lemmas 6.7、6.23、Theorem 6.25](https://opencryptology.org/2026/1142.pdf#page=16) 给出相关 CRT 与 level-4 模型工具。

## 哪些输入已含最难的一步

- **已知两个端点。** [Galbraith，2026-04-28 存档版，Theorem 1](https://opencryptology.org/2024/924/versions/20260428T172000Z.pdf#page=8) 给启发式 $\widetilde O(\sqrt\ell)$ 重构。§5 Problem B 与 §8 Theorem 4 只求某条下降及其求值，报 $\widetilde O(\sqrt q)$ 次基域运算。即便取 $q=p$，该上界的尺度也至少为 $\ell^2/2$。另见 [Galbraith–Gilchrist–Robert，Corollary 3.4、Theorem 4.3、Remark 4.4](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/climbing_volcanoes.pdf#page=24)，反向重构上升仍要下端曲线。
- **已知水平理想或水平核。** [Jao–Soukharev，Theorem 4.1](https://cacr.uwaterloo.ca/techreports/2010/cacr2010-08.pdf) 和 [Page–Robert，Theorem 5.3、§§6–7](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/group_action.pdf#page=17) 的水平条件在此失效。Robert 的 Example 6.14 也未覆盖这里的标量 Frobenius。
- **已有下降。** [Robert，Propositions 6.11、6.15 及 Appendix D](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/isogeny_survey.pdf#page=40) 可拆已有映射、沿互素映射搬运。[固定提交中的单线搬运](https://github.com/FanShuwi/radical-isogeny-sqrt/blob/832a4c399c9d466f846b293347f2e6a23d95c091/inert-gluing.md#constructing-both-reductions) 还要求已知一条带符号下降和核线坐标。核生成元确定了要取商的子群，辅助点的像仍须计算。


# 从带符号的映射到指定根

## 已知映射后仍有 $\ell$ 个候选

合法根保证纤维有一个有理点 $P'_\alpha$，这只用到其存在性。把对偶核平移到该点就得到整个纤维。这里 $\ker\widehat\phi\simeq\mu_\ell$，而 $\ell\mid p^d-1$，故 $\widehat\phi^{-1}(P)$ 中的 $\ell$ 个点全在 $K$ 上。知道正确横坐标时，可以在一对正负点中用 $\widehat\phi(B)=P$ 验符号。若只知道对偶等式，所有 $\ell$ 个分支都通过。

[Robert，Theorem 5.5、Remark 5.6、Example 5.7](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/geometric_tate_pairing.pdf#page=37) 把纤维写成 Tate 配对给出的根式挠子。Remark 5.6 还明确区分了正向标号 $\Psi$ 和依赖模型的逆向计算 $\Psi^{-1}$。若采用这个描述，须把所选平凡化同原 Tate 坐标里的 $\alpha=-\beta$ 对齐。

[固定提交的 represented-quotients，Finding the rational fiber](https://github.com/FanShuwi/radical-isogeny-sqrt/blob/832a4c399c9d466f846b293347f2e6a23d95c091/represented-quotients.md#finding-the-rational-fiber) 给出一条可比较的逆向路线。取一个提升 $B_0$ 和对偶核生成元 $U$，用共同标量恢复两个绝对标号，然后求

$$
\zeta=\frac{\alpha_{B_0+U}}{\alpha_{B_0}},\qquad
\zeta^i=\frac{\alpha}{\alpha_{B_0}},\qquad
P'_\alpha=B_0+[i]U.
$$

这份笔记对任意扩域另计标号反演所需的阶 $\ell$ 乘法群离散对数。其多项式时间按 $\log |K|=d\log p$ 衡量，未推出本题的指数。固定提交选根稿 Theorem 1 的直接选根迹算法则已把这些输出包含在单块上界内。

## 另外三类可能的捷径

- **由幂和重构。** [Miret–Moreno–Rio，Proposition 2](https://ddd.uab.cat/pub/pubmat/pubmat_a2007vEXTRA/pubmat_a2007vextrap147.pdf) 联系核和其平移上的横坐标幂和。关系式本身没有给出在输入幂基中批量计算不同轨道的成本。
- **由端点重构。** [BMSS，Theorem 2](https://www.ams.org/mcom/2008-77-263/S0025-5718-08-02066-8/S0025-5718-08-02066-8.pdf#page=2) 要求输入规范化的两端。已知 $\sigma$ 且 $p>2\ell-1$ 时为 $O(M(\ell))$，未知 $\sigma$ 且 $p>8\ell-5$ 时为 $O(M(\ell)\log\ell)$ 次域运算。这里 $M$ 表示多项式乘法成本。特征足够大，仍缺目标曲线。
- **模多项式。** [Sutherland，Algorithms 1–2、Theorems 4 和 6、§3.8](https://eprint.iacr.org/2013/181.pdf#page=10) 在 GRH 下以 $\ell^{3+o(1)}$ 位求专门化多项式，代入的是 $q=p=\ell^{O(1)}$。得到相邻 $j$ 的列表后还要匹配标记的核线。

## 原文覆盖的边界

Vélu 1971 核到 Ghitza 完整英译本，未取法文扫描件。Lin 等核到 2024/584，未用 2025 期刊版编号。[Lubicz–Robert 的 theta 模型稿](https://eprint.iacr.org/2024/517.pdf#page=74) 只查到书目注明在准备中，未取得该稿原文。[Castryck–Decru 2021/1133](https://opencryptology.org/2021/1133) 是另一篇。检索未命中不构成优先权证明。

# 小素数覆盖与两项待核条件

## 可独立证明的计数

取 $B=\lfloor d^{1/3}\rfloor$，$n=\pi(B)$ 表示不超过 $B$ 的素数个数。记 $T$ 为其中满足 $r\ne s$ 且 $r/s\bmod\ell\in H$ 的有序素数对数。将每个素数独立等概率染红或蓝。存在一种染色，至少 $T/4$ 对是红分子、蓝分母。

任取三个保留的比值相乘，允许重复。乘积模 $\ell$ 落在 $H$，分子分母互素且各至多 $B^3$。若两个乘积模 $\ell$ 相等，交叉乘积都至多 $B^6\le d^2<\ell$，故在有理数中已经相等。由唯一分解，固定乘积的有序三元组至多 $(3!)^2$ 个。因此

$$
(T/4)^3\le 36|H|=72d,\qquad T=O(B).
$$

各陪集占用数的平方和为 $n+T$。由 Cauchy–Schwarz 和素数定理，非空陪集数 $k$ 满足

$$
k\ge \frac{n^2}{n+T}=\Omega\!\left(\frac{B}{\log^2 B}\right)=d^{1/3-o(1)}.
$$

可按 $r^{2d}\bmod\ell$ 去重，每个非空陪集留一个素数。每轮独立均匀选一个非零缩放量，任一轨道经 $t$ 轮仍未覆盖的概率为 $(1-k/m)^t$。对 $m$ 个轨道用并合界，按键记录首次命中，收齐即停。期望轮数为 $O((m/k)\log m)$，无需假设同轮各轨道独立。重复命中直接从该轮求和中删去。所选标量满足 $\sum r^2\le kB^2\le d$。若每轮总计仅 $d\,\ell^{o(1)}$ 位，则此段期望总成本确为 $\ell^{1+o(1)}d^{-1/3}$。

## 待核一　每轮到底生成几份大域数据

按摘要，应在小辅助域 $L=\mathbb F_{p^h}$ 中先合并次数共 $O(d)$ 的有理修正，$h=\ell^{o(1)}$，再以近线性总成本代入。应逐项列出插值、分母可逆性、模复合次数、带符号辅助点像、基变换和一次性准备费。若每个素数各生成一份长 $d$ 的向量，仅首次命中就回到 $md=\Theta(\ell)$ 个基域元素。

还要检查 $g=\gcd(d,h)>1$。此时 $A=K\otimes_{\mathbb F_p}L$ 是 $g$ 个 $\mathbb F_{p^{\mathrm{lcm}(d,h)}}$ 的直积。正确的 $\operatorname{Tr}_{A/L}(z\otimes b)=b\operatorname{Tr}_{K/\mathbb F_p}(z)$ 固定辅助点，覆盖所有 $d$ 个共轭。只在一个合成域分量上取迹会漏项。

## 待核二　紧凑映射以后的全部成本

须给出从正向表示到原坐标绝对标号、指定点、Tate 参数的算法及位成本，或证明直接保留指定分支的等价路线。若调用长余因子的逐位倍点，普通实现可能花 $d^{2+o(1)}$ 位运算，已超出整个区间内的目标。若还用 $\sqrt\ell$ 次完整 $K$ 运算来选分支，就回到旧界。这是核查条件，未断言新证明使用了这些做法。**本轮只核文献与上述局部推导，未收到完整新证明和复现包。**
