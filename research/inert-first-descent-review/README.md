# 首次指定惰性下降 · 两阶段复核记录

2026 年 12 月 13 日的中间研究记录，由 Codex 分两阶段完成。两份报告保留各自复核时的结论。第一阶段的“待核”问题见第二阶段的逐项分析。

| 阶段 | 记录 | 范围 |
| --- | --- | --- |
| 1 | [文献基线](inert-descent-baseline-zh.md) · [PDF](inert-descent-baseline-zh.pdf) | 以 [832a4c399c9d](https://github.com/FanShuwi/radical-isogeny-sqrt/tree/832a4c399c9d466f846b293347f2e6a23d95c091) 为起点，区分求商、已知映射求值、核线搬运和完整指定输出，列出原文出处与待核条件。 |
| 2 | [独立证明复核](inert-descent-proof-review-zh.md) · [PDF](inert-descent-proof-review-zh.pdf) | 检查小域合并、相交域完整迹、首次构造紧凑映射、绝对标签和带符号输出的位成本。 |

## 固定材料与结论

[公开证明](https://github.com/FanShuwi/radical-isogeny-sqrt/blob/d2241237aa4766449b0e1b90017ce4b1c2b40827/inert-first-descent-report.md)和[原始复现包](https://github.com/FanShuwi/radical-isogeny-sqrt/blob/d2241237aa4766449b0e1b90017ce4b1c2b40827/repro/inert-first-descent.zip)均固定于 `d2241237aa4766449b0e1b90017ce4b1c2b40827`。第二阶段核对的是包内 `REPORT.md`，与公开证明的数学正文相同，题头的复现链接与状态说明有别。证明复核中列出的原文哈希对应包内版本。

ZIP SHA256 为 `0776f5b991ffa24748f05d31eb0acbcd53e8a540d681b27233814a87139ea186`。

按原报告 §2 的输入承诺和显式幂基位模型，第二阶段判定完整输出的期望位界 $\ell^{1+o(1)}d^{-1/3}$ 成立，含首次求商及同一指定根的带符号下一点、坐标变换和 Tate 参数。固定旧稿的单块上界为 $d\sqrt{\ell}\,\ell^{o(1)}$。当 $d\asymp\sqrt{\ell}$ 时，两者的位指数分别为 $5/6$ 和 $1$。比较限于上述上界，不主张最优性、优先权或实测加速。

## 实跑范围

- 原包内运行了 `python3 -B run_checks.py --integrity` 和 `python3 -I -S -B audit_vectors.py`。34 项校验通过，五份向量共 1,335 行，标准输出与预期逐字节一致。
- [独立交叉核验脚本](inert-vector-crosscheck.py)在 271 阶例中分别累加三个迹分量，核对短商及六个带符号像。在 307 阶例中使用已存二维电路、两个偏移与三组截面，核对两个绝对标签及全部 307 个分支。
- 未复跑依赖 python-flint 的快速、默认和逐核模式，未重建电路或重新生成向量。独立脚本沿用已存扭点，未重跑采样或碰撞搜索。原包未实现通用八维链和准线性多元多点求值内核。有限例只检查一致性。

在仓库根目录运行下列命令可复查两项独立对照。脚本只用 Python 标准库，先校验 ZIP 哈希，再只读载入三份 JSON。

```sh
python3 -I -S -B research/inert-first-descent-review/inert-vector-crosscheck.py repro/inert-first-descent.zip
```
