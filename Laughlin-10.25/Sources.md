# 原稿阅读索引与采用范围

本稿在 10.24 的解析论文和随附数学交班上修订。下表记录早期材料如何进入论证。下表的相对路径以 10.23 为根。原稿间有重复推导时，按本文实际使用的版本区分用途。

| 材料 | 本文使用或区分的结果 |
|---|---|
| START_HERE.md、relative/Manuscripts.md、relative/signatures.log、proof/FixedResult.lean | 固定粒子数模型与 joint、single、bg 三项输入。没有将任意入射坐标映射视为物理等距同构。 |
| proof/RelativeLift.lean、proof/RelativeBack.lean、proof/RelativeInsert.lean、proof/Close.lean | 提供相对投影和测试场余量的旧接口。本稿 §03、§15、§24 在切向核上直接取受限逆。 |
| references/notes/Laughlin-Relative-Projection.pdf | §24 的相对投影对照、§11 的极值词、§12 的等距补全。§14 采用 10.23 的单组权重，替代旧稿的两组独立上界。 |
| references/Trace.tex、references/Angle.tex、Flux.md、Torus.md | 三点空间、切向导数、边界相位、插入坐标、两矩及半填充维数旁证。本文采用压缩迹并保留一次模。 |
| references/Jets.tex、Joint.tex、Lift.tex | §16 至 §21 的单收缩、导数行、局部平方、四体项、尾项与单场。旧的场和收缩约定保留。单场和双场的矩阵全部重选。 |
| references/Cluster.tex、references/Square.tex、references/Channels.tex | 局部消失阶、带符号角模、配对矩阵和早期的多对混合问题。本文不调用 Channels 中未闭合的高体猜想。 |
| Bridge.md、Kernel.md、Orbit.md、Layer.md、Channel.md、Rows.md | 壳层计数、局部核、词的重数、真空分层、补全、中心导数与高阶行。§12 选用单粒子收缩的直接等距补全。 |
| references/Laughlin-10.7.zip 及其逐层旧包 | Double、Window、Sharp、Radius、Five、Six 的谱窗和小粒子数对照。其中 Sharp 的最小秩修正用于 §22。 |
| references/notes/Laughlin-More.pdf | §23 的平面与圆柱条件转移，§25 的几何与统计边界。 |
| references/notes/Laughlin-Triple.pdf | §25 的双标签问题、六粒子角度和低阶反例。10.24 的三对条件递推留在该版。六粒子数值和 192 列归约保留为原稿报告，未在本包复算。 |
| 10.24 数学交班 | §05 至 §09 的 Abel 正则化和物理坐标高斯积分、§15 的插入余量与角模整体缩放。 |

## 复核时特别注意

1. §05 的 G 遍历全部满足条件的三点数据，不能预先要求已有原像。
2. §08 的像差估计先把周期化换至外标签。§09 中的 5/4 已含 3/2。
3. §13 的有符号局部权只在中心积分之后才具有所需的非负性。§15 的联合误差中零阶矩只扣一次。
4. §18 的四体项要交换两侧湮灭指标，§19 对整条序列先作差后截断。
5. §22 对严格低于阈值的本征值计数。§24 给出受限逆的移位判据。§28 的新值基于另一张联合表，不能与 §15 的测试场余量合并。

## 本稿新增内容

§03 的受限逆、§15 的两种极值顺序、§19–21 的新局部平方与复二维球、§24 的等价判据及 §28 的第二组联合矩阵是本轮的主要增量。§22 的谱窗参数随之重算。正文 §01–27 连同第一张双场表即足以推出 1/50。只采用第二张表时，须按 §28 替换 (J) 的两个系数并重作式 (35)。
