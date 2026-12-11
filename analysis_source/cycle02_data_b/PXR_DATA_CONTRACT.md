# PXR 数据整理合同

锁定于 2026-11-20，在任何本项目 PXR 模型运行、排序或效果比较之前。此步骤仅整理现有公开实测数据。

## 结构和 parent

候选只读官方 `pxr-challenge_TEST_BLINDED.csv`。原始文件未见候选到历史 seed 的 parent ID，不把结构最近邻当作原始药化历程。

已检查首发 2026-03-31 快照 `c320ab14df0ed66a485b01839e9db8874f81509b` 与现行快照 `063e723841063c2dfa86231f58fb59a6a738d113`。两者按官方 seed 条件（primary pEC50≥6 且 primary−counter pEC50≥1.5）均得到 46 个结构，不能准确还原文字描述的 63 个历史 seed。此次采用现行表的 46 个可重建 seed；仅训练期 counter 数据用于重建 seed，不能作为测试终点或模型特征。

按公开 SMILES 直接构建 RDKit Morgan radius=2, 2048-bit, useChirality=False 位指纹。未做去盐、互变异构归一化。官方只指明 ECFP4，没有公开位数等全部细节，此实现为明示重建选择。

保留每一条 Tanimoto>0.4 的 candidate–seed 边。每候选取最高相似度 seed 作为推定 parent；并列按 parent ID 字典序，另存所有最高相似度 ID。没有>0.4 边时 parent_id / parent_smiles 置空，最近邻信息只在 audit 表保留。映射只使用 blinded 候选结构和训练期表，不读取测试标签。任何后续使用此分组都必须称为“推定 parent”，不能声称原始 63 个先导分组或 63 个独立实验项目。

## 诊断性实测终点

主端点为 primary reporter assay 的高效价激活：pEC50≥6（EC50≤1 µM）。这是药理风险诊断标签，不代表有利药效、临床损伤、原生 PXR 转录诱导或测试集中已证实的 PXR 特异性；pEC50 是效价而非最大效应。

采用官方 pEC50 区间上下限，不重新拟合或更改区间。公开字段名为 ci.lower / ci.upper；本整理不将其视为每条均精确对称的正态 95% 区间。实际测试范围取每候选原始 DRC 全部正浓度点的 -log10(M) 范围。

保守可判定规则：pEC50 及其整个公开区间均在实际测试浓度范围内，区间次序合法且包含点估计；满足后，区间下限≥6 为 hit=true，区间上限<6 为 hit=false。区间跨越 6、任一点/界限超出测试范围、缺失或异常都为 unknown（CSV 空值）。这刻意不把未经充分界定的外推低值当作 false；可判定子集不是全池的无偏抽样。未额外设置 Emax 界限，保留 Emax 原值供审计；标签只回答上述效价问题。

训练与测试用同一规则。测试 phase 保留，任何未来实验应预先锁定只用训练数据/phase 1 的范围。这里没有运行模型，也没有按标签调整 parent、阈值或规则。结构文件与标签分目录，原始公开标签已被数据整理者读取，不能将本项目本轮研究称为前瞻盲测。

## 许可和时间边界

数据卡当前明确 CC BY 4.0；保留 OpenADMET/Octant 来源和所有更正。HF 首发版本、phase 标签公开时间分别可追踪；没有逐分子湿测日期。公开发生于冻结模型之后不等于化学结构从未进入模型预训练。精确训练结构排除还需要模型原始训练清单。

来源：
- https://huggingface.co/datasets/openadmet/pxr-challenge-train-test
- https://openadmet.ghost.io/announcing-the-next-openadmet-blind-challenge-predicting-pxr-induction/
