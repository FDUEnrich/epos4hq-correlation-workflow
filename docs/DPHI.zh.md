# 文章图 1–9：从 EPOS4HQ 记录计算 Δφ

本目录只读数据，不需要登录服务器或安装 CERN ROOT。运行环境：Python ≥3.10，NumPy、uproot 和 Matplotlib。用本仓库根目录作为工作目录。原始模拟、历史分片、论文、图表与机器路径均不是本次代码发布的内容。

## 从哪里开始

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r dphi/requirements.txt
make dphi-test PYTHON=python
```

**已有历史产物，复算全文**：提供下面三个目录，名称可自定。使用原来的输入次序、文件组和两套百分位。不要用 r4 的缓存替代。

```bash
python -m dphi archive --dd /data/DDChain/server_snapshot \
  --schema9 /data/schema9_momentum --hq2 /data/hq2/download \
  --out artifacts/letter --plots
```

- `--dd`：含 `inputs/{PbPb,OO}/{input_inventory,shards}.tsv` 与 `output/{PbPb,OO}/{DDChain_final.root,COMPLETE.json}`。读取未归一的 `raw_shards`，核对原始合并表及 OS 母链分类闭合，不用母链分类筛选。
- `--schema9`：含 `run/{PbPb,OO}/` 的同一清单及分片表，`output/{PbPb,OO}/` 的 `ALL_RESULT_SHA256SUMS`、`D0DeltaPhi_eventPlaneOrientation_shard_NN.raw.root` 与 `D0DeltaPhi_eventPlaneOrientation_final.root`。读取物理方向名而非下标；每组都校验，合并后和最终文件的 raw 直方图比对。不能替换为形成位置版 schema-7。
- `--hq2`：含 `FREEZE.json`、`manifests/PbPb_NNNN.json`、`events/PbPb_NNNN.{gz,ok.json}`。重新排序缓存中有有效 ROOT 对应的事例。共享文件沿用 DDChain 分组；剩余文件延续原先的路径哈希分组。只有匹配到有效多重数的事件进入中心度图。

**有新模拟，直接读事件**：准备 UTF-8 的 TSV。每行一个 ROOT 文件，路径相对于清单，也可用绝对路径；不能用空格替代制表符。以下是格式示例，不是论文的文件列表。

```text
system	group	root	hq2
PbPb	0	pb/a.root	pb/a.hq2
PbPb	1	pb/b.root	pb/b.hq2
OO	0	oo/a.root	-
OO	1	oo/b.root	-
```

```bash
python -m dphi events inputs.tsv --out artifacts/new
python -m dphi replay artifacts/letter/counts.npz --out artifacts/replot --plots
```

- 两个系统各用同样数量的组，编号从 0 连续起算，至少两组。正式分析使用 64 组，预先按文件划分、尽量平衡事例数。同一文件只出现一次，清单顺序决定同多重数事件的先后。不要把每组先单独分中心度。
- ROOT 树名 `teposevent0`。读取 `np, id, ist, px, py, pz, ity, zus, ior` 和事例键 `bim, phi, phir, npt, ngl, kol, nev`。图 5 仅用 PbPb 的五段式 `.hq2`；缺失填 `-`，不影响其他 ROOT 计数。两个文件的事件数、顺序及七元键必须吻合，前三项绝对容差 1e-6，其余精确相等；不唯一或不匹配的文件不参与候选排名。截断文件报错。
- 新样本入口是串行两遍扫描。**要精确复现历史图 5 请用 archive**：历史两侧清单不完全重合；新清单仅为列出的 ROOT 寻找伴随文件。不能从成图或合并的归一化直方图恢复联合误差。
- 输出目录必须是新目录。`--plots` 按原文的 5.02 TeV 和显示范围生成矢量图，能量是稿件配置而不是从文件推断。新样本先不带此选项，检查统计和轴范围。数据不足时保留数值状态，不能用零误差或示例替代。只想重算统计或改图用 `replay`，无需模拟文件。


## 各图到底算什么

| 图 | 选样与比较 | 结果表 comparison |
|---|---|---|
| 1 | 几何示意，无数据。示意中的 Ψ₂ 不是本分析重建的角度 | 无 |
| 2、3 | 同事件末态 D⁰ 与反 D⁰ 的全部异号组合，20–50% 分 pT 或全 pT 分中心度 | `dd/PbPb/档/选择` |
| 4 | 20–50% PbPb：p、π、Λ、K、Λc、D 的粒子–反粒子对。先比较 in/out，再按味比较重子对/介子对 | `flavor/种类`、`species/重子/方向` |
| 5 | 级联前顺序候选 / 末态 ROOT OS−SS。全方向独立计数，包含跨扇区对 | `balance/档/global,in,out` |
| 6 | 无方向切选的 D 对密度 PbPb/OO；两系统各自的 in/out | `systems/档`、`dd/系统/档/all` |
| 7、8 | 弦形成前同事件全部 c 与反 c 组合，EPOS ID ±4、ist=21；含三档百分位和四档 pT | `cc/系统/档/选择` |
| 9 | 上述夸克和末态 D 各自的 in/out 放在相同刻度上，不逐粒子联接，不做双比值 | 复用 `cc` 和 `dd` |

- [中心度](../dphi/model.py)：按各系统保存事例中 `ist==0` 的**全部粒子数**降序稳定排名，截点取整下取。保留 0–10%、20–50%、60–100%。不是独立最小偏置标定，也不是相同绝对多重数。
- [动量与筛选](../dphi/pairs.py)：以生成器角 `phi+phir` 及其垂线为轴，各有两个对顶半张角 45° 的动量扇区，两粒子必须同时满足同一方向类别。均要求 |η|<4。pT 档为两者同落在 [0,1)、[1,2.5)、[2.5,5) GeV/c，或较大者 >5 且较小者 >2.5 GeV/c。全 pT 单独统计。ROOT 的 pT 最小值为 10⁻⁶；.hq2 采用严格大于。角差折叠到 [0,π]，沿用旧代码：DDChain 与小列表直接填充不计正好 π 的上溢，.hq2 和 schema-9 大列表计入末箱。
- 图 2、3、5 的 ROOT 侧、6、9 选 `|id|=140, ist=0/1`，不要求 prompt 或共同来源。图 4 中 D⁰ 和 Λc 还要求 `ity=60`、`zus` 距 −2 或 −1 小于 0.25；π、p、K 要求 ist=0，Λ 允许 0/1，均按旧记录判断无存储母粒子（前八行判 ior<0，其他行判 zus≈−2）。不能将其当成严格的直接产生证明。
- [顺序候选](../dphi/ordinal.py)：第 3 段逐相邻两条为一组，含 type=4 则跳过且不消耗第 1 段。其他组从第 1 段末尾逆序消耗两条，要求分别是相反符号的 ±4 和 ±140。它不是 v5 的来源认证，也不等同于共同远祖。
- [统计](../dphi/stats.py)：每个无序对只记一次。图 5 的净差为每事件 OS−DD−D̄D̄ **先汇总再面积归一**，不做正净面积事件筛选。每条密度为分箱计数除以总面积（总计数 × 箱宽）。先把 30 箱合为 10 箱（图 5 为 15 箱），再在每个删除单文件组的副样本内重新归一。跨系统独立删组；同一系统内两条曲线联合删组。仅传播有限模拟样本统计误差。


## 核验与输出

- `counts.npz`：原始 30 箱非负计数，存为有符号 64 位整数，防止 OS−SS 为负时发生无符号回绕。数组维度见 [model.py](../dphi/model.py)。不含原始粒子或事件。
- `results.csv`：每行一个角度箱。A、B 为分子和分母，`f_a, f_b` 为单位面积密度；`sd_*` 为 delete-group jackknife 标准误。`lower,upper` 为考虑分子分母协方差的 Fieller 比值区间，通常 q=1，图 5 固定使用原 64 组的 q≈1.008。若改变分组数，须重审图 5 的临界值。没有 2σ 筛点。分母为零、归一化不成立或区间无界时明确标记，能定义的中心值照常保存。图 5 上限为 2，空心三角表示越界。
- `cov_factors.npz`：与 comparison 同名。取矩阵 `F` 后 `F.T @ F` 为 A 密度、B 密度、比值顺序的联合协方差；同一分组方案的列可横向拼接。跨系统比较按先 PbPb、后 OO 堆叠，各自删一组。
- `run.json`：软件版本、输入标识、代码及输出校验和、异常箱。输入路径不重复写入表格；应自行留存原清单。文件身份与事件键校验不能证明全部生成种子唯一。

`make dphi-test` 会临时构造小型 ROOT 树、固定宽度 `.hq2` 文本及分片缓存，验证筛选、缓存校验、重复计算、误差和拒绝覆盖。测试样本不能用于物理解读。

本版另用私有数据核对过两条路径：8 对原始 ROOT / `.hq2` 文件中的 382 个事例，ROOT 计数与原分析宏逐箱相同，顺序候选与原解析器相同；64 组历史存档复算图 2–9，所核对数值与原表的最大绝对差小于 6×10⁻¹²。前者是抽样核对，后者不是重新扫描全部原始事件。
