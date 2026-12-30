# moonbit-pysal 项目申报书

## 基本信息
- 项目名称：moonbit-pysal：PySAL 空间统计与计量引擎的纯 MoonBit 移植（`Hibiki2025/pysal`）
- 参赛者：Hibiki2025
- 联系方式：https://github.com/Hibiki2025
- GitHub 仓库链接：https://github.com/Hibiki2025/moonbit-pysal（29 个有效 commits）
- Mooncakes.io 发布地址：https://mooncakes.io/docs/Hibiki2025/pysal（已发布 `Hibiki2025/pysal@0.2.3`，实测 `moon add Hibiki2025/pysal@0.2.3` 可直接安装运行）
- 项目方向：MoonBit 科学计算基础库 / 空间统计与 GIS 基础设施
- 是否为移植项目：是（洁净室移植自 PySAL）

## 项目简介
`moonbit-pysal` 将 PySAL（`libpysal`/`esda`/`spreg`/`pointpats`/`mgwr`）核心能力洁净室移植为纯 MoonBit 库，面向浏览器 Wasm-GC 前端、CLI 数据流水线与下游 MoonBit 开发者，提供稀疏空间权重、ESDA、二维点格局、空间计量回归、严格编码解析与离线 SVG/HTML 渲染，支持 `js`/`wasm-gc`/`native` 三后端零外部运行时依赖。

## 通用性说明
- 抽象出跨领域通用原语：稀疏 CSR 邻接图（`B/R/V/S`）、LU/QR/Francis 特征值、Brent 与黄金分割优化、UTF-8/UTF-16 严格解码及 `m/km/ft` 单位归一化，可复用于城市规划、流行病学、商业选址与环境监测等下游库与 Wasm-GC 应用；
- 生态查重：截至 2026-12-29 检索 `mooncakes.io` 全量 5,021 个包与 GitHub（`language:MoonBit`），空间统计与空间计量方向有 0 个对应包。相邻包 `Quietcatalpa/regdiag@0.4.1` 仅含非空间 OLS/WLS/2SLS 诊断，`LING71671/moon_strtree@0.3.0` 与 `tc-adventureking/rbush@0.2.0` 仅含 R-tree 索引，均无空间权重、Moran/LISA 或 SAR/SEM/GWR，功能互补无重叠。

## 预期使用场景
1. **浏览器离线热点分析**：规划师或流调人员打开零 CDN 离线工作台 `examples/web_demo/index.html`，导入本地 GeoJSON/CSV，调用 `parse_spatial_bytes`、`queen_contiguity`、`moran_local`、`getis_ord_local`、`render_spatial_svg` 与 `export_enriched_geojson` 实时生成 Moran 散点图、LISA 聚类图及富集 GeoJSON。
2. **CLI 批处理与 CI 回归门禁**：团队通过 16 子命令 CLI `tools/pysal.cjs`（`--stdin`、`--out --exclusive`、16 MiB 上限、UTF-16 BOM）执行 `diff`（校验 `m`/`km`/`ft` 三单位零漂移）、`sar`/`sdm`/`gwr`、`weights --export-gal/--export-gwt` 与 `audit --with-gwr` 门禁（退出码 `0/2/3`）。
3. **上游基础库嵌入下游应用**：其他 MoonBit 服务引入 `Hibiki2025/pysal`（见 `examples/public_consumer/`），调用 `SpatialWeights`、`.gal` 读写、`moran_bivariate`、`sar_ml`、`sem_ml`、`sdm_ml`、`gwr_select_bandwidth` 与 `audit_esda`/`audit_spreg`/`audit_gwr` 毫秒级测算空间溢出。

## 核心功能范围
- 空间权重：CSR `SpatialWeights`（多边形/网格 Queen/Rook、KNN、距离带与 $d^{-\alpha}$、自适应核、高阶邻接与集合并/交、`B/R/V/S` 变换及 `.gal`/`.gwt` 编解码）；
- ESDA：`moran_global`（正态/随机化方差 + 置换）、双变量 `moran_bivariate`、`moran_local`（LISA 与 $\frac{1}{n}\sum I_i=I$）、`geary_global`、`getis_ord_general_g`/`getis_ord_local` 与 `join_counts`；
- 点格局与计量：`ripley_k_l`（Border/Isotropic）、`g_function`、`clark_evans`、`kde_2d`；`ols_fit`、`ols_spatial_diagnostics`（`LM/RLM/SARMA`）、解析得分精化至 $10^{-16}$ 的极大似然 `sar_ml` / `sem_ml` / `sdm_ml`（含 LeSage-Pace 溢出）与 `gwr_select_bandwidth`（AICc）；
- I/O 与审计：`decode_strict_text_bytes`、`parse_spatial_csv`/`parse_geojson`（`m|km|ft` 与未知语义指令 fail-closed）、`export_enriched_geojson`、`audit_esda`/`audit_spreg`/`audit_gwr`（12 项 P0-5 负控）及 `render_spatial_svg`/`render_spatial_html`；
- 验证交付：7 份样例（`examples/`）、离线浏览器演示（`examples/web_demo/index.html`）、4 个 `cmd/` 程序、16 子命令 CLI（50 项契约与浏览器沙箱测试）、`moonc >= 1.0.0-rc3` 三后端 debug + `--release` 全量 `--deny-warn` 测试（88×6=528 项，含 8 项 `README.mbt.md`）、11/11 ZIP 合规门禁、67 项 NumPy/SciPy 对拍（`verification/verify_oracle.py`）与 23 项上游 PySAL 实测对拍（`verification/verify_pysal.py`，Ubuntu CI `Run 52773368039` 全绿，详见 `VALIDATION.md` 与 `SOURCES.md`）；
- 规范外非目标：`v0.2.3` 不含 Shapefile/GeoPackage、PROJ/GDAL 投影转换、贝叶斯 MCMC、多尺度 MGWR 与瓦片服务。

## 移植或参考说明
- 原项目名称：PySAL（`libpysal` / `esda` / `spreg` / `pointpats` / `mgwr`）
- 原项目链接：https://github.com/pysal/pysal
- 原项目许可证：BSD-3-Clause
- 本项目许可证：Apache-2.0（逐字节 OSI 原文，`NOTICE` 完整保留上游 PySAL 逐字 BSD-3-Clause 条款与非背书声明，`SOURCES.md` 逐文件登记 `examples/` 与公开域算法来源）

与原项目相比的简化和重新设计：
- 采用 MoonBit 1.0 `moon.mod`/`moon.pkg`、强类型 `Result[T, PysalError]` 与抽象 `SpatialWeights`，替代 Python 动态结构；
- 剥离 NumPy/SciPy/GEOS/GDAL 依赖，在 `linalg.mbt` 纯 MoonBit 实现 QR/LU/Francis 特征值与 Brent/黄金分割优化；
- 编码与单位校验前移至纯 MoonBit 解析层，对非法输入与未知指令 fail-closed 报错；
- 以库 API、JSON CLI（`tools/pysal.cjs`）和离线 SVG/HTML 交付，参考脚本（`verification/verify_oracle.py`、`verification/verify_pysal.py`）离线隔离不入发布包。
