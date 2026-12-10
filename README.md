# Comfort Plate 住宅围护结构热扩散试验

用二维均匀矩形住宅板材的合成热环境，分析初期温度偏差和局部热源变化随时间的传播。项目只处理离线数值试验。采用四阶空间离散、四阶时间推进，边缘保持给定环境温度。每次计算同时核验解析解、积分热量、出界热流和测点误差。

## 运行
使用 Linux、C++17、Clang 14、CMake 3.25、CTest，无第三方库。
- 普通构建 `cmake -S . -B build -DCMAKE_CXX_COMPILER=clang++ -DCMAKE_BUILD_TYPE=Release`
- 编译 `cmake --build build -j 2`
- 测试 `ctest --test-dir build --output-on-failure`
- ASan 构建 `cmake -S . -B build-asan -DCMAKE_CXX_COMPILER=clang++ -DCMAKE_BUILD_TYPE=RelWithDebInfo -DENABLE_ASAN=ON`，然后编译并运行 CTest。
- `build/comfort_plate solve fixtures/demo.plate` 展示解析误差、物理热量和普通构建峰值 RSS。用 `study` 检查网格收敛，例如 `build/comfort_plate study fixtures/demo.plate 8 16 32`。

`solve` 可指定输出档案路径。相同结果可重试，不同既存结果拒绝覆盖。 `verify` 完整重新计算并比较归档场和累计热量，`inspect` 显示档案最终时点，`export` 输出完整节点 CSV。档案校验为 FNV-1a 字节校验，用于发现偶然损坏。

`compare` 对照相同物理区域、环境温度、输出时点和测点的两套计划。`series` 按相同时点给出测点温差和热量差，时间平均由输出样本估计。`temporal` 接收至少三个递减且稳定的时间步，比较固定网格上的时间误差与解析误差。

`nlcheck <非线性计划> <独立参考CSV> <网格1> <网格2> <网格3> ...` 在多个网格上运行同一非线性计划，把内部节点温度、测点温度、终点边缘通量和累计热量与 `tools/generate_nonlinear_reference.py` 生成的独立参考数据比较，并报告相邻网格的观测阶；全部达标时输出 `nl_check_pass=yes` 且退出码为 0。参考生成器只用 Python 标准库，采用与 C++ 不同的节点中心二阶守恒有限差分 + RK4，并以 N=64/128 两档 Richardson 外推生成 `fixtures/nonlinear_smooth.ref.csv`；可用 `python3 -I tools/generate_nonlinear_reference.py fixtures/nonlinear_smooth.plate fixtures/nonlinear_smooth.ref.csv --probe-lattice 128` 重新生成。

## 非线性扩散规律（PLATE 1 扩展，向后兼容）

`material D T_env` 仍是必需字段：无 `segment`/`curve` 记录时，求解与档案行为与原来完全一致（常值 D 的四阶格式与解析参考不变）。声明规律后，扩散系数按**物理温度** `T = T_env + u`（°C）逐节点、逐 RK 阶段取值，而不是按初始值代表全程：

- 分段常数规律，每行一个首尾相接的温度区间（左闭右开，末段含上端点），`segment <T_lo> <T_hi> <D>`：
  ```
  segment 16 24 0.08
  segment 24 31 0.18
  segment 31 44 0.34
  ```
  分段点即参数区间的分段点；加热/冷却跨越分段点时，每个 RK 阶段的面通量系数按当前有效温度所在区间办理，算子统计真实的节点分段穿越次数（报告 `segment_crossings=`）。
- 平滑指数规律 `curve <D0> <k> <T_ref> <T_lo> <T_hi>`，表示 `D(T)=D0·exp(k·(T−T_ref))`，只在 `[T_lo,T_hi]` 内有效；平滑工况用展开式 `div(D∇u)=D·Δu+D'(T)|∇u|²` 配合与常值格式相同的四阶节点模板求解。

所有规律要求 D 始终为正（分段 D∈[1e-8,10]）、区间有限且连续、恒温边界温度 `T_env` 落在有效区间内，否则计划校验直接拒绝。运行中任一 RK 阶段温度超出有效区间，立即抛出 `LawRangeError`，CLI 以 `error=...` 和退出码 2 显式报告（见 `fixtures/nonlinear_range_violation.plate` 的验收）。热量收支沿用同一套 RK 加权边界热流与面积积分记账：`accounting_residual` 为离散累计残差（约 1e-15），`physical_residual` 为物理热量收支残差，预算取 `accuracy·W·H`；不满足预算时报告 `nonlinear_balance_pass=no` 且退出码 3。规律退化为单一常值（单段或 `k=0`）时自动路由回原有 `Laplacian` 路径，与原计算逐位相合（有测试断言最终场与热量记录完全相等）。

非线性试验夹具：`fixtures/nonlinear_segmented.plate` 是 64×64 分段、20000 µs（20 ms）的代表性合成场，热源窗口跨越 24/31 °C 分段点，普通构建峰值 RSS 约 4 MiB（上限 64 MiB）；`fixtures/nonlinear_asan_cross.plate` 在 32×32 场上安排热源启动后越过 24.5 °C、停止前后越过 28.5 °C 并回落的过程，供 ASan 工况覆盖；`fixtures/nonlinear_smooth.plate` 配独立参考 CSV，用于核实内部温度、边缘通量和 16/32/64 网格收敛（观测阶约 4）。

## 计划约定
PLATE 1 格式是按行输入的文本。domain 给出宽、高（m），grid 给出偶数网格分段数；material 给出热扩散率和环境温度，time 给出总微秒数和允许的最大步长，accuracy 给出绝对温差预算。mode 给出两个正整数正弦模态和初始超温幅值，source 给出左闭右开的微秒时段、模态编号、源项幅值。多个源可以重叠，贡献相加。output 必须包含 0 和总时长，sensor 给出唯一名称和坐标。END 结束计划。
当空间网格变化时，计划的物理尺寸、热源窗口、测点位置和输出时点保持不变。每个时段的解以相同边缘温度为约束，解析参考依同一模态系数的连续热方程演化。热量以超温的面积积分（K·m²）表示，热流为对应的归一化出界量，不用于真实建筑热工认证。结论要求场、测点、边缘、积分以及热流都达到预算。报告单独列出离散累计残差与物理边界热流残差。

`check-acceptance.sh [普通构建目录] [ASan构建目录]` 依次核验：既有 demo 的求解/档案复验/网格收敛与 64×64 RSS（上限 65536 KiB）、非线性 64×64 分段 20 ms 场的热量收支/分段穿越/RSS（严格低于 65536 KiB，实测约 4000 KiB）、平滑非线性工况对独立参考数据的 `nlcheck` 收敛、越界规律的显式报错，以及 ASan 构建下 demo 边缘测点工况与热源启停跨越分段点的非线性工况，并在末尾运行 ASan 的全部 CTest；全部通过时输出 `all_acceptance_checks_pass=yes`。普通构建的非线性 64×64 场峰值 RSS 远低于 64 MiB；独立 ASan 构建同时运行 CTest 和代表性边缘测点/分段穿越工况，无 AddressSanitizer 报告。
