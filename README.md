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

## 计划约定
PLATE 1 格式是按行输入的文本。domain 给出宽、高（m），grid 给出偶数网格分段数；material 给出热扩散率和环境温度，time 给出总微秒数和允许的最大步长，accuracy 给出绝对温差预算。mode 给出两个正整数正弦模态和初始超温幅值，source 给出左闭右开的微秒时段、模态编号、源项幅值。多个源可以重叠，贡献相加。output 必须包含 0 和总时长，sensor 给出唯一名称和坐标。END 结束计划。
当空间网格变化时，计划的物理尺寸、热源窗口、测点位置和输出时点保持不变。每个时段的解以相同边缘温度为约束，解析参考依同一模态系数的连续热方程演化。热量以超温的面积积分（K·m²）表示，热流为对应的归一化出界量，不用于真实建筑热工认证。结论要求场、测点、边缘、积分以及热流都达到预算。报告单独列出离散累计残差与物理边界热流残差。

普通构建的 64×64 网格完整求解验收峰值 RSS 上限 65536 KiB；独立 ASan 构建同时运行 CTest 和代表性边缘测点工况。
