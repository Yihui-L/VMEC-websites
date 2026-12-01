window.VMEC_SEARCH_INDEX = [
 {
  "title": "外场、收敛与派生量",
  "url": "changes.html",
  "text": "外场、收敛与派生量 自由边界求解依赖线圈外场和真空更新。以下条目说明维护版如何读取外场、验收候选平衡，以及计算端点和电流谱。 预条件与种子重启 GMRES 启动条件、试步验收与 WOUT 重启。 CPU 并行与运行 MPI 与 OpenMP、资源配置和运行计时。 附加输入参数 五个可选控制项的取值和默认行为。 本页目录 MGRID 缓存与 MPI 读入 自由边界真空场更新间隔 FTOL 与平衡输出 磁通和旋转变换的径向端点 currvmns 径向差分索引"
 },
 {
  "title": "外场、收敛与派生量 · MGRID 缓存与 MPI 读入",
  "url": "changes.html#title-mgrid",
  "text": "MGRID 缓存与 MPI 读入 缓存文件身份。 缓存同时核对 MGRID 实际读取路径、 EXTCUR 、 NFP 、环向采样点数 NV 及诊断配置。Linux 构建比较文件的设备、inode、大小及纳秒级修改时间和状态变更时间，识别同路径覆盖或替换。读取前后身份均可确认且一致时才登记缓存。身份无法确认时重新读取。命中时恢复线圈数量、网格模式与诊断计数。 MPI 缓存和共享外场。 求解通信器内所有秩均命中时才复用缓存，MPI 缓存也核对参与组与秩顺序。同组的新通信器可复用缓存。二进制和 NetCDF 读入按阶段同步错误，共享内存区由组内首秩初始化。广播前为线圈元数据分配空间。 私有数组和共享窗口。 无通信器的读取使用私有数组，MPI 读取使用共享窗口，两者可以在同一进程切换。共享窗口按其分配组集体释放。如果新 MPI 组未覆盖原窗口的成员，读取返回状态 9，可先由原组集体释放后再切换。 输入校验。 读入时检查网格维度、场周期、环向采样相容性和线圈场数组。NetCDF 数值读入检查非有限值和缺失值标记。只有完整读入并通过检查的数据才能复用。 输入错误返回。 缺失、损坏或与输入不相容的 MGRID 会使自由边界求解以状态 9 结束。本次求解不会生成 WOUT。MPI 各秩共同返回错误，连续算例之间也应用同一规则。 运行时网格覆盖。 NESTOR 检查实际插值点的 LCFS 位置。越出 MGRID 的 R/Z 范围时以状态 20 结束，避免用网格边缘场替代越界点的场并输出平衡。NCSX 裁切网格在单秩和双 MPI 秩均复现了该错误返回。"
 },
 {
  "title": "外场、收敛与派生量 · 自由边界真空场更新间隔",
  "url": "changes.html#title-vacuum-update",
  "text": "自由边界真空场更新间隔 原版行为。 自由边界求解中的 NVACSKIP 控制两次完整真空场更新之间的迭代间隔。原版串行和并行 funct3d 各有一个只在首次使用时初始化的 nvskip0 。同一进程读入新算例后，自适应更新间隔仍可能被上个算例的下限限制。 修法。 串行和并行路径共用同一个 nvskip0 ，每次读入新算例时根据当前输入重置。 NVACSKIP 非正时仍先按原有规则取 NFP ，下限至少为 1。同一算例续算或切换径向网格时沿用该下限，自适应更新逻辑继续生效。"
 },
 {
  "title": "外场、收敛与派生量 · FTOL 与平衡输出",
  "url": "changes.html#title-convergence",
  "text": "FTOL 与平衡输出 容差优先级。 全部为零的 FTOL_ARRAY 表示按 FTOL 生成容差。 FTOL 须为有限正数，单阶段直接使用它，多阶段从 1e-8 按几何序列过渡到它。显式 FTOL_ARRAY 的每个有效阶段须有有限正容差。 NS_ARRAY 的有效阶段须连续、非递减且 NS>=3 ，允许同一分辨率重复求解。省略 NS_ARRAY 时沿用 NSIN 入口。WOUT 的 ftolv 记录实际采用的阶段容差。 平衡输出资格。 标准 WOUT 及相应的平衡输出要求原生求解成功，当前阶段的 fsqr 、 fsqz 、 fsql 有限、非负且均满足 ftolv 。自由边界在当前候选几何上强制刷新完整真空场和力归一化，再按同一原生判据复验。 原子发布和旧结果归档。 正式输出先写入同目录临时文件，成功关闭后通过重命名发布。先发布相应诊断，最后发布标准 NetCDF WOUT。发布中途失败时清理本轮已发布文件。开始新求解前将已有同名结果移到 wout_<算例>.previous.<随机串>.nc 等归档路径，避免将旧结果误读为本次结果。 常用失败状态。 命令行返回非零状态。 2 表示未达收敛要求， 5 表示输入或运行配置不合法， 9 表示 MGRID 读入失败， 20 表示真空场覆盖或求解失败， 21 表示输出归档、写入或发布失败。失败时不签发本轮平衡。 串行 m=1 力缩放。 原版 scale_m1 将含额外存储点的 NS+1 长度系数整列赋给长度为 NS 的缩放数组，在开启数组检查时会触发维度错误。现在仅使用有效径向点 1:NS ，与 MPI 路径的作用范围及原缩放公式一致。"
 },
 {
  "title": "外场、收敛与派生量 · 磁通和旋转变换的径向端点",
  "url": "changes.html#title-flux-endpoints",
  "text": "磁通和旋转变换的径向端点 原版行为。 并行例程先把径向索引裁剪到内部网格 2:ns-1 ，随后用裁剪后的索引判断是否应更新旋转变换 iotaf 的磁轴和边界值，以及极向磁通径向导数 chipf 的边界值。这些分支无法进入。 chipf 的轴值另有分支，但首进程的径向分区过短时会退化为直接使用单个半网格值。 修法。 改用 tlglob == 1 与 trglob == ns 判断磁轴和最外闭合磁面（LCFS）的所属进程。各端点按串行定义，以最近和次近两个半网格值分别乘以 3/2 与 -1/2 作线性外推。 LRFP 分支对 1/iota 外推后再取倒数。 对 wout 的影响。 原版标准 wout 在写出前已通过串行后处理重建 iotaf 和 chipf ，其端点已按串行公式计算。这项修复使并行阶段直接读取全网格端点时也获得同样定义的值。"
 },
 {
  "title": "外场、收敛与派生量 · currvmns 径向差分索引",
  "url": "changes.html#title-current-spectrum",
  "text": "currvmns 径向差分索引 触发条件。 LASYM 启用时，后处理为 Nyquist 谱中的奇数极向模 m 计算 currvmns ，即雅可比加权环向电流的正弦谱。构造全网格上的径向导数时，左右两个半网格的协变极向磁场系数 B_u 应分别使用本点的径向因子 shalf 归一化。 修法。 原版两项都除以右侧的 shalf(js+1) 。左侧项 bu0 改为 bsubumns_(:,js)/shalf(js) ，右侧项 bu1 仍使用 shalf(js+1) 。 影响范围。 修正奇数 m 的内部电流谱及由这些值外推的相关端点。该差分在输出电流的后处理中执行。"
 },
 {
  "title": "预条件与种子重启",
  "url": "solver.html",
  "text": "预条件与种子重启 常规路径使用 VMEC 的预条件迭代。维护版提供可选的 GMRES 切换，并支持从已收敛 WOUT 提取几何和 λ 作为下一次计算的种子。 本页目录 可选 GMRES 求解路径 WOUT 种子重启"
 },
 {
  "title": "预条件与种子重启 · 可选 GMRES 求解路径",
  "url": "solver.html#title-solver-options",
  "text": "可选 GMRES 求解路径 输入参数。 &INDATA 的原有 PRECON_TYPE 默认为 NONE ，使用原一维预条件松弛。原有 GMRES 使用二维块预条件，沿用 PREC2D_THRESHOLD 。新增 GMRES1D 由 &ADDITIONAL_LYH 的 L_GMRES1D 和 GMRES1D_THRESHOLD 独立启用，与原有二维预条件互斥。两种路径均在最终径向网格且三项原生残差之和小于对应阈值时尝试切换。自由边界还要求真空已启用。 GMRESR 和 TFQMR 仅支持 PARVMEC=F 的单秩真串行布局。旧的 PRECON_TYPE=GMRES1D 会提示迁移并报输入错误。 独立试步评价。 GMRES 用独立的试步评价量判断残差下降，自由边界的评价量包含 LCFS 的 R/Z 力贡献一次。自由边界重新计算基点力，基点与试探点采用相同的力评价规则。拒绝试步时恢复基点状态并转回原预条件松弛，收敛仍按原三项残差和 FTOL 判定。"
 },
 {
  "title": "预条件与种子重启 · WOUT 种子重启",
  "url": "solver.html#title-wout-restart",
  "text": "WOUT 种子重启 几何初值与新输入。 使用 reset= 读取已有 WOUT 的 R/Z/λ 作为初值。NetCDF 只读取种子几何、λ 和相容性校验所需字段。旧文本由独立种子读取路径兼容。自由边界开关、MGRID、线圈和剖面来自新输入。种子须与目标的 NS 、 MPOL 、 NTOR 、 NFP 相符，并包含完整、无重复的有限谱系数。由 MPI 秩 0 读取和重构，再向各秩分发。 λ 的径向重构。 从磁轴向外按原网格顺序反解 WOUT 的半网格 λ 插值。偶极向模使用普通径向递推，奇极向模带上近轴径向权重。先恢复全网格 λ，再按 phipf/lamscale 转回内部变量，使重构独立于 MPI 径向分区。"
 },
 {
  "title": "CPU 并行与运行",
  "url": "parallel.html",
  "text": "CPU 并行与运行 角向 Fourier 变换、真空积分和跨秩归约是主要的并行环节。启动方式、线程绑定和问题规模共同影响端到端耗时。 本页目录 Fourier 变换的 OpenMP 并行 NESTOR 真空积分与线性求解 MPI 标量归约 CPU 资源分配与启动 运行计时"
 },
 {
  "title": "CPU 并行与运行 · Fourier 变换的 OpenMP 并行",
  "url": "parallel.html#title-fourier-openmp",
  "text": "Fourier 变换的 OpenMP 并行 径向面并行。 四个并行布局的正、逆 Fourier 变换按径向面静态分配线程。各线程处理独立径向切片，并使用私有循环变量和临时标量。 单线程执行。 每秩只有一个工作线程、局部只有一个径向面或关闭 CPU 加速时，转入同一源码单独编译的单线程内核。该内核使用普通 Fortran 循环，编译时关闭 OpenMP。两条路径沿用相同的变换公式和调用次序，每个径向面上的运算顺序一致。"
 },
 {
  "title": "CPU 并行与运行 · NESTOR 真空积分与线性求解",
  "url": "parallel.html#title-nestor",
  "text": "NESTOR 真空积分与线性求解 并行积分与工作区复用。 Green 核按最多 64 个源点分块，各线程独立计算输出列。每线程复用临时数组，按原源点顺序累加。单线程使用单列缓冲直接累加。 核函数验证。 合成输入在 1 和 4 线程下与原内核逐项一致。固定合成数据在 -O2 和 4 核亲和性下，3 组交错测量的中位数从 0.534 s 降至 0.167 s，约 3.20 倍。 OpenBLAS 兼容。 GNU/OpenBLAS 构建识别到 OpenBLAS 0.3.20 的 Cooperlake 内核时，NESTOR 和原生二维预条件的 LU 分解使用 DGETF2 ，求解按单个右端调用 DGETRS 。其他后端沿用常规 LAPACK 调用。 真空线性求解错误。 检查 LU 分解与回代状态，以及矩阵和求解结果是否有限。分解失败的秩跳过回代，真空参与秩同步状态，再向所有运行秩传播，失败返回 20。双秩作业中向一个秩注入分解错误，两个秩均以状态 20 结束。 直接读取 LU 缓存。 完整真空更新时分配矩阵构造工作区。随后 DGETRS 直接读取已分解的 LU 因子，省去每次求解的整矩阵复制和增量更新时的矩阵分配。Green 积分、Fourier 变换和回代的浮点运算次序保持一致。单核 OpenBLAS 合成测试中，矩阵阶数为 169、338、676 时，每次复制加回代的配对中位时间分别减少约 5.8、32、250 µs。这个测试只衡量局部线性求解。双秩 NCSX 对照中，去除复制前后的 WOUT 和 JXBOUT 逐变量一致，真空压力与边界磁场诊断表相同。"
 },
 {
  "title": "CPU 并行与运行 · MPI 标量归约",
  "url": "parallel.html#title-mpi-reduction",
  "text": "MPI 标量归约 MPI 通信。 能量、归一化量和 R/Z/lambda 力残差以局部求和及打包 Allreduce 计算，替代仅用于求和的全径向收集。保留所用径向范围、边界残差及完整 vp 剖面。MPI 求和顺序变化可能产生浮点舍入差异。 回归验证。 能量、归一化量和力残差通过 1、2、4 秩的合成归约测试。 MPI 通信器生命周期。 在重复运行及 VSEQ 中，替换前释放旧的运行和真空通信器。参与秩数变化时调整真空分区和计时数组容量。求解完成或清理时回收本次运行资源。"
 },
 {
  "title": "CPU 并行与运行 · CPU 资源分配与启动",
  "url": "parallel.html#title-cpu-launch",
  "text": "CPU 资源分配与启动 CPU 控制项为 L_CPU_ACCEL 、 CPU_THREADS 和 MPI_RANKS 。三项均放在 &ADDITIONAL_LYH ，线程数与秩数都要求为非负整数。"
 },
 {
  "title": "CPU 并行与运行 · 两种启动入口的线程设置",
  "url": "parallel.html#cpu-launch",
  "text": "两种启动入口的线程设置 自动启动器。 run_vmec.py 根据输入参数、可用 CPU 与 OMP_THREAD_LIMIT 分配资源，再设置子进程的 OMP_NUM_THREADS 。调用者原先导出的 OMP_NUM_THREADS 由启动器计算值覆盖。 L_CPU_ACCEL=F 且 MPI_RANKS=0 时默认启动一秩一线程。明确设置正整数 MPI_RANKS 或直接使用外部 MPI 启动仍可运行原生 MPI 布局，此时每秩使用一个线程。 直接 MPI 启动。 设定正整数 CPU_THREADS 时优先使用该值。取 0 时读取环境变量 OMP_NUM_THREADS 的首个整数。两项均未指定时，Linux 原生入口识别本节点各秩互不重叠的 CPU 亲和掩码，直接使用各秩的可见 CPU 数。亲和掩码重叠或无法可靠识别时，按本节点秩数保守分配。结果受本秩亲和性、可得的节点 CPU 配额、 OMP_THREAD_LIMIT 和 MPI 线程级别限制。 旧输入项。 &INDATA 中的同名 OMP_NUM_THREADS 仍能读入。当前加速路径的线程数由 CPU_THREADS 、环境变量及运行资源决定。"
 },
 {
  "title": "CPU 并行与运行 · 环境变量与资源限制",
  "url": "parallel.html#cpu-launch",
  "text": "环境变量与资源限制 变量 作用 HWLOC_COMPONENTS CPU 启动器在未设置时默认 -gl,-opencl ，跳过图形/OpenCL 拓扑发现，保留 CPU/PCI 拓扑；用户显式设置原样保留。直接运行原生入口时由外部环境决定。 OMP_THREAD_LIMIT OpenMP 线程硬上限，启动器和原生入口都遵循。 OMP_NUM_THREADS 直接启动时为 CPU_THREADS=0 提供线程数。自动启动器为子进程重设此变量。 SLURM_CPUS_PER_TASK 自动启动器将其作为可用 CPU 预算上限之一。 PARVMEC 默认使用并行布局。取 F 时使用单秩串行布局，启动器拒绝同时请求多个 MPI 秩，尾随空格按原生入口的规则处理。 OMP_DYNAMIC 、 OMP_PLACES 、 OMP_PROC_BIND 自动启动器分别设为 FALSE 、 threads 和 spread ，配合每秩独立的 CPU 集合。 OPENBLAS_NUM_THREADS 、 MKL_NUM_THREADS 、 BLIS_NUM_THREADS 自动启动器设为 1 ，避免线性代数库与 OpenMP 嵌套占用线程。直接启动时由外部环境配置。 OMP_STACKSIZE 线程栈大小。自动启动器在用户未设置时取 64M 。 VMEC_CPU_BUDGET 、 VMEC_CPUSET 启动器在进程间传递预算与 CPU 集合的内部变量。"
 },
 {
  "title": "CPU 并行与运行 · 两秩四线程示例",
  "url": "parallel.html#cpu-launch",
  "text": "两秩四线程示例 以下配置在可用 CPU 预算至少为 8、且线程上限至少为 4 时分配两秩、每秩四线程。使用 run_vmec.py --dry-run 检查实际秩数和每秩线程数。 &ADDITIONAL_LYH L_CPU_ACCEL = .TRUE. CPU_THREADS = 4 MPI_RANKS = 2 / 自动分配策略。 run_vmec.py 通过编译后的原生输入模块读取参数，结合 CPU 亲和性、可见的 cgroup v1/v2 配额及 Slurm 每任务 CPU 限额计算可用预算。线程数与秩数都自动选择时优先分配 MPI 秩。秩数由可用预算及求解器首级径向网格的 max(1, floor(NS/2)) 上限约束，剩余预算按每秩等量分配给 OpenMP。显式设置线程数时，自动选择的秩数还受每秩线程请求约束。超出预算的显式组合会报错。 单节点自动启动。 启动器为各 MPI 进程分配互不重叠的 CPU 集合，并将 OpenBLAS、MKL 和 BLIS 内部线程设为 1。程序以 MPI_THREAD_FUNNELED 初始化，MPI 通信与计时由主线程执行。外部库调用只提供 MPI_THREAD_SINGLE 时，OpenMP 内核使用单线程。 直接 MPI 调用。 多节点作业由调度器或 mpirun 配置进程。原生入口结合本秩的亲和掩码与共享节点配额裁剪线程数。 PARVMEC=F 仅允许单秩，原生入口在创建输出前拒绝多 MPI 秩。VSEQ 日志与正式平衡文件由全局秩 0 写入。自动启动器面向单节点，调用应在 MPI 作业外进行。 构建和启动。 提供 GNU Fortran、Open MPI、OpenBLAS、ScaLAPACK、NetCDF Fortran 的构建配置。构建前解析真实路径，拒绝通过符号链接把生成文件写回源码目录。 build_cpu.sh 在指定的外部目录构建，并生成 xvmec2000 、原生参数解析辅助程序和 run_vmec.py 。Release 使用 -O3 -fopenmp ，Debug 加入运行时检查。原生内核使用双精度。 ./Source-Code/VMEC-lyh/build_cpu.sh /path/to/vmec-build release /path/to/vmec-build/bin/run_vmec.py --dry-run \\ VMEC-lyh-example/NCSX/input.ncsx_c09r00_free_additional_lyh /path/to/vmec-build/bin/run_vmec.py \\ VMEC-lyh-example/NCSX/input.ncsx_c09r00_free_additional_lyh 运行目录。 启动器在输入文件所在目录运行， MGRID_FILE 的相对路径按该目录解释。NCSX 的 mgrid_c09r00.nc 需要由同目录的 MAKEGRID 输入提前生成。 --dry-run 仅解析输入和输出资源计划。 NCSX 输入与外场文件 构建与验证范围。 GNU Fortran、Open MPI、OpenMP 的 Debug 与 Release 构建通过。NCSX 自由边界的端到端结果见下表。"
 },
 {
  "title": "CPU 并行与运行 · NCSX 自由边界回归",
  "url": "parallel.html#cpu-launch",
  "text": "NCSX 自由边界回归 使用同一 NCSX 自由边界输入和 MGRID，最终径向网格为 99 个磁面，最终 FTOL 为 1e-12。原版与对照版在同一核心集合上交错重复测试，当前版本用相同布局复跑。混合布局明确启用 ADDITIONAL_LYH 的 CPU 加速。各组固定 CPU 亲和性并使用单线程 OpenBLAS Haswell。共享节点的计时以中位数和范围报告。 版本 CPU 配置 次数 端到端中位数（s） 端到端范围（s） 求解中位数（s） 原版 VMEC 串行，1 核 3 58.87 55.88–66.59 57.26 对照版 VMEC-lyh（133d504） 串行，1 核 3 56.33 55.22–57.32 54.70 当前 VMEC-lyh 串行，1 核 2 62.13 59.07–65.19 59.83 原版 VMEC 4 秩 × 1 线程 3 18.20 17.41–19.16 15.83 对照版 VMEC-lyh（133d504） 4 秩 × 1 线程 3 20.06 18.76–20.91 18.19 当前 VMEC-lyh 4 秩 × 1 线程 3 19.81 18.75–21.76 17.12 当前 VMEC-lyh 2 秩 × 2 线程，显式启用加速 2 26.84 25.81–27.87 24.77 当前版本的三种 CPU 布局均达到原 FTOL。相对同工况原版，LCFS 和磁轴最大位置差为 1.05e-07 m 和 2.37e-09 m，iotaf 最大差 3.68e-08，b0 最大差 2.12e-09 T，环向电流剖面最大差 2.97e-09 A，equif 最大差 2.65e-06。全网格压强剖面逐点相同。 在保持候选谱系数固定的独立真空复算中，默认、二维 GMRES 和 GMRES1D 三种路径的原生三项残差均达到原 FTOL。验收使用原收敛容差和相同的离散平衡方程。"
 },
 {
  "title": "CPU 并行与运行 · 运行计时",
  "url": "parallel.html#title-timing",
  "text": "运行计时 MPI 计时文件。 命令行运行由 MPI 全局秩 0 写入 timings.txt ，记录该秩的阶段用时及通信等待。 PARVMEC=F 时也记录实际力评估和正、逆 Fourier 变换的用时，正向对应 tomnsp ，逆向对应 totzsp 。 真空场积分。 按结束时间减去起始时间累计 scalpot 用时。 串行二维预条件器。 修正计时日志的输出单元与实数格式。"
 },
 {
  "title": "附加输入参数",
  "url": "parameters.html",
  "text": "附加输入参数 原生 VMEC 输入使用 &INDATA。维护版的五个新增控制项统一放在可选的 &ADDITIONAL_LYH 中，省略该组即可采用默认配置。"
 },
 {
  "title": "附加输入参数 · &ADDITIONAL_LYH 参数参考",
  "url": "parameters.html#title-input",
  "text": "&ADDITIONAL_LYH 参数参考 读入与写回。 CPU 资源和新增 GMRES1D 的控制项使用同一个可选输入组。省略该组时使用默认值，每份新输入重新初始化。重复组和非法参数均返回输入错误。MPI 广播和写回包含该组。"
 },
 {
  "title": "附加输入参数 · 完整参数表",
  "url": "parameters.html#input",
  "text": "完整参数表 通常将可选的 &ADDITIONAL_LYH 放在 &INDATA 的结束符 / 之后。每个输入文件可包含一个该组。省略某一项时使用下表的默认值。 新增加速和 GMRES1D 开关均默认关闭。 Fourier 几何与平衡变量使用 &INDATA 的 MPOL 和 NTOR 。谱凝聚、角向网格和 Nyquist 谱沿用 VMEC 的既有规则。 变量 类型与默认值 取值与实际作用 L_CPU_ACCEL 逻辑 .FALSE. 设为真时启用 Fourier 变换和 NESTOR Green 积分的 OpenMP 路径，并允许启动器自动分配 CPU。关闭时每秩一个线程，显式 MPI 仍可用。 CPU_THREADS 整数 0 L_CPU_ACCEL=T 时， 0 自动选择，正整数请求指定的每秩线程数，实际值受线程上限和 CPU 资源限制。 L_CPU_ACCEL=F 时请求超过一个线程会报输入错误。 MPI_RANKS 整数 0 run_vmec.py 的 MPI 秩数。 0 在 CPU 加速关闭时选 1，在启用时自动分配。正整数显式指定秩数。直接运行 xvmec2000 时，由外部启动命令决定秩数。 L_GMRES1D 逻辑 .FALSE. 设为真时启用可选的 1D 预条件 GMRES，要求 PRECON_TYPE=NONE 或 DEFAULT ，并设置有限正阈值。 GMRES1D_THRESHOLD 实数 0 GMRES1D 的残差和切换阈值，仅在 L_GMRES1D=T 时使用。"
 },
 {
  "title": "附加输入参数 · 完整默认配置",
  "url": "parameters.html#input",
  "text": "完整默认配置 &ADDITIONAL_LYH L_CPU_ACCEL = .FALSE. CPU_THREADS = 0 MPI_RANKS = 0 L_GMRES1D = .FALSE. GMRES1D_THRESHOLD = 0 /"
 },
 {
  "title": "NCSX 自由边界平衡算例",
  "url": "../VMEC-lyh-example/#overview",
  "text": "NCSX 自由边界平衡算例 使用同一输入物理参数和线圈背景场，比较原版 VMEC 与 VMEC-lyh 的收敛结果。两份 WOUT 的三项原生归一化残差均满足原定 FTOL = 1e-12 ；新版采用默认求解路径。 平衡配置 自由边界 · 仿星器对称 最终径向网格 NS = 99 Fourier / 场周期 MPOL = 11 · NTOR = 6 · NFP = 3 两次运行资源 4 个 MPI 秩 · 每秩 1 线程 原版与新版的 &INDATA 内容相同；新版运行输入额外显式列出 &ADDITIONAL_LYH 的默认值。两次运行使用同一 mgrid_c09r00.nc 。"
 },
 {
  "title": "NCSX 自由边界平衡算例 · 收敛与 WOUT 标量",
  "url": "../VMEC-lyh-example/#scalars",
  "text": "收敛与 WOUT 标量 R、Z 和 λ 的原生归一化残差均低于 1e-12 。下表同时列出磁场、体积、β、电流、旋转变换与边界磁通。 同一 NCSX 算例的 WOUT 标量比较 物理量 原版 VMEC VMEC-lyh 绝对差 R 力残差 fsqr 9.93930334014e-13 9.93649100771e-13 2.812e-16 Z 力残差 fsqz 2.26195711937e-13 2.25929803273e-13 2.659e-16 λ 残差 fsql 1.625531101e-13 1.62453168955e-13 9.994e-17 磁轴磁场 b0（T） 1.43915839699 1.43915839488 2.115e-09 体平均磁场 volavgB（T） 1.57401788222 1.57401788152 7.014e-10 等离子体体积（m³） 2.96229371913 2.96229372159 2.458e-09 总 β（无量纲） 0.0408609074805 0.040860907511 3.051e-11 总环向电流（A） -178653.181069 -178653.181069 8.440e-10 磁轴 iotaf 0.346458368735 0.346458331909 3.683e-08 LCFS iotaf 0.653948058157 0.653948052298 5.859e-09 LCFS 环向磁通 phi（Wb） 0.497070205837 0.497070205837 0.000e+00 力残差、β 与旋转变换为无量纲量。表中 volavgB 取磁场强度的体积均方根 √⟨|B|²⟩ V 。绝对差采用原始比较记录，不由本页显示数字重新相减。"
 },
 {
  "title": "NCSX 自由边界平衡算例 · 几何、径向剖面与 Fourier 谱",
  "url": "../VMEC-lyh-example/#spectra",
  "text": "几何、径向剖面与 Fourier 谱 剖面与谱按 WOUT 的原生径向网格和谱索引逐元素比较。几何在一个场周期的相同角度上重建：LCFS 使用 192 个极向点 × 128 个环向点，磁轴使用相同的 128 个环向点。 几何、剖面和谱系数差异 物理量 最大绝对差 RMS 差 LCFS 位置（m） 1.046e-07 4.458e-08 磁轴位置（m） 2.374e-09 2.182e-09 旋转变换全网格 iotaf 3.683e-08 1.516e-08 压强全网格 presf（Pa） 0.000e+00 0.000e+00 压强半网格 pres（Pa） 0.000e+00 0.000e+00 半网格环向电流剖面（A） 2.008e-09 6.271e-10 径向力平衡指标 equif 2.648e-06 3.384e-07 rmnc（m） 3.029e-08 2.322e-09 zmns（m） 4.381e-08 3.010e-09 lmns（rad） 2.374e-07 1.674e-08 磁场强度谱 bmnc（T） 4.246e-08 1.629e-09 RMS 为所列点或元素差值的均方根。LCFS 位置差反映上述共同角度采样下的差值； equif 是独立的径向力平衡指标，其差值不等于 fsqr 或 fsqz 。"
 },
 {
  "title": "NCSX 自由边界平衡算例 · 自由边界一致性复核",
  "url": "../VMEC-lyh-example/#boundary",
  "text": "自由边界一致性复核 固定各自 WOUT 重构的谱状态，完整刷新 NESTOR。内部 R、Z 残差按原版常规口径计算；LCFS 离散力残差 FEDGE 、总压跳跃与重构法向场 Bn 分别统计。 刷新真空场后的残差与 LCFS 边界诊断 诊断量 原版 VMEC VMEC-lyh 绝对差 刷新后的 R 力残差 9.93858452584e-13 9.93649029453e-13 2.094e-16 刷新后的 Z 力残差 2.26176840499e-13 2.25929811775e-13 2.470e-16 刷新后的 λ 残差 1.6255310956e-13 1.62453168867e-13 9.994e-17 FEDGE 4.29373554042e-11 4.29191365582e-11 1.822e-14 总压跳跃 RMS（Pa） 3985.29395192 3985.29719472 3.243e-03 总压跳跃绝对值采样峰值（Pa） 20126.5394926 20126.5872617 4.777e-02 重构边界 Bn RMS（mT） 3.81019547316 3.81019712748 1.654e-06 重构边界 Bn 绝对值采样峰值（mT） 17.7656309947 17.7656425151 1.152e-05"
 },
 {
  "title": "NCSX 自由边界平衡算例 · 诊断口径与结果边界",
  "url": "../VMEC-lyh-example/#boundary",
  "text": "诊断口径与结果边界 总压跳跃： RMS 使用原生真空角网格的表面积权重；峰值是所列离散网格上的采样峰值。 法向场 Bn： 将线圈场与虚拟套管重构的等离子体场相加，再投影至 LCFS 外法向。两份解使用相同的矢势积分方法。 积分与采样： 每场周期的积分源网格为 84 × 108，诊断采样网格为 28 × 36。 比较范围： 这些数据检验两版在相同离散口径下的一致性。 FEDGE 、总压跳跃和 Bn 与原生 FTOL 属于不同指标；本页未给出它们的独立验收阈值，也未进行网格收敛性外推。"
 },
 {
  "title": "NCSX 自由边界平衡算例 · 本例核对结果",
  "url": "../VMEC-lyh-example/#checks",
  "text": "本例核对结果 收敛判据。 两版均满足原定 FTOL = 1e-12 ，刷新真空场后的三个残差也保持在该容差内。 默认输入等价。 VMEC-lyh 显式填写附加组默认值与省略附加组的复算，WOUT 数值字段逐元素一致。 结果差异。 LCFS 最大位置差为 1.046e-07 m ，全网格 iotaf 最大差为 3.683e-08 ；压强剖面的全网格与半网格比较差均为零。 适用范围。 本页报告这一 NCSX 自由边界算例的数据比较与一致性检查，不将其等同于其他平衡配置或其他数值分辨率的验证。"
 },
 {
  "title": "NCSX 自由边界平衡算例 · 输入、结果与校验",
  "url": "../VMEC-lyh-example/#files",
  "text": "输入、结果与校验 以下链接指向本示例目录中的原始文件。两个 NetCDF WOUT 均为已收敛结果，可与输入和比较记录一并保存。 原版 VMEC 输入 INDATA · 自由边界 input.ncsx_c09r00_free VMEC-lyh 实际运行输入 相同 INDATA · 显式附加组默认值 input.ncsx_c09r00_free_additional_lyh 原版 VMEC 结果 NetCDF · 收敛 WOUT wout_ncsx_c09r00_free.nc VMEC-lyh 结果 NetCDF · 收敛 WOUT wout_ncsx_c09r00_free_additional_lyh.nc NCSX c09r00 线圈 原始线圈文件 coils.c09r00 MAKEGRID 输入 原始外场网格输入 input_xgrid.dat 数据比较原始记录 Markdown · 数据口径及文件校验 wout_comparison.md 外场文件： 运行还需 mgrid_c09r00.nc 。可用本页的线圈文件和 MAKEGRID 输入生成，生成后与下方的运行记录核对 SHA-256。 SHA-256 校验与计算来源 原版 WOUT e51252afc6906590199900c233ff09b70678d64d01c9575de14bb205bfe17d7a VMEC-lyh WOUT 75f5c5615af5b54581bd82d32dae3dcea061a5ce9eba00c095ea49248021e8ee 原版输入 8d69f557a4e9b10aa989486fd1a521d2f2035f2d8b9d3dc3ad726c205352a342 新版输入 f853a8f58a206d1b24d82e491fe26f8dd9ecb3543d3b1680793afd4e5a0adddb 同一 MGRID 745eb2c7bd40ad187095ef60833521d4acec2b125ad556628e66efb023a5c98f 上述校验值来自 原始比较记录 。页面制作时已重新核对本目录中的两份输入和两份 WOUT；MGRID 的值保留为运行来源记录。 VMEC-lyh 计算版本： a435182006ef765e677c67a84f989198dcb51111 。本页数据文件来源：VMEC-docs 83b0d34 。"
 },
 {
  "title": "理想 MHD 与边界条件 · 物理模型与自由边界",
  "url": "physics.html",
  "text": "物理模型与自由边界 VMEC 在一组嵌套的环形磁面上求解三维静态理想磁流体平衡。压力、磁通和外场输入共同决定等离子体内的磁场和磁面形状。"
 },
 {
  "title": "理想 MHD 与边界条件 · 力平衡方程",
  "url": "physics.html#equations",
  "text": "力平衡方程 J × B = ∇p ，其中 μ₀J = ∇ × B，∇ · B = 0。采用各向同性标量压强时，平衡要求 B · ∇p = 0，压强可写成磁面函数 p(s)。磁场在每个磁面上满足 B · ∇s = 0。 VMEC 以磁面几何 R、Z 和角度修正 λ 为未知量，在磁通、剖面及边界约束下寻找能量的驻值。迭代轨迹是求解器的数值过程。嵌套磁面假设限定了平衡族，磁岛、随机磁场区或平衡的理想 MHD 稳定性需要另行分析。"
 },
 {
  "title": "理想 MHD 与边界条件 · 固定边界与自由边界",
  "url": "physics.html#boundaries",
  "text": "固定边界与自由边界 模式 输入指定 求解内容 固定边界 最后闭合磁面（LCFS）的 R/Z 模系数 在给定外形内求磁轴、内部磁面和磁场；边界形状固定。 自由边界 LCFS 初始形状、边界磁通、外部线圈场及其电流 LCFS 位置随等离子体与真空场的力平衡更新。磁轴和内部磁面同时调整。"
 },
 {
  "title": "理想 MHD 与边界条件 · 等离子体与真空的界面",
  "url": "physics.html#interface",
  "text": "等离子体与真空的界面 以指向真空的单位法向量 n̂ 定义边界法向场。理想磁面要求两侧磁场均与界面相切。真空侧压强取零时，总压连续条件为 Δp tot = p in + |B in |²/(2μ₀) − |B vac |²/(2μ₀) = 0 ，且 B vac · n̂ = 0 。 线圈电流固定时，MGRID 给出的外加磁场分布固定。LCFS 移动后，NESTOR 在当前边界上采样外场，并求真空磁势以满足边界条件。这里的真空场是等离子体外侧的总场。完整刷新会按当前边界重算真空响应；原版按照迭代阶段和更新间隔安排完整刷新。"
 },
 {
  "title": "磁面坐标与谱表示 · 磁面坐标与傅里叶谱",
  "url": "geometry.html",
  "text": "磁面坐标与傅里叶谱 对通常的仿星器输入，以归一化环向磁通 s = Φ/Φ edge 标记磁面。s = 0 为磁轴，s = 1 为 LCFS。ζ 为几何环向角。VMEC 采用可调整的极向参数 θ 描述一个截面上的点。"
 },
 {
  "title": "磁面坐标与谱表示 · 重建 R/Z 几何",
  "url": "geometry.html#modes",
  "text": "重建 R/Z 几何 在仿星器对称情形，令 α mn = mθ − nN FP ζ，则 R = Σ R c mn (s) cos α mn ，Z = Σ Z s mn (s) sin α mn 。 非对称输入还需 R 的正弦项和 Z 的余弦项。求解谱覆盖 0 ≤ m < MPOL 和 |n| ≤ NTOR；m = 0 的独立模只保留一侧。WOUT 的 xn 已含场周期数 NFP，以 xm·θ − xn·ζ 计算相位即可。"
 },
 {
  "title": "磁面坐标与谱表示 · 谱凝聚与直磁力线角",
  "url": "geometry.html#angles",
  "text": "谱凝聚与直磁力线角 量 作用 解读 VMEC 极向角 θ 给同一截面上的点排序。谱凝聚利用极向重参数化，抑制 R/Z 几何谱中的高阶极向权重。 WOUT 的 R/Z 系数按这一计算角输出。低阶谱较集中仍可伴随有限的高阶系数。 λ 与 θ* = θ + λ 沿磁力线有 dθ*/dζ = ι(s)。λ 随磁面和两个角度变化，补偿几何角与直磁力线角的差别。 按 WOUT 原生 θ 重建几何时直接使用 R/Z 系数。按指定 θ* 取点，则需反求 θ。 Boozer 坐标 除磁力线变直外，还要求磁场的两个切向协变分量是磁面函数。 得到完整的 Boozer 角通常还需变换两个角，并将目标物理量重新展开。"
 },
 {
  "title": "磁面坐标与谱表示 · λ 如何进入磁场",
  "url": "geometry.html#field",
  "text": "λ 如何进入磁场 以 Φ、χ 表示除以 2π 后的环、极向磁通，撇号表示对 s 求导，√g 为有向坐标雅可比。VMEC 的切向逆变场满足 √g B θ = χ′ − Φ′ ∂ ζ λ，√g B ζ = Φ′(1 + ∂ θ λ) 。 λ 随 R/Z 一起参与变分求解。前式同时给出 ι = χ′/Φ′ 及直磁力线性质。谱凝聚选择便于表示几何的 θ，两种作用由同一磁面的重参数化自由度联系。"
 },
 {
  "title": "磁面坐标与谱表示 · 求解谱与派生量的输出谱",
  "url": "geometry.html#nyquist",
  "text": "求解谱与派生量的输出谱 R/Z 和 λ 的求解模使用 xm 、 xn 。|B|、雅可比和磁场分量由求解变量及其导数构造，乘积和度量运算可以产生更高谐波。启用 Nyquist 输出时，输出模表取决于极向和环向采样点数，并至少覆盖求解谱。读取派生量应按文件所配的 xm_nyq 、 xn_nyq ，逐个确认相位和数组维度。"
 },
 {
  "title": "离散、迭代与收敛 · 数值迭代与收敛",
  "url": "numerics.html",
  "text": "数值迭代与收敛 原版 VMEC 的常规求解器在两个角向采用傅里叶展开，径向采用交错网格差分。未知量是各径向位置的 R/Z/λ 模系数。每次从当前几何构造磁场与变分力，再用预条件和阻尼迭代更新这些系数。"
 },
 {
  "title": "离散、迭代与收敛 · 从输入边界到细网格",
  "url": "numerics.html#initial",
  "text": "从输入边界到细网格 初始磁面。 常规冷启动从磁轴和输入边界构造内部 R/Z。m = 0 分量在轴和边界之间按 s 加权；m > 0 用 (√s) m 从边界向内缩放，以满足近轴正则性。 网格递进。 NS_ARRAY 给出各级径向点数。切换到更细网格时，将上一层保存的近似解插值到新网格作为初值，再在新网格上求平衡。 独立迭代。 插值提供起点。随后内部磁面和允许移动的磁轴模均参与迭代。固定边界固定 LCFS 的 R/Z；自由边界还更新可以变化的边界模。"
 },
 {
  "title": "离散、迭代与收敛 · 预条件阻尼迭代",
  "url": "numerics.html#iteration",
  "text": "预条件阻尼迭代 把 R/Z/λ 的系数记为向量 x，F 为与其对应的离散变分力。常规算法可概括为伪时间方程 d²x/dτ² + ν dx/dτ = P −1 F(x) 。预条件算子 P 改善不同模和径向尺度的数值响应，阻尼与步长控制抑制振荡。自由边界在相应阶段加入真空侧压力的作用。"
 },
 {
  "title": "离散、迭代与收敛 · 三个原生停止指标",
  "url": "numerics.html#criteria",
  "text": "三个原生停止指标 指标 求和对象 物理含义 FSQR R 通道离散力系数的归一化平方和 R 方向几何变化对应的变分力 FSQZ Z 通道离散力系数的归一化平方和 Z 方向几何变化对应的变分力 FSQL λ 通道离散力系数的归一化平方和 λ 的磁场变分方程，关联电流穿过磁面的分量 J · ∇s 停止条件为 max(FSQR, FSQZ, FSQL) ≤ FTOL 当前网格 。三项使用各自的归一化，均在预条件之前统计；FTOL 是输入给定的门槛。多个网格时显式填写逐级 FTOL_ARRAY 可明确各阶段要求。"
 },
 {
  "title": "离散、迭代与收敛 · LCFS 如何计入",
  "url": "numerics.html#edge",
  "text": "LCFS 如何计入 R/Z 通常只累加到倒数第二个径向网格点。若当前迭代编号距该段起点不足 50 步，且上次 FSQR + FSQZ < 10 −6 ，代码临时把 LCFS 纳入 R/Z 求和。λ 的求和有独立范围，不经过这一 R/Z 边界开关。 FEDGE 单独统计 LCFS 上 R 与 Z 的归一化离散力平方和。检查自由边界物理质量时，还可在同一 LCFS 完整刷新真空，分别报告总压跳跃和真空总场法向分量的 RMS、峰值及采样规则。三项原生指标达到 FTOL，并没有为这些边界量规定同一阈值。"
 },
 {
  "title": "输入、输出与诊断 · 输入、计算与 WOUT",
  "url": "io.html",
  "text": "输入、计算与 WOUT 一次可复现的平衡计算需要记录输入文件、外场来源、实际网格和终止状态。自由边界对照还要保证两次计算使用相同的线圈电流、MGRID 和边界诊断方法。"
 },
 {
  "title": "输入、输出与诊断 · 输入文件与物理量",
  "url": "io.html#input",
  "text": "输入文件与物理量 输入 主要内容 input.* 的 &INDATA NFP 、 MPOL 、 NTOR 、 NS_ARRAY 指定对称周期与分辨率； FTOL_ARRAY 和迭代上限控制求解阶段。 磁面边界与剖面 边界傅里叶系数、轴初值、 PHIEDGE 和压强剖面。常规输入用 NCURR 选择指定旋转变换剖面或环向电流剖面。 自由边界外场 LFREEB 、 MGRID_FILE 和 EXTCUR 指定自由边界模式、外场网格与各线圈组权重。可先用 MAKEGRID 从线圈文件生成 MGRID，再运行 VMEC。"
 },
 {
  "title": "输入、输出与诊断 · 一次计算的依赖关系",
  "url": "io.html#process",
  "text": "一次计算的依赖关系 从输入确定磁通、剖面、模式和网格，初始化几何与磁轴。 计算磁面几何、雅可比、磁场和变分残差。自由边界按求解阶段调用真空求解器。 更新 R/Z/λ，在逐级网格上比较三个归一化残差与相应容差。 根据日志、终止状态和最终网格核对收敛，再读取 WOUT 进行几何、剖面和场的后处理。"
 },
 {
  "title": "输入、输出与诊断 · WOUT 的读法",
  "url": "io.html#output",
  "text": "WOUT 的读法 数据 使用要点 ier_flag 、 fsqr 、 fsqz 、 fsql 核对文件中的终止状态、三项残差和本级 FTOL；仅有 WOUT 文件本身不能证明该次运行已收敛。 rmnc 、 zmns 、 lmns R/Z 用全网格磁面，λ 输出在径向半网格。非仿星器对称情形还需相应的另一组正弦或余弦系数。 iotaf 、 presf 、 pres 、 buco 前两者在全网格，后两者在半网格。比较电流剖面时区分局部电流密度和由环路积分得到的包围电流。 bmnc 、 b0 、 volavgB 分别对应磁场强度的余弦谱、轴上参考磁场值和磁场的体积均方根 √⟨|B|²⟩ V 。比较场谱要对齐模式索引与径向位置。 equif 由压强梯度、磁通导数和平均电流分量构造的归一化径向力平衡诊断。输出端点由内点外推；这一剖面与求解器三项平方和的统计口径不同。"
 },
 {
  "title": "输入、输出与诊断 · 两个解怎样比较",
  "url": "io.html#compare",
  "text": "两个解怎样比较 先对齐输入、径向网格、角度约定和场周期，在同一采样点重建 LCFS 与磁轴，再比较 ι、压强、电流、磁场和 equif 。自由边界的总压跳跃与 B n 还需说明真空场来源、边界取值、法向定义、采样密度与平均权重。 FEDGE 、总压跳跃和 B n 的量纲与构造各异，应分别列出。"
 }
];
