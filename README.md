# FEPKinematics

从七轴机械臂的 URDF 提取运动学参数，再用提取的模型求逆运动学。提供 C++17/Eigen 库和两个独立的命令行工具。仓库内的 Dexforce W1 V3 左右臂示例保留了原 URDF 的关节、限位和固定末端，运行示例无需网格资源。

## 提取参数并求解

构建需要 CMake 3.15+ 和 Eigen 3.3+。命令行工具使用 JsonCpp，提取工具还需要 urdfdom，运行测试需要 Python 3.8+。Ubuntu 对应的开发包为 `libeigen3-dev`、`libjsoncpp-dev` 和 `liburdfdom-dev`。

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 2
(cd build && ctest --parallel 1 --output-on-failure)
```

以下命令在仓库根目录运行。将 `arm_dir` 改成实际的 `HumanoidAssets/Dexforce_W1_V3` 路径可以直接处理完整模型。

```sh
arm_dir=examples/dexforce_w1_v3
for side in left right; do
    build/fep_from_urdf "$arm_dir/${side}_arm.urdf" \
        --base "${side}_arm_base" --tip "${side}_ee" > "build/${side}.json"
    build/fep_ik "build/${side}.json" "examples/dexforce_w1_v3/${side}_target.json"
done
```

### Viser 交互演示

构建好两个命令行工具后，在仓库根目录运行以下命令。

```sh
python3 -m pip install 'viser[urdf]>=1.1,<2'
python3 examples/viser_line.py
```

默认场景是左臂从近伸直位形向内走 60 mm，分 30 步，同时绕工具 Z 轴转 30°。可切换左右臂、平移方向、工具转轴与目标转角。把长度调到 0 可看原地转腕，把转角调到 0 可看恒姿态平移。启动后打开[本机演示](http://127.0.0.1:8097/)。

“规划方式”提供变步距位姿直线、等步距指定位姿路点、自由姿态位置直线三种模式。切换到自由姿态时，末端朝向由 IK 决定，面板会显示实际转角。“每个关节每步上限”可设为 0.5°、1°、2° 或 5°。拖动“轨迹帧”可逐步查看关节步进和整段二阶差分峰值。面板的耗时包含启动 CLI、读写目标和解析结果。青色线是目标线段，橙色点是输出路点。

示例优先使用相邻的 `../HumanoidAssets/Dexforce_W1_V3` 及其网格。只有本仓库时会显示关节骨架。可用 `--assets /path/to/Dexforce_W1_V3` 指定模型目录，或用 `--skeleton` 切换到骨架显示。

### 命令行输入与输出

位姿目标是按行存储的 4×4 齐次矩阵，表示所选 tip 在 base 中的位姿。`--position-only` 的目标文件是 base 坐标系下的三个数 `[x,y,z]`。长度单位为米，角度单位为弧度。单点解是按基座到末端排列的七个关节角，JSON 外层数组包含找到的解。成功退出码为 0，求解失败输出 `[]` 并返回 3，输入或调用错误返回 1 或 2。

```sh
# 固定手腕转角，返回该 q7 下的可行解析分支
build/fep_ik build/left.json examples/dexforce_w1_v3/left_target.json --q7 0.4

# 固定肘部关节角，用种子排序解
build/fep_ik build/left.json examples/dexforce_w1_v3/left_target.json \
    --q4 -1.1 --seed 0.3 -0.45 0.72 -1.1 -0.35 0.55 0.4
```

## 参数提取

`fep_from_urdf` 沿 base 到 tip 读取七个独立的 revolute/continuous 关节及途中的 fixed 变换。默认 base 为根链接。只有一个候选末端时可省略 tip，有多个候选时工具列出名称。链上的 mimic 或移动关节会产生错误。

工具根据零位轴线的公法线构造标准 DH 模型，用选定基座和末端的固定变换恢复原始坐标系。输出前用零位、各轴单独转动和混合位形，将提取模型的 FK 与原始 URDF 链逐项比对。`fep-dh-v1` JSON 包含以下字段。

| 字段 | 含义 |
|---|---|
| `base_link`、`tip_link` | 选定的 URDF 坐标系 |
| `base_transform`、`tip_transform` | 基座到第一个 DH 帧、最后 DH 帧到末端的固定变换 |
| `joints` | 有序的关节名、`theta,d,a,alpha` 和上下限。相邻帧变换为 `Rz(q+theta) Tz(d) Tx(a) Rx(alpha)`。连续关节的两个限位为 `null` |
| `fep_dimensions` | 符合 Panda/Diana 偏置布局时给出无符号尺寸 `d1,d3,d5,d7e,a4,a5,a6,a7`，其余布局为 `null`。方向、零位及工具变换由完整 DH 模型表达 |
| `analytical_fixed_q7` | 提取的几何是否支持本库的闭式分解，固定 q4 和固定 q7 共用此判据 |

Dexforce 两臂的肩部交点到基座原点沿首轴的距离为 0.201 m，`d3/d5` 为 0.260/0.227 m，`a4/a5/a7` 为 0.015/0.015/0.075 m。左右肘限位符号相反。左腕第七轴的安装俯仰偏角为 −0.000018027 rad，两侧末端都有 0.049 m 横向偏移。求解使用各自的完整变换。

## IK 策略

解析法要求第 1、2、3 轴交于肩点 S，第 5、6 轴交于腕点 W，且 S、W 到第 4 轴均有非零力臂。两组相邻相交轴必须能定义交点，肩部第 2、3 轴也须不平行。固定 q7 后可从目标恢复腕点，肩腕距离给出 q4，随后分别分解腕部和肩部旋转。固定 q4 时，肩腕距离已知，腕点绕第七轴的圆与以肩为中心的球相交，给出 q7 的候选。以上分解同时保留双侧分支，在非奇异位形下每个固定角最多得到八组解。每个候选都通过限位检查和 FK 回验，位置和转角误差分别不超过 1e-5 m 和 1e-5 rad。

| 调用 | 冗余角与选解 |
|---|---|
| `--q5 ANGLE` / `--q6 ANGLE` | 固定指定腕轴。常规位形通过四次多项式重建其余关节。投影约束退化时，使用标量投影或两条圆轨迹的交点寻找代表解。每个候选均通过关节限位和 FK 检查，输入角度用弧度 |
| 默认或 `--method pose` | 先尝试种子的 q7、q4 和肘限位。搜索范围较大时，根据肩腕距离和腕轴投影筛除不可达的 q7 区间，再采样并细化。若可行区间很窄，求解器利用邻近分支估计腕角，并通过肩部共轴或关节限位的几何条件补算 q4、q7 候选。返回解均经过原始限位和 FK 检查。优先选取靠近种子的可行解，有限搜索仍可能漏解 |
| `--q7 angle` / `--q4 angle` | 严格固定指定关节，返回可行解析分支，按实际关节角到种子的欧氏距离排序。`--method analytical` 单独使用时固定种子的 q7 |
| `--method seeded` | 从种子出发执行带限位的阻尼最小二乘迭代，允许七个关节参与修正。也适用于解析几何判据以外的七轴链 |
| `--position-only` | 给定 TCP 的 XYZ，使用平移 Jacobian 求解三个位置约束。独立单点在局部求解停滞后会从有限个不同姿态重试。C++ 入口为 `solvePosition(xyz, seed)` |
| `--method configuration` / `all` / `nearest` | 沿用 HolisticMotion 的数值策略，分别按种子 q2/q4/q6 的符号求解、枚举符号组合、或在首次失败后改变 q7 初值重试。这些入口中的 q7 是初值 |

未提供种子时，有界关节使用限位中点，连续关节使用零。解析分支的周期等价角会展开到限位内靠近种子的一圈。肩部轴线重合时根据种子和限位分配耦合角，其他自由的奇异角使用种子代表值。奇异解族仅返回有限代表。

几何分解参考了 GeoFIK 对同一冗余机构采用多种参数的思路。GeoFIK 为 Franka 提供 q7、q4、q6 三种关节参数和 swivel 角入口，其 swivel 实现采用数值搜索。本仓库从所选 URDF 构造空间轴线，支持固定 q4、q5、q6 或 q7。固定 q5、q6 使用从该 URDF 轴线推导的腕部投影方程。[GeoFIK 源码](https://github.com/PabloLopezCustodio/GeoFIK/tree/b22a8fdaed3aca52b440a650bba35d099cbde178) · [作者论文](https://arxiv.org/abs/2503.03992)

## C++ 接入

此前版本调整过 `FEPKinematics` 对象内部的几何缓存。更新共享库时，请使用配套头文件重新编译创建该对象的 C++ 程序。

```sh
cmake --install build --prefix "$PWD/build/install"
```

消费项目可将该安装目录加入 `CMAKE_PREFIX_PATH`，然后加载 JSON 读取组件。

```cmake
find_package(FEPKinematics CONFIG REQUIRED COMPONENTS ModelIO)
target_link_libraries(my_app PRIVATE FEPKinematics::ModelIO)
```

```cpp
#include <fep_kinematics/ModelIO.h>

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    fep::FEPKinematics arm(fep::loadModel(argv[1]));
    fep::Joints seed = arm.defaultSeed();
    fep::Pose target = arm.forward(seed);
    auto branches = arm.solveAnalytical(target, seed[6], seed);
    auto elbow = arm.solveFixedQ4(target, seed[3], seed);
    auto nearest = arm.solvePose(target, seed);
    return branches.empty() || elbow.empty() || !nearest;
}
```

已有几何参数的项目可直接链接 `FEPKinematics::FEPKinematics`，用 `FEPParameters` 构造求解器，或通过 `extractParameters` 从七条零位轴线、关节限位和零位末端位姿构造参数。只构建核心库时设置 `-DFEP_BUILD_URDF_TOOL=OFF -DFEP_BUILD_IK_TOOL=OFF`，公共依赖仅为 Eigen。

## 复现实验

```sh
arm_dir=examples/dexforce_w1_v3
python3 tests/DexforceAnalytical.py build/fep_from_urdf build/fep_ik "$arm_dir"
python3 tests/StraightLine.py build/fep_from_urdf build/fep_ik "$arm_dir"
python3 tests/CartesianLines.py build/fep_from_urdf build/fep_ik "$arm_dir" --seed 7919 --random-per-arm 96
```

第一个实验分别固定生成目标时的 q4 和 q7，检查各分支、限位和原 URDF FK，然后用独立随机种子比较仅给目标位姿时的求解成功数。第二个实验在两条手臂上保持工具姿态恒定，逐点求 60 mm 的笛卡尔直线，每段 2 mm，上一帧解作为下一帧种子。输出整段完成数，以及各方法共同完成的直线上最大单步关节变化与二阶差分。二阶差分以每个采样步计量，换算成角加速度还需要采样周期。

### Dexforce 直线跟踪结果

使用原始左右臂 URDF，每臂从两种肘部弯曲度（1.10 rad、0.15 rad）出发，沿基座坐标系三个轴的正负方向各走一条直线，共 24 条。每个采样点均用独立的 URDF FK 回验。表中“峰值”指单条线上最大的单关节步进量。

| 策略 | 全程完成 | 各自完成路径中的最坏单步 |
|---|---:|---:|
| 上一帧种子 DLS，七个关节自由 | 18/24 | 8.01° |
| 几何分支与一维冗余搜索 | 18/24 | 8.01° |
| 固定 q7 | 18/24 | 18.83° |
| 固定 swivel | 18/24 | 30.00° |
| 固定 q6 | 8/24 | 32.81° |
| 固定 q4 | 2/24 | 2.78° |

DLS、冗余搜索和固定 q7 共同走完相同的 18 条线。这 18 条上，峰值的中位数分别为 **1.192°、1.192° 和 1.787°**，最大二阶差分的中位数分别为 **0.046°、0.052° 和 0.227°**。固定 q4 的 2 条完成路径不足以与前述 18 条直接比较。

上表中的固定 q6 和固定 swivel 是实验脚本在固定 q7 解析分支上的一维局部延续，标量误差低于 1e-7 rad 才接受。swivel 参照 GeoFIK 的定义，按 Dexforce 第一轴选择参考方向，用肩点、肘点与第七关节原点构造带符号的臂平面角。表中测得的是该延续算法在这些路径上的表现，失败也可能来自局部跟踪中断。用于这两项实验的代码位于 [RedundancyStudy.py](tests/RedundancyStudy.py)。[GeoFIK 的 swivel 定义](https://github.com/PabloLopezCustodio/GeoFIK/blob/b22a8fdaed3aca52b440a650bba35d099cbde178/geofik.cpp#L1246-L1266)

对这两条臂，已有连续起始状态时可逐帧调用 `--method seeded`（C++ 为 `SolveMethod::Seeded`），将上一帧解传作种子。需要为轨迹起点找解或在局部求解失败时寻找其他候选，可调用 `solvePose` 并根据实际关节步长决定能否接续。每帧的几何精度、整段轨迹的连续性和给定周期下的速度/加速度限值应分别检查。

### 整段直线规划

从已知起始关节出发，按任务选择入口。两种直线都允许 TCP 沿线变速，返回相同数量的路点。

| 输入约束 | C++ | CLI 目标与选项 |
|---|---|---|
| 起点位姿由 FK 给出，终点位置和朝向均指定 | `solveLine(end, start, intervals, maxStep)` | 4×4 矩阵，`--line N` |
| 只指定终点位置，沿线允许手腕自由转动 | `solvePositionLine(xyz, start, intervals, maxStep)` | `[x,y,z]`，`--line N --position-only` |
| 上层已指定每一个中间位姿 | `solvePath(targets, start, maxStep)` | 4×4 矩阵数组，`--path` |

给定位姿时，位置按 `p(s) = p0 + s (p1 − p0)` 插值，朝向沿起终旋转之间的最短弧插值。位置与转角使用同一个进度 `s`。起终朝向相同时自然得到恒姿态，起终位置相同时可以原地转腕。刚好转 180° 时两个方向等长，求解器会检查两条旋转弧。若两条都可行，只有另一侧能减小峰值步进或二阶差分，同时两项都没有变差时才切换方向。自由姿态模式只约束位置，即使路径很短，手腕也可能有显著转动。[Modern Robotics 的笛卡尔轨迹定义](https://modernrobotics.northwestern.edu/nu-gm-book-resource/9-1-and-9-2-point-to-point-trajectories-part-1-of-2/)

求解器从起始关节沿线跟踪，遇到关节运动快或中点偏差大的区段会细分。它累计每个小步中运动最多的关节位移，在均匀笛卡尔进度和均匀关节行程之间比较多个分布，并对调整过进度的点重新求 IK。指定 `maxStep` 时，求解器还会尝试重新分配进度和冗余关节运动。输出每个路点的 `progress` 和 `joints`，起点由调用者保存，最后一个路点的进度为 1。上限按弧度检查七个关节的实际角度差，包含起点到第一点。

以下示例从左臂近伸直位形出发，沿基座负 Y 方向运动 60 mm，共 30 步，每个关节每步至多约 2°。

```sh
build/fep_ik build/left.json examples/dexforce_w1_v3/left_line_end.json \
    --line 30 --seed 0.3 -0.45 0.72 -0.15 -0.35 0.55 0.4 --max-step 0.034906585
```

同一条线的自由姿态实验可从已有位姿文件取出其平移分量。两条命令分别求单点和整段线。

```sh
python3 -c 'import json,sys; print(json.dumps([r[3] for r in json.load(sys.stdin)[:3]]))' \
    < examples/dexforce_w1_v3/left_line_end.json > build/left_xyz.json
build/fep_ik build/left.json build/left_xyz.json --position-only
build/fep_ik build/left.json build/left_xyz.json --position-only --line 30 \
    --seed 0.3 -0.45 0.72 -0.15 -0.35 0.55 0.4 --max-step 0.034906585
```

`solvePath` 固定每一个输入位姿，输出等长的关节数组。它先逐帧求解，再沿各路点的 Jacobian 零空间联合减小一阶和二阶关节差分。

给定有限步长上限时，若初解超限或途中中断，它会在每步允许的关节范围内尝试其他连续姿态，必要时用重叠窗口联合调整相邻路点。遇到连续换向或多轴同时用满步长时，求解器还会保留位姿正确但步长稍大的参考路径。它沿各路点的冗余方向向前计算可达区间，再向后选取相互兼容的关节角。局部转向仍然受阻时，可以回退几个已解路点重新求解。返回前逐点校验 FK、关节限位和从起点算起的实际步长。

对反复沿原路返回的目标序列，求解器可以复用已验证的去程关节解，倒序生成回程。所有目标均在起点 FK 容差内时，直接返回原关节角。这也是步长上限为零时的成功条件。三个路径接口在找到整段可行解后才返回。每个输出点的位置精度为 1e-5 m，给定位姿时转角精度为 1e-5 rad。控制器若在相邻关节路点之间线性插值，TCP 在段内可能偏离几何直线。等周期执行变步距路点时，TCP 速度也会变化。

固定腕角与固定路点的耗时、左右臂直线完成率、关节连续性和段内偏差，见[求解器实测与复现命令](docs/CartesianIK.md)。
