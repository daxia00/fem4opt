% fem4opt - 适用于结构优化算法的 MATLAB 有限元与拓扑优化函数库
%
% fem4opt 是纯 MATLAB 语法的结构优化函数库，面向拓扑优化（BESO）等需要
% 反复求解的场景，包含有限元运算、拓扑优化与结构-流体耦合三个模块。
%
% 模块
%   fem        - 有限元运算函数库（基础文件来自 CALFEM 3.6，已针对迭代求解重构加速）
%   TOfuncs    - 拓扑优化函数库（BESO 更新、过滤器、显示、STL 导出等）
%   str_fl_int - 结构-流体耦合模块（声学单元与流固耦合示例）
%   test       - 测试与示例脚本
%
% 有限元运算函数库 (fem)
%   assem          - 按 edof 将单元矩阵/向量组集到全局矩阵/向量（自动识别）
%   extract_ed     - 从整体位移向量中提取单元位移（速度优化版）
%   solveq         - 求解带边界条件的有限元平衡方程（省内存，可复用分解）
%   sparse_assem   - 稀疏组集整体刚度矩阵
%   hooke          - 生成线弹性本构（弹性）矩阵
%   plante         - 平面应力/应变单元（三角形、4/8 节点等参单元）
%   planqe         - 平面四边形单元
%   soli8e         - 8 节点六面体（3D）单元刚度矩阵
%   soli8s         - 8 节点六面体单元应力计算（积分点向量化）
%   soli8f         - 8 节点六面体单元载荷向量
%   beam2e         - 2D 梁单元刚度矩阵
%   beam2s         - 2D 梁单元内力
%   spring1e       - 弹簧单元刚度矩阵
%   coordxtr       - 由坐标矩阵与单元拓扑提取单元坐标
%   eldraw2/eldraw3 - 绘制有限元网格
%   eldisp2/eldisp3 - 绘制位移（变形）图
%   scalfact2      - 计算位移绘图放大系数
%   statcon        - 计算单元静态 condensation（静力凝聚）
%   eigen / freqresp / ritz / sweep - 特征值、频响与参数扫描求解
%
% 拓扑优化函数库 (TOfuncs)
%   BESO_update              - 按 BESO 规则更新设计变量（hard-kill / soft-kill）
%   elemental_filter_prepare - 生成单元型过滤器卷积核与权重矩阵（2D/3D）
%   nodal_filter_prepare     - 生成节点型过滤器矩阵及单元到节点转换矩阵
%   plot_metrics             - 绘制迭代指标曲线（可保存 PNG/FIG/CSV）
%   display_2D               - 显示二维拓扑标量场（密度场）
%   display_3D               - 显示三维拓扑（体素 / isosurface 平滑两种模式）
%   model2STL                - 由模型导出 STL 文件（3D 打印与后处理）
%
% 结构-流体耦合模块 (str_fl_int)
%   aco2i4d / aco2i8d / aco2td - 声学（流体）单元刚度与质量矩阵
%   aco3i8d                    - 3D 声学单元矩阵
%   assem_ns                   - 组集耦合系统方程
%   fsi_mod / fsi_norm / fsi_egv - 流固耦合模态与特征值求解
%   cp2s2f / cp2s3f / cp4s4f   - 耦合项（结构-流体界面）矩阵
%   Ex1_fsi ~ Ex4_fsi          - 流固耦合示例脚本
%
% 版本与许可
%   Version 0.1
%   本库整体许可见 LICENSE；fem 模块部分源码版权归 Lund University
%   （CALFEM 3.6，Division of Structural Mechanics / Solid Mechanics）。
%   详见 README.md 与 calfem-3.6-manual-full.pdf。
%
