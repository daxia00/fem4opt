function x_new = BESO_update(x, alpha_i, vol_new, elem_area, scope, AR_max, x_min)
%BESO_UPDATE 执行一次双向渐进结构优化（BESO）的设计变量更新。
%
%   x_new = BESO_update(x, alpha_i, vol_new)
%   x_new = BESO_update(x, alpha_i, vol_new, elem_area, scope, AR_max, x_min)
%
% 输入参数
%   x         - 当前设计变量。每个元素对应一个密度或材料状态。
%               通常采用 0 表示空单元、1 表示实心单元；也可以在迭代中
%               包含中间密度。
%   alpha_i   - 每个单元的灵敏度数。定义为目标函数对密度的负导数，
%               即 alpha_i = -dJ/dx，J 为待优化目标，x 为单元密度。
%               例如柔度最小化时，柔度的密度导数通常为负，因此其负导数
%               为正。该函数按灵敏度从大到小排序，较大的值优先保留。
%   vol_new   - scope 内的目标材料量。若提供 elem_area，则按面积计算；
%               若省略 elem_area，则按单元数计算。为离散函数，实际结果
%               只能近似达到该目标。
%   elem_area - 每个单元的面积或体积权重，默认全为 1。二维三角形网格
%               中通常传入三角形面积；厚度均匀时面积与体积成正比。
%   scope     - 设计作用域掩码。true 或 1 表示允许更新，false 或 0 表示
%               保持输入值不变。省略时默认整个数组都允许更新。
%   AR_max    - 每轮允许新增材料量相对旧实心材料量的参考比例，
%               默认 0.2。由于单元无法拆分，离散面积可能略微偏离此比例。
%   x_min     - soft-kill 的空洞残余密度。必须是 (0,1) 内的有限标量；
%               省略或输入非法值时采用 hard-kill，即空洞密度设为 0。
%
% 输出参数
%   x_new     - 更新后的设计变量。scope 内重新二值化，scope 外逐个保留
%               原始输入密度；soft-kill 时，scope 内空单元密度为 x_min。
%
% 算法步骤
%   1. 将输入展平为列向量，并恢复其原始形状。
%   2. 在 scope 内根据阈值区分旧实心和旧空洞单元。
%   3. 按 alpha_i 降序排列，并选择累计面积最接近 vol_new 的前缀。
%   4. 检查该初始选择中新增材料是否超过 AR_max 限制。
%   5. 超限时，从旧空洞按灵敏度选择新增单元，再从旧实心按灵敏度补足
%      剩余目标材料量。
%
% 本函数只负责一次设计变量更新，不包括有限元求解、灵敏度计算、外层迭代
% 和收敛判断。scope 内采用离散前缀选择，因此只能近似满足目标体积。

%% 默认参数
% 中间参数可以省略，但末尾参数不能跳过。例如只要设置 scope 时，
% 仍须将 elem_area 写出，或传入 [] 让函数使用默认的 elem_area。
if nargin < 4 || isempty(elem_area) || (isscalar(elem_area) && elem_area == 1)
    elem_area = ones(size(x));
end
if nargin < 5 || isempty(scope)
    scope = true(size(x));
end
if nargin < 6 || isempty(AR_max)
    AR_max = 0.2;
end
if nargin < 7
    x_min = [];
end

%% 基本数组检查
% 灵敏度、面积权重和作用域掩码必须逐元素对应于设计变量。
original_size = size(x);
if numel(alpha_i) ~= numel(x) || numel(elem_area) ~= numel(x) || ...
        numel(scope) ~= numel(x)
    error('BESO_update:InvalidArraySize', ...
        'x, alpha_i, elem_area, and scope must have matching element counts.');
end

%% 选择 hard-kill 或 soft-kill
% soft-kill 的空洞并不真正设置为 0，而是保留一个小的残余密度 x_min。
% 为区分旧实心和旧空洞，使用 (1+x_min)/2 作为状态阈值。
% 非法的 x_min 按 hard-kill 处理，空洞密度为 0，状态阈值为 0.5。
use_soft_kill = isnumeric(x_min) && isscalar(x_min) && isreal(x_min) && ...
    isfinite(x_min) && x_min > 0 && x_min < 1;
if use_soft_kill
    x_threshold = (1 + x_min) / 2;
else
    x_min = 0;
    x_threshold = 0.5;
end

%% 向量化
% 后续通过元素编号进行排序和选择，因此统一转为列向量。
% 算法结束后再恢复为原始数组形状，以支持二维或三维变量。
x = x(:);
alpha_i = alpha_i(:);
elem_area = elem_area(:);
scope = logical(scope(:));

%% 确定作用域、总面积和旧状态
% scope 外的单元不参与目标体积、灵敏度排序或新增比例计算。
design_ind = find(scope);
design_area = elem_area(design_ind);
total_area = sum(design_area);

% 在 scope 内二值化旧状态：
%   密度超过阈值的单元记为旧实心；
%   密度不超过阈值的单元记为旧空洞。
is_solid = false(size(x));
is_solid(design_ind) = x(design_ind) > x_threshold;

% vol_new 需要限制在当前作用域范围内。若目标为负数，按 0 处理；
% 若目标超过作用域总量，则用作用域总量作为可达到的上限。
target_area = min(max(vol_new, 0), total_area);
old_area = sum(design_area .* is_solid(design_ind));

%% 初始灵敏度排序
% 按 -dJ/dx 降序排序：灵敏度最大的单元优先进入结果。
% 若目标材料量为 0，则不需要排序，也不选择任何单元。
if target_area > 0
    [~, sensitivity_order] = sort(alpha_i(design_ind), 'descend');
    ranked_design = design_ind(sensitivity_order);
else
    ranked_design = zeros(0, 1);
end

% 首先忽略 AR_max，只按灵敏度前缀近似达到目标体积。
selected = selectClosestArea(elem_area, ranked_design, target_area);
x_new = x;
x_new(design_ind) = 0;
x_new(selected) = 1;

% 统计初始结果中、相对于旧拓扑新增的材料量。
% 新增单元即旧状态为空洞、而新结果中为实心的单元。
added_area = sum(elem_area(selected(~is_solid(selected))));
if old_area == 0
    % 空拓扑没有旧实心面积可作为比例分母，此时允许一次得到 target_area。
    ar_added_area = target_area;
else
    ar_added_area = AR_max * old_area;
end

%% 检查新增比例并进行受限更新
% area_tol 用于过滤面积累计产生的浮点舍入误差。
area_tol = 1e-10 * max(total_area, 1);
if added_area > ar_added_area + area_tol
    % 将全域排序结果拆分为旧空洞和旧实心两个候选列表。
    % 这样新增和保留的选择过程不会互相混淆。
    is_void = ~is_solid(ranked_design);
    void_ind = ranked_design(is_void);

    % required_growth 是目标面积相对旧实心面积的净增长量。
    % 新增面积目标取 AR_max 上限与净增长量中的较大者，再限制在 target_area 内，
    % 以确保先满足目标体积，同时尽量控制单轮新增材料。
    required_growth = max(0, target_area - old_area);
    added_area_target = min(target_area, max(ar_added_area, required_growth));
    add_ind = selectClosestArea(elem_area, void_ind, added_area_target);

    % 已新增的面积由空洞候选提供，剩余面积优先从旧实心候选中保留。
    remaining_area = max(0, target_area - sum(elem_area(add_ind)));
    solid_ind = ranked_design(~is_void);
    keep_ind = selectClosestArea(elem_area, solid_ind, remaining_area);

    % 先清空整个设计作用域，再合并写回新增单元和保留单元。
    x_new(design_ind) = 0;
    x_new(add_ind) = 1;
    x_new(keep_ind) = 1;
end

%% 输出密度
% soft-kill 下应将逻辑变量 x_new 转为 double，并把作用域内的 0
% 替换为 x_min；scope 外保留原始密度，不应用 soft-kill 或 hard-kill。
if use_soft_kill
    x_new = double(x_new);
    x_new(x_new == 0 & scope) = x_min;
end

% 恢复调用者传入时的数组形状，例如二维网格或三维网格。
x_new = reshape(x_new, original_size);
end

%% 辅助函数：选择累计面积最接近目标的灵敏度前缀
function selected = selectClosestArea(elem_area, ranked_candidates, target_area)
% ranked_candidates 已按灵敏度降序排列。
% 该函数构造前缀：0 个候选、前 1 个候选、前 2 个候选……
% 然后选择与 target_area 的绝对面积差最小的前缀。
% 由于单元面积离散，返回的累计面积允许略高于或略低于目标面积。
if isempty(ranked_candidates) || target_area <= 0
    selected = zeros(0, 1);
    return;
end

cumulative_area = [0; cumsum(elem_area(ranked_candidates))];
[~, prefix_count] = min(abs(cumulative_area - target_area));
selected = ranked_candidates(1:prefix_count - 1);
end
