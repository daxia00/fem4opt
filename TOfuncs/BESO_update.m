function x_new = BESO_update(x, alpha_i, vol_new, passive, AR_max, x_min, elem_area)
%BESO_UPDATE 执行一次 BESO 拓扑优化中的设计变量更新。
%
%   x_new = BESO_update(x, alpha_i, vol_new)
%   x_new = BESO_update(x, alpha_i, vol_new, passive, AR_max, ...
%                       x_min, elem_area)
%
% 输入：
%   x             - 当前设计变量，每个单元一个值
%   alpha_i       - 单元灵敏度数，定义为目标函数对该单元密度的负导数
%                   alpha_i = -dJ/dx_i；函数按降序优先选择较大的值
%   vol_new       - 目标材料量；传入 elem_area 时为面积，否则为单元数
%   passive       - 非设计域掩码；true 表示不参与更新，默认全 false
%   AR_max        - 每轮新增材料量/当前实心材料量的参考比例，默认 0.2；
%                   离散单元可能使实际比例略微越过该值
%   x_min         - soft-kill 空洞残余密度；有效实数标量须在 (0,1) 内，
%                   默认 [] 表示 hard-kill；空值或非法值也按 hard-kill 处理
%   elem_area     - 单元面积权重；默认全 1，此时材料量按单元数计算
% 输出：
%   x_new         - 更新后的设计变量；hard-kill 保留 x 的类型，soft-kill
%                   转为 double 以表示非整数的 x_min
%
% 背景与算法原理：
%   BESO 是 Bi-directional Evolutionary Structural Optimization（双向渐进
%   结构优化），属于结构拓扑优化方法。与只删除材料的 ESO 不同，
%   BESO 可在同一迭代中双向调整拓扑：从实心区删除性能贡献较低的单元，
%   并向空洞区添加性能贡献较高的单元。单元的取舍依据目标函数灵敏度，
%   同时受材料用量约束。完整 BESO 还包括有限元分析、灵敏度更新和外层
%   迭代/收敛判断；本函数只负责其中一次设计变量更新。
%
%   本函数使用 BESO 的灵敏度数 alpha_i = -dJ/dx_i，其中 J 是待优化目标，
%   x_i 是第 i 个单元的密度。最小化柔度时，dC/dx_i 通常为负，因此对应的
%   alpha_i 通常为正；数值越大表示增加该单元材料对降低目标函数越有利。
%   函数按 alpha_i 降序排序，调用者应传入负导数，而不是原始导数 dJ/dx_i。
%
%   更新时先对设计域单元按 alpha_i 降序排列，选取累计材料量最接近目标的
%   排序前缀。若由此产生的新增材料偏离 AR_max 对应的新增量目标，则在旧
%   空洞中重新选取累计面积最接近该目标的前缀，再从旧实心单元中补足目标。
%   这是本函数的更新策略，不代表所有 BESO 实现都采用相同的离散选取规则。
%
% 材料量说明：
%   提供 elem_area 时，目标量及新增比例都按 sum(elem_area .* density) 计算。
%   对二维三角网格，这个量是面积；若单元厚度为常数，它与实际体积成比例。
%   不提供 elem_area 时，每个单元权重为 1，vol_new 和新增量均按单元数计。
%   单元不能拆分，故非均匀网格下通常只能近似达到 vol_new。soft-kill 会把
%   被删除单元的输出密度设为有效的 x_min；因此输出需转为 double。

%% 默认参数
% 允许逐个省略末尾选项。默认面积全为 1，旧式按单元数的调用仍然有效。
if nargin < 4 || isempty(passive)
    passive = false(size(x));
end
if nargin < 5 || isempty(AR_max)
    AR_max = 0.2;
end
if nargin < 6 || isempty(x_min)
    x_min = [];
end
if nargin < 7 || isempty(elem_area)
    elem_area = ones(size(x));
end

%% 输入检查及向量化
% BESO 的灵敏度、掩码和面积都必须与设计变量逐单元对应。
original_size = size(x);
if (~isnumeric(x) && ~islogical(x)) || ...
        ~isreal(x) || any(~isfinite(x(:))) || ...
        numel(alpha_i) ~= numel(x) || numel(passive) ~= numel(x) || ...
        numel(elem_area) ~= numel(x)
    error('BESO_update:InvalidArraySize', ...
        'x_old, alpha_i, passive, and elem_area must have matching finite arrays.');
end
if ~isnumeric(alpha_i) || ~isreal(alpha_i) || any(~isfinite(alpha_i(:)))
    error('BESO_update:InvalidSensitivity', ...
        'alpha_i must contain finite real sensitivities.');
end
if ~isnumeric(elem_area) || ~isreal(elem_area) || ...
        any(~isfinite(elem_area(:))) || any(elem_area(:) <= 0)
    error('BESO_update:InvalidElementArea', ...
        'elem_area must contain finite positive element areas.');
end
if ~isnumeric(passive) && ~islogical(passive)
    error('BESO_update:InvalidPassiveMask', 'passive must be a logical mask.');
end
if islogical(passive)
    passive = passive(:);
else
    if any(~isfinite(passive(:))) || ...
            any(passive(:) ~= 0 & passive(:) ~= 1)
        error('BESO_update:InvalidPassiveMask', ...
            'passive must contain only logical or 0/1 values.');
    end
    passive = logical(passive(:));
end
if ~isnumeric(vol_new) || ~isscalar(vol_new) || ~isreal(vol_new) || ...
        ~isfinite(vol_new) || vol_new < 0
    error('BESO_update:InvalidTargetVolume', ...
        'vol_new must be a finite nonnegative scalar.');
end
if ~isnumeric(AR_max) || ~isscalar(AR_max) || ~isreal(AR_max) || ...
        ~isfinite(AR_max) || AR_max < 0
    error('BESO_update:InvalidAdditionRatio', ...
        'AR_max must be a finite nonnegative scalar.');
end
% 只有 (0,1) 内的有限实数才表示 soft-kill；缺省、空值或非法值均回退
% 到 hard-kill。短路判断可避免对非数值或非标量输入执行数值比较。
use_soft_kill = isnumeric(x_min) && isscalar(x_min) && isreal(x_min) && ...
    isfinite(x_min) && x_min > 0 && x_min < 1;
if use_soft_kill
    x_threshold = (1 + x_min) / 2;
else
    x_min = 0;
    x_threshold = 0.5;
end

% 统一转为列向量，方便用单元编号索引；最后再恢复 x 原来的形状。
x = x(:);
alpha_i = alpha_i(:);
elem_area = elem_area(:);

% soft-kill 时用残余密度与实心值 1 的中点区分旧空洞和实心单元；
% hard-kill 时用 0.5 区分。二值化后仍转换为输入 x 的类型。
x = cast(x > x_threshold, 'like', x);

% passive 单元不参与体积目标和灵敏度排序；更新时保留其二值化后的状态。
design_ind = find(~passive);
design_area = elem_area(design_ind);
total_area = sum(design_area);
x_design = x(design_ind);

% 当前实心面积是新增比例的基准。设计域总面积用于检查目标是否可达。
old_area = sum(design_area .* x_design);
% 面积计算涉及浮点数。该容差按设计域面积缩放；max(...,1) 同时提供
% 最小绝对容差，避免总面积很小时容差也趋近于机器零。
area_tol = 1e-10 * max(total_area, 1);
% 只把超过设计域面积且超出量大于数值容差的目标视为非法。
if vol_new > total_area + area_tol
    error('BESO_update:TargetExceedsDesignArea', ...
        'vol_new cannot exceed the total area of the design domain.');
end
% 若目标仅因浮点误差略高于总面积，就截到物理上可达到的最大面积。
target_area = min(vol_new, total_area);

%% 初始按全域灵敏度排序选取目标面积
% 先忽略新增比例限制，按全体设计单元的灵敏度排名，选出最接近目标面积
% 的组合；如果这一步的新增面积超限，后续再执行受限更新。
if target_area > 0
    [~, sensitivity_order] = sort(alpha_i(design_ind), 'descend');
    ranked_design = design_ind(sensitivity_order);
else
    ranked_design = zeros(0, 1);
end
selected = selectClosestArea(elem_area, ranked_design, target_area);
x_new = x;
x_new(design_ind) = 0;
x_new(selected) = 1;

added_area = sum(elem_area(selected(x(selected) == 0)));
if old_area == 0
    % 若从空设计仍按“新增面积/当前面积”计算，会得到零上限而无法启动。
    ar_added_area = target_area;
else
    ar_added_area = AR_max * old_area;
end

%% 新增面积偏离目标时，按最近面积重新选择
% 两个面积通过求和得到，比较时加 area_tol，避免舍入误差把“刚好达标”
% 误判成超限并触发不必要的重选。AR_max 是新增面积的目标比例，不作为
% 严格上限；离散单元面积可能使所选新增面积略高于或低于该目标。
if added_area > ar_added_area + area_tol
    void_ind = ranked_design(x(ranked_design) == 0);
    % 若目标体积要求的净新增量高于 AR_max 对应值，就以净新增量为目标；
    % 否则以 AR_max 对应值为目标。选择最近前缀，允许离散面积略微越界。
    required_growth = max(0, target_area - old_area);
    added_area_target = min(target_area, max(ar_added_area, required_growth));
    add_ind = selectClosestArea(elem_area, void_ind, added_area_target);
    added_area = sum(elem_area(add_ind));

    % 新增后还需保留多少面积，便从旧实心单元中按灵敏度选取最接近的组合。
    remaining_area = max(0, target_area - added_area);
    solid_ind = ranked_design(x(ranked_design) == 1);
    keep_ind = selectClosestArea(elem_area, solid_ind, remaining_area);

    x_new(design_ind) = 0;
    x_new(add_ind) = 1;
    x_new(keep_ind) = 1;
end

% soft-kill 的 x_min 是非整数，只有在此分支才将 x_new 转为 double；
% hard-kill 不做类型转换，空洞保持 0。passive 单元不在此处改写。
if use_soft_kill
    x_new = double(x_new);
    x_new(x_new == 0 & ~passive) = x_min;
end
x_new = reshape(x_new, original_size);
end

function selected = selectClosestArea(elem_area, ranked_candidates, target_area)
% 对已按灵敏度降序排列的候选单元，选累计面积最接近目标的前缀。
% 选择目标是“最接近”而非“不超过”，所以结果可略高于或低于 target_area。
% 主流程用同一规则匹配总体积目标和新增面积目标，避免维护两套相似排序逻辑。
if isempty(ranked_candidates) || target_area <= 0
    selected = zeros(0, 1);
    return;
end
% 第一个累计值 0 表示一个单元也不选；其余值依次对应前 k 个候选单元。
cumulative_area = [0; cumsum(elem_area(ranked_candidates))];
[~, prefix_count] = min(abs(cumulative_area - target_area));
selected = ranked_candidates(1:prefix_count - 1);
end
