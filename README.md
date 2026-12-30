# VOP-Compression-MATLAB
MATLAB implementation of Eq. (9) in Eichfelder and Gebhardt (2011) for virtual observation point (VOP) compression.
#代码均匀GPT-Astra6.3生成
# 复现 Eichfelder 与 Gebhardt（2011）VOP 算法
论文 DOI 10.1002/mrm.22927，第 1472 页 Step 0–4 和公式（9）。按谱范数限制累积修正矩阵，采用迭代可行解。多矩阵情况下不保证最小范数或最少 VOP。

## 运行
解压后在 MATLAB 中进入 VOP 文件夹，运行 demo_vop。先核对论文算例，再比较 fixture.mat 的八通道结果和散点图。当前环境只运行了 Python 独立参考实现，输出见 results.txt。用 NumPy 和 SciPy 运行 python reference.py 可重新生成测试数据。合成数据没有物理单位。若重新生成，BLAS 和随机数库版本可能影响数值。

## 换成自己的数据
已有复数 Q10g 时直接用 Q，尺寸为 8×8×N，每页为一个有效位置。若有实数表格，先按表头选取数据列，删除坐标列并保留原行号对应关系。X 必须是 N×128，逐行按 Re00 Im00 Re01 Im01 … Re07 Im07 Re10 Im10 … Re77 Im77 排列。列顺序不同需要先重排。不要把无效区域的 NaN 直接填零。保留全部需要监控的位置，裁剪 ROI 会改变峰值的定义。

```matlab
Q = from_pairs(X,8);  % 已有复数 Q 则跳过
[A,g,info] = vop2011(Q,0.05);
w = exp(1i*pi/4*(0:7).')/sqrt(8);
report = check_vop(Q,A,g,info,w);
save('myVOP.mat','A','g','info','-v7.3');
% 后续仅用 A 计算静态激励的 VOP 峰值
s = zeros(size(A,3),1);
for k=1:numel(s)
    s(k)=real(w'*A(:,:,k)*w);
end
peakVOP=max(s)
```

g(n) 是第 n 个位置的分组号，info.core(k) 是第 k 组核心的原始矩阵索引。check_vop 逐个验证 A(:,:,g(n))-Q(:,:,n) 半正定，再核对激励。允许 1e-9 倍全局最大特征值的浮点误差。用仿真软件中的已知的非零相对相位激励核对未压缩结果，尤其注意通道顺序、相位符号、峰值或 RMS 和功率归一化。Hermitian 检查无法识别整体转置。单位二范数不一定对应 1 W accepted。若输入已完成 10 g 平均，无需再平均。时间变化的波形要先对每个矩阵的 SAR 按时间加权平均，再跨矩阵取最大值。

## 范围和规模
u = ratio × max_n λmax(Qn)。单位范数激励下峰值高估最多为 u，任意 w 下上界为 u × ||w||²。这个界只适用于输入矩阵所代表的模型。研究复现代码未经临床验证。
这是内存版。1340 万个 8×8 complex double 矩阵本身约 13.72 GB，表格转换还需要额外内存。建议先用几千个有效位置测试。大规模精确复现需每轮分块计算相对于同一全局核心的距离，再全局排序和更新。独立分块压缩后合并会改变分组。不可将小样本结果当成全模型上界。
