from Bio.PDB import PDBParser
from sklearn.manifold import TSNE
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# ==== Step 1: 加载 protein_binding 值 ====
binding_df = pd.read_csv("OsGID1.txt", sep="\t")
binding_dict = dict(zip(binding_df["No."], binding_df["Protein_binding"]))

# ==== Step 2: 提取 Cα 原子坐标和残基编号 ====
parser = PDBParser()
structure = parser.get_structure("protein", "OsGID1.pdb")
coords = []
binding_values = []

for residue in structure.get_residues():
    if 'CA' in residue:
        res_id = residue.get_id()[1]  # 提取残基编号
        coords.append(residue['CA'].get_coord())
        # 获取绑定值（不存在时用 0 或 np.nan）
        binding_values.append(binding_dict.get(res_id, 0.0))

coords = np.array(coords)
binding_values = np.array(binding_values)

# ==== Step 3: t-SNE 降维 ====
tsne = TSNE(n_components=2, perplexity=30, random_state=423)
coords_2d = tsne.fit_transform(coords)

# ==== Step 4: 可视化 ====
plt.figure(figsize=(8, 6))
sc = plt.scatter(coords_2d[:, 0], coords_2d[:, 1], c=binding_values, cmap='viridis', s=40)
plt.colorbar(sc, label='Protein Binding Value')
# plt.title("2D t-SNE Projection of Protein Residues (Colored by Binding Value)")
# plt.xlabel("t-SNE 1")
# plt.ylabel("t-SNE 2")
plt.tight_layout()
plt.show()


# import pandas as pd
# import numpy as np
# from Bio.PDB import PDBParser
# from scipy.spatial.distance import pdist
# from scipy.cluster.hierarchy import linkage, leaves_list
#
# import seaborn as sns
# import matplotlib.pyplot as plt
#
# # 1. 读取 OsGID1.txt
# df = pd.read_csv('OsGID1.txt', sep='\t', index_col=0)
# residue_ids = df.index.tolist()                     # 文本里所有残基编号
# values_all = df['Protein_binding'].to_dict()        # 编号 -> 值的映射
#
# # 2. 读取 PDB 并映射到文本残基
# parser = PDBParser(QUIET=True)
# structure = parser.get_structure('X', 'OsGID1.pdb')
# chain = structure[0]['A']
#
# pdb_residues = []
# coords = []
# for res in chain:
#     if 'CA' in res:
#         res_id = res.get_id()[1]
#         # 只保留出现在文本列表中的残基
#         if res_id in values_all:
#             pdb_residues.append(res_id)
#             coords.append(res['CA'].coord)
#
# coords = np.array(coords)
# n = len(pdb_residues)
#
# # 构建对应的值数组 —— 保证 coords[i] 对应 residue_ids_present[i]
# values = np.array([values_all[r] for r in pdb_residues])
#
# # 计算凝缩距离向量
# dist_condensed = pdist(coords, metric='euclidean')
#
# # 平均连锁聚类
# Z = linkage(dist_condensed, method='average')
# order = leaves_list(Z)   # 如 [5, 2, 0, 1, 4, 3, …]
#
# # 构建全 NaN 矩阵
# heat = np.full((n, n), np.nan)
# for orig_idx, val in enumerate(values):
#     clustered_row = np.where(order == orig_idx)[0][0]
#     heat[clustered_row, orig_idx] = val
#
# # 绘制
# plt.figure(figsize=(8, 8))
# sns.heatmap(
#     heat,
#     mask=np.isnan(heat),
#     cmap='viridis',
#     cbar_kws={'label': 'Protein_binding 值'},
#     xticklabels=residue_ids,
#     yticklabels=[residue_ids[i] for i in order],
#     square=True
# )
# plt.xlabel('原始残基编号')
# plt.ylabel('聚类后残基编号顺序')
# plt.title('x=原序列；y=聚类序列；仅在对应残基位置显示指标热度')
# plt.tight_layout()
# plt.show()