import anndata
anndata.settings.allow_write_nullable_strings = True

from samap import SAMAP

fn1 = '/histor/wangxh/tangguodong/singlecell/data/download_sn_data/SAMap_data/human.h5ad'
fn2 = '/histor/wangxh/tangguodong/singlecell/data/download_sn_data/SAMap_data/mouse.h5ad'
fn3 = '/histor/wangxh/tangguodong/singlecell/data/download_sn_data/SAMap_data/locust.h5ad'

filenames = {'hu':fn1,'mo':fn2,'lo':fn3}
sm = SAMAP(filenames, f_maps = '/histor/wangxh/tangguodong/singlecell/data/originfile/agat_test/maps/')

sm.run()
samap = sm.samap

import matplotlib.pyplot as plt
sm.scatter()
plt.savefig("/histor/wangxh/tangguodong/singlecell/data/download_sn_data/SAMap_data/scatter.png")



#保存对象
sm.samap.adata.write_h5ad('/histor/wangxh/tangguodong/singlecell/data/download_sn_data/SAMap_data/result/samap_combined.h5ad')

import scanpy as sc

annData = sc.read_h5ad("/histor/wangxh/tangguodong/singlecell/data/download_sn_data/SAMap_data/result/samap_combined.h5ad")

#设置图片保存路径
sc.settings.figdir = '/histor/wangxh/tangguodong/singlecell/data/download_sn_data/SAMap_data/result/'
sc.pl.umap(annData, color=['species'], title='UMAP projection colored by species', size=10, save='_species_projection.pdf')

#查看基因表达分布示意图
sc.pl.umap(annData, color='lo_LG16426', title='LG16426 of lo',size=5,save='_LG16426_projection.pdf')

#绘制桑葚图
import networkx as nx
import umap
from scipy.sparse import csr_matrix
import seaborn as sns
import holoviews as hv
from samap import get_mapping_scores
keys = {'hu':'annotation_level1','mo':'annotation','lo':'new_celltype'}
D,MappingTable = get_mapping_scores(sm,keys,n_top = 0)

output_dir = '/histor/wangxh/tangguodong/singlecell/data/download_sn_data/SAMap_data/result/'
D.to_csv(output_dir + 'D_mapping.tsv', sep='\t')
MappingTable.to_csv(output_dir + 'MappingTable.tsv', sep='\t')

import plotly.io as pio

fig = sankey_plot(MappingTable, align_thr=0.05, species_order=['hu', 'mo', 'lo'])
pio.write_html(fig, '/histor/wangxh/tangguodong/singlecell/data/download_sn_data/SAMap_data/result/sankey.html')
pio.write_image(fig, '/histor/wangxh/tangguodong/singlecell/data/download_sn_data/SAMap_data/result/sankey.pdf')


#绘制细胞相似性热图
import seaborn as sns

sns.set(style="white")


import matplotlib.pyplot as plt

plt.figure(figsize=(30, 25))

sns.heatmap(
    MappingTable,
    annot=True,
    fmt=".1f",                  # 只保留一位小数,数字更短
    cmap="coolwarm",
    linewidths=0,
    cbar_kws={"label": "Similarity Score"},
    annot_kws={"size": 4},      # 字号尽量小
)

plt.title("Similarity Heatmap between Clusters", fontsize=18)  # 增大标题字体大小
plt.xlabel("Clusters", fontsize=16)  # 增大X轴标签字体大小
plt.ylabel("Clusters", fontsize=16)  # 增大Y轴标签字体大小
 
# 设置坐标轴刻度标签的字体大小
plt.xticks(fontsize=12)
plt.yticks(fontsize=12)
 
# 保存可视化文件
plt.savefig("samap_heatmap.pdf", format="pdf", bbox_inches="tight")















