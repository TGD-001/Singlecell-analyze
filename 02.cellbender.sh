#!/bin/bash

#参数设置
execution_node=$1
mkdir cellbender
outfolder="cellbender"




# 配置文件路径（制表符分隔，3列：样本名 路径 分组）
CONFIG_FILE="config.csv"

# 检查配置文件是否存在
if [ ! -f "$CONFIG_FILE" ]; then
    echo "错误：配置文件 $CONFIG_FILE 不存在！"
    exit 1
fi

# 逐行读取配置文件
while IFS=$'\t' read -r sample_name file_path group || [[ -n "$sample_name" ]]; do
    mkdir -p ./${outfolder}/${sample_name}
    # 跳过表头（如果有）
    if [[ "$sample_name" == "样本名" ]]; then
        continue
    fi
    
    # 生成每个样本的脚本文件名
    script_name="${outfolder}/${sample_name}.sh"
    
    # 写入脚本内容
    cat > "$script_name" << EOF
#!/bin/bash
#PBS -N cellbender-${sample_name}
#PBS -j oe
#PBS -d $(pwd)/${outfolder}/${sample_name}
#PBS -l nodes=1:ppn=8
#PBS -l mem=100gb
#PBS -l walltime=50:00:00
#PBS -q $execution_node

#cellbender安装在conda环境
source /histor/wangxh/tangguodong/miniconda3/etc/profile.d/conda.sh
conda activate cellbender

cellbender remove-background  \
    --input $(pwd)/cellranger/$sample_name/$sample_name/outs/raw_feature_bc_matrix.h5 \
    --output $(pwd)/$outfolder/$sample_name/output.h5 \
    --cpu-threads 8   

sleep 30s
ptrepack --complevel 5 output_filtered.h5:/matrix output_filtered_seurat.h5:/matrix  
EOF
    
    # 添加可执行权限
    chmod +x "$script_name"
    
    # 提交脚本到队列
    qsub "$script_name"
    echo "已生成并提交脚本：$script_name"
done < "$CONFIG_FILE"

echo "所有样本脚本生成并提交完成！"
