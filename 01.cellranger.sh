#!/bin/bash

#参数设置
execution_node=$1
mkdir cellranger
outfolder="cellranger"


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
#PBS -N cellranger-${sample_name}
#PBS -j oe
#PBS -d $(pwd)/${outfolder}/${sample_name}
#PBS -l nodes=1:ppn=1
#PBS -l mem=100gb
#PBS -l walltime=20:00:00
#PBS -q $execution_node

cellranger count --id=${sample_name} \
  --fastqs=${file_path} \
  --sample=${sample_name} \
  --transcriptome=/histor/wangxh/tangguodong/singlecell/newlocustgenome/Locustgenome \
  --create-bam=true \
  --include-introns=true
EOF
    
    # 添加可执行权限
    chmod +x "$script_name"
    
    # 提交脚本到队列
    qsub "$script_name"
    echo "已生成并提交脚本：$script_name"
done < "$CONFIG_FILE"

echo "所有样本脚本生成并提交完成！"
