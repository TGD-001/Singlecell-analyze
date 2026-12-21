#!/bin/bash

# 定义输出的配置文件
ExpInformation="config.csv"

# 清空输出文件（如果存在）
> "$ExpInformation"


# 遍历当前目录下的文件夹
for dir in $(ls -d */ 2>/dev/null); do
    # 去除文件夹名末尾的斜杠
    dir_name=$(echo "$dir" | sed 's#/$##')
    
    # 获取样本名（即文件夹名）
    sample_name="$dir_name"
    
    # 获取文件路径（当前目录下的文件夹路径）
    file_path="$(pwd)/$dir_name"
    
    # 获取样本所属组（-之前的部分）
    group=$(echo "$dir_name" | cut -d '_' -f 1)
    
    # 将信息写入配置文件
    echo -e "$sample_name\t$file_path\t$group" >> "$ExpInformation"
done

echo "配置文件 $ExpInformation 生成成功！"
