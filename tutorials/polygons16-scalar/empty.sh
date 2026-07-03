# 清空 F 文件夹下的所有文件
rm -rf F/*

# 清空 evl 文件夹下除了 evl_0.txt 之外的所有文件
find evl ! -name 'evl_0.txt' -type f -exec rm -f {} +

