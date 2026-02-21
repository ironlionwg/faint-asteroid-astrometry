<!--
 * @Author: HuangHao ironlionwg@outlook.com
 * @Date: 2023-11-09 19:33:27
 * @LastEditors: HuangHao ironlionwg@outlook.com
 * @LastEditTime: 2026-02-21 15:59:27
 * @Description: 
 * 
 * Copyright (c) 2023 by HuangHao ironlionwg@outlook.com, All Rights Reserved. 
-->

[toc]
Version Log
# Version number
**Change**:
**File**:
1. File name_function name
    Change Description
**Software function**(What function has been added, moved):
Description



# V0
## V0.0.3
### V0.0.3.20250529
- 将交叉文件输出增添FLUX，BACKGROUND列，可以用此信息与星等进行比对；也给出了交叉星表之间的距离

### V0.0.3.20250429
- 恒星匹配文件：重新整理了列内容以及文件的读取方式
### V0.0.3.20250428
- 将匹配的星表文件输出结果增加了自行、视差以及视向速度的信息

### V0.0.3.20250401_2
- 增加了可以直接调用的函数，可以实现叠加功能，在/src/FASTA/common_use_function
- 调整了代码的函数命名，去掉了每个函数文件前面的下划线
- 以此版本为基准进行了第一次pypi发布
### V0.0.3.20240812
**Software function**(What function has been added, moved):
1. 在最后的叠加程序增加了log文件的书写 stack_image.py
2. 在输出MPC报告格式文件的时候可以手动传入目标编号以及测站编号

## V0.0.2
### V0.0.2.20240812
**Software function**(What function has been added, moved):
1. 修改了在完成长时间曝光图像处理后将星表交叉结果复制到output文件夹中的过程long_exposure.py
2. 将处理长时间曝光的软件更改为只使用第一张图像参考gaia星表的功能 long_exposure.py _streak_process.py
**What to do**
1. 需要进一步整理代码，编写注释
2. 在图像处理过程中还需要对一些参数的设置进行进一步的研究，特别是在长曝光图像的处理上

## V0.0.1
### V0.0.1.20240807
**Software function**(What function has been added, moved):
1. 在之前已经处理过了2016HO3观测数据并发表文章
**What to do**
1. 需要进一步整理代码，编写注释
2. 在图像处理过程中还需要对一些参数的设置进行进一步的研究，特别是在长曝光图像的处理上