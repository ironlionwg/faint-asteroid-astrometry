'''
Author: ironlionwgHH huanghao_bnu@163.com
Date: 2023-11-13 20:14:59
LastEditors: ironlionwgHH huanghao_bnu@163.com
LastEditTime: 2023-11-22 09:21:46
Description: 

Copyright (c) 2023 by ironlionwgHH huanghao_bnu@163.com, All Rights Reserved. 
'''

'''
 _   _                                     _   _                   _          ____               _
| | | |  _   _    __ _   _ __     __ _    | | | |   __ _    ___   ( )___     / ___|   ___     __| |   ___ 
| |_| | | | | |  / _` | | '_ \   / _` |   | |_| |  / _` |  / _ \  |// __|   | |      / _ \   / _` |  / _ \
|  _  | | |_| | | (_| | | | | | | (_| |   |  _  | | (_| | | (_) |   \__ \   | |___  | (_) | | (_| | |  __/
|_| |_|  \__,_|  \__,_| |_| |_|  \__, |   |_| |_|  \__,_|  \___/    |___/    \____|  \___/   \__,_|  \___|
                                  |___/
'''
import numpy as np
import math
import os
'''
Function :
            二维高斯提取质心
Description :
            
Edition  :  Huang Hao/2023.06.20/
Log      :
Input    :
            x_pixel_list            x方向像素号列表
            y_pixel_list            y方向像素号列表
            intensity               星像强度矩阵，横轴为x方向，纵轴为y方向,即索引方法为intensity[y][x]
            threshold               阈值
Return   :
            x_centroid, y_centroid  形心像素坐标
            sigma                   星像轮廓标准差
func used:
            
Warning  :
            
'''
def centroid_gaussian_fit_method(x_pixel_list,y_pixel_list,intensity,threshold):
    y = np.zeros((len(x_pixel_list)*len(y_pixel_list),1))
    A = np.zeros((len(x_pixel_list)*len(y_pixel_list),4))


    for i in range(len(x_pixel_list)):
        for j in range(len(y_pixel_list)):
            y[i*len(y_pixel_list)+j][0] = math.log(intensity[j][i])
            A[i*len(y_pixel_list)+j][0] = x_pixel_list[i]**2+y_pixel_list[j]**2
            A[i*len(y_pixel_list)+j][1] = x_pixel_list[i]
            A[i*len(y_pixel_list)+j][2] = y_pixel_list[j]
            A[i*len(y_pixel_list)+j][3] = 1
    A_T = np.transpose(A)
    A_TA = np.matmul(A_T,A)
    y_new = np.matmul(A_T,y)
    A_new = A_TA
    x = np.matmul(np.linalg.inv(A_new),y_new)
    x_centroid = -x[1][0]/(2*x[0][0])
    y_centroid = -x[2][0]/(2*x[0][0])
    sigma = np.sqrt(-0.5/x[0][0])
    I0 = 2*np.pi*sigma**2*np.e**(x[3][0]+(x_centroid**2+y_centroid**2)/2/sigma**2)
    
    
    return x_centroid,y_centroid,sigma,I0


if __name__ == "__main__":
    from astropy.io import fits
    from matplotlib import pyplot as plt
    # ++++++++++++++++++++++++++++++++++++++++ 分别读取python叠加和小行星叠加的图像 ++++++++++++++++++++++++++++++++++++++++
    stack_begin_end_id = "62_81"
    python_dir = "/mnt/e/study/codefield/program/NEO/asteroid_observe/observe_fits/xinglong/216/2016HO3/geliang_bfosc_2016HO3_20230325/geliang_bfosc/stack_image/"
    hdul_python = fits.open(os.path.join(python_dir,"%s_python_stack_small.fit"%(stack_begin_end_id)))
    astrometrica_dir = "/mnt/e/study/codefield/program/NEO/asteroid_observe/observe_fits/xinglong/216/2016HO3/geliang_bfosc_2016HO3_20230325/geliang_bfosc_astrometrica/tailor_fig/"
    hdul_astrometrica = fits.open(os.path.join(astrometrica_dir,"%s_sub.fits"%(stack_begin_end_id)))
    
    
    
    def statistical_analyse(hdul):
        # ++++++++++++++++++++++++++++++++++++++++ x,y方向的像素号以及强度矩阵 ++++++++++++++++++++++++++++++++++++++++
        x_list_python = list(np.arange(90,110,1)); y_list_python = list(np.arange(90,110,1))
        intensity_python = np.float64(np.array(hdul[0].data))[90:110, 90:110]
        min_array = np.min(intensity_python) - 1
        # intensity_python -= min_array
        x_centroid,y_centroid,sigma,I0 = centroid_gaussian_fit_method(x_list_python,y_list_python,intensity_python,0)
        print(np.std(intensity_python))
        
    statistical_analyse(hdul_python)
    statistical_analyse(hdul_astrometrica)
        
    
    