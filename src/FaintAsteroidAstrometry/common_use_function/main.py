'''
Author: 
ironlionwgHH huanghao_bnu@163.com
Date: 2024-07-10 17:22:31
LastEditors: HuangHao ironlionwg@outlook.com
LastEditTime: 2025-04-01 15:49:39
Description: 
            处理2016HO3观测数据
Copyright (c) 2024 by ironlionwgHH huanghao_bnu@163.com, All Rights Reserved. 
'''


import numpy as np
import pandas as pd
import argparse


from FaintAsteroidAstrometry.main_function.stack_image import generate_file_using_astrometry_gaia, stack_and_mpc_output
from FaintAsteroidAstrometry.main_function.long_exposure import long_exposure_extract
from FaintAsteroidAstrometry.horizon.horizon_file_process import HorizonFile

OUTPUT_CENTER_LENGTH = 100

def init_package(init_file_path_name: str = "./FASTA_311P_20231107.conf"):
    init_param_df = pd.read_csv(init_file_path_name, header=None, comment="#", sep="\\s+")
    key=[]
    value=[]
    for i in init_param_df[0]:
        key.append(i)
    for j in init_param_df[1]:
        value.append(j)
    param_dic=dict(zip(key,value))
    return param_dic


if __name__ == "__main__":
    my_arg = argparse.ArgumentParser('My argument parser')
    my_arg.add_argument('--conf_file_name','-cfn',default='./FASTA.conf',type=str,help='The config file path and name')
    args = my_arg.parse_args()
    
    conf_file_name = args.conf_file_name
    param_dic = init_package(init_file_path_name=conf_file_name)

    if param_dic:
        # ++++++++++++++++++++++++++++++++++++++++ 图像信息 ++++++++++++++++++++++++++++++++++++++++
        # ========== Horizon观测历表文件路径及文件名称 ==========
        obs_eph_file_path: str = param_dic["obs_eph_file_path"]
        obs_eph_file_name: str = param_dic["obs_eph_file_name"]
        # ========== 短时曝光图像路径 ==========
        fit_file_path: str = param_dic["fit_file_path"]
        # ========== 去除拓展名后的短时曝光图像名称及对应格式化格式 ==========
        fit_name_no_suffix_to_fill: str = param_dic["fit_name_no_suffix_to_fill"]
        # ++++++++++++++++++++++++++++++++++++++++ 图像求解信息 ++++++++++++++++++++++++++++++++++++++++
        # ========== 待求解图像的视场最小值、最大值以及匹配恒星时的恒星搜寻匹配半径范围 ==========
        scale_low_am: float = float(param_dic["scale_low_am"])
        scale_high_am: float = float(param_dic["scale_high_am"])
        radius_deg: float = float(param_dic["radius_deg"])

        # ========== 待叠加图像的编号最大值和最小值 ==========
        stack_num_begin: float = float(param_dic["stack_num_begin"])
        stack_num_end: float = float(param_dic["stack_num_end"])
        # ========== 长时间曝光处理图像编号的最大值和最小值 ==========
        streak_num_begin: float = float(param_dic["streak_num_begin"])
        streak_num_end: float = float(param_dic["streak_num_end"])
        # ++++++++++++++++++++++++++++++++++++++++ 选择处理长时曝光还是短时曝光 ++++++++++++++++++++++++++++++++++++++++
        if param_dic["stack_use"] == "True":
            stack_use: bool = True
        elif param_dic["stack_use"] == "False":
            stack_use: bool = False
        else:
            raise ValueError("Please check the paramter of stack_use is %s or %s"%("True", "False"))
        if param_dic["long_exp_use"] == "True":
            long_exp_use: bool = True
        elif param_dic["long_exp_use"] == "False":
            long_exp_use: bool = False
        else:
            raise ValueError("Please check the paramter of long_exp_use is %s or %s"%("True", "False"))
        # ++++++++++++++++++++++++++++++++++++++++ MPC报告格式 ++++++++++++++++++++++++++++++++++++++++
        target_id: str = param_dic["target_id"]
        obs_code_id: str = param_dic["obs_code_id"]
        
        

        # # ++++++++++++++++++++++++++++++++++++++++ 设置叠加序号 ++++++++++++++++++++++++++++++++++++++++
        fit_num_list_list = []
        fit_num_to_process_str:str = param_dic["fit_num_to_process"]
        for fit_num in fit_num_to_process_str.split(","):
            start_num = fit_num.split("_")[0]
            end_num = fit_num.split("_")[1]
            fit_num_list_list.append(list(np.arange(int(start_num),int(end_num)+1)))
            pass

        # ++++++++++++++++++++++++++++++++++++++++ 待参考星历表 ++++++++++++++++++++++++++++++++++++++++
        HO3_horizon_file = HorizonFile(obs_eph_file_path, obs_eph_file_name)

        # ++++++++++++++++++++++++++++++++++++++++     主程序      ++++++++++++++++++++++++++++++++++++++++
        # ++++                                                                                        ++++ 
        # ++++                                                                                        ++++ 
        # ++++                                                                                        ++++ 
        # ++++++++++++++++++++++++++++++++++++++++ 生成交叉星表文件 ++++++++++++++++++++++++++++++++++++++++
        if stack_use:
            # 短时间曝光
            fit_num_list = list(np.arange(stack_num_begin,stack_num_end+1))
            generate_file_using_astrometry_gaia(fit_num_list, fit_file_path, HO3_horizon_file,fit_name_no_suffix_to_fill,
                                                scale_low_am = scale_low_am, scale_high_am = scale_high_am, radius_deg = radius_deg)
            pass
        if long_exp_use:
            # 长时间曝光
            fit_num_list = list(np.arange(streak_num_begin,streak_num_end+1))
            image_processed_num = 0
            for num in fit_num_list:
                if image_processed_num == 0:
                    gaia_query_data_use = long_exposure_extract(fit_path = fit_file_path, 
                                        fit_name = fit_name_no_suffix_to_fill%(num)+".fit",
                                        horizon_file_pd=HO3_horizon_file,
                                        scale_low_am = scale_low_am, scale_high_am = scale_high_am, 
                                        astrometry_radius_deg=radius_deg, gaia_radius_am=radius_deg*60,
                                        criterion_d=15, criterion_n=151,
                                        generate_sim=True, using_astrometry=True)
                else:
                    gaia_query_data = long_exposure_extract(fit_path = fit_file_path, 
                                        fit_name = fit_name_no_suffix_to_fill%(num)+".fit",
                                        horizon_file_pd=HO3_horizon_file,
                                        scale_low_am = scale_low_am, scale_high_am = scale_high_am, 
                                        astrometry_radius_deg=radius_deg, gaia_radius_am=radius_deg*60,
                                        criterion_d=15, criterion_n=151,
                                        generate_sim=True, using_astrometry=True,
                                        input_gaia_data= True, gaia_query_data = gaia_query_data_use)
                image_processed_num += 1
            pass
        # ++++++++++++++++++++++++++++++++++++++++ 叠加图像并输出结果 ++++++++++++++++++++++++++++++++++++++++
        stack_and_mpc_output(fit_num_list_list = fit_num_list_list, fit_file_path = fit_file_path, 
                                sb_horizon_file = HO3_horizon_file, 
                                fit_name_no_suffix_to_fill = fit_name_no_suffix_to_fill,
                                target_id=target_id, obs_code_id=obs_code_id,
                                need_to_stack=True,
                                mm_T_bkg_times = 1)