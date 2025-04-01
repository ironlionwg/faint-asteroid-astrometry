'''
Author: ironlionwgHH huanghao_bnu@163.com
Date: 2023-06-07 23:17:18
LastEditors: HuangHao ironlionwg@outlook.com
LastEditTime: 2025-03-18 13:46:58
FilePath: /asteroid_observe/src/_using_astrometry.py
Description: 这是默认设置,请设置`customMade`, 打开koroFileHeader查看配置 进行设置: https://github.com/OBKoro1/koro1FileHeader/wiki/%E9%85%8D%E7%BD%AE
'''
'''
 _   _                                     _   _                   _          ____               _
| | | |  _   _    __ _   _ __     __ _    | | | |   __ _    ___   ( )___     / ___|   ___     __| |   ___ 
| |_| | | | | |  / _` | | '_ \   / _` |   | |_| |  / _` |  / _ \  |// __|   | |      / _ \   / _` |  / _ \
|  _  | | |_| | | (_| | | | | | | (_| |   |  _  | | (_| | | (_) |   \__ \   | |___  | (_) | | (_| | |  __/
|_| |_|  \__,_|  \__,_| |_| |_|  \__, |   |_| |_|  \__,_|  \___/    |___/    \____|  \___/   \__,_|  \___|
                                  |___/
'''

import os
'''
Function :
            using_astrometry_net
Description :
            Using Astrometr.net to solve WCS for a fit
Edition  :  Huang Hao/2023.05.18/
Log      :
Input    :
            fit_file_path       str
            fit_file_name       str
            ra_prior            float   |deg
            dec_prior                   |deg
            scale_low                   |arcmin
            scale_high                  |arcmin
            radius                      |deg
            output_file_relative_path_to 
                                str     Where to put the output file(defalut to ./fit_file_path/output_file)
                                        注意此路径是相对于fit_file_path的！！
Return   :
            
func used:
            
Warning  :
            
'''
def using_astrometry_net(fit_file_path: str,
                         fit_file_name: str,
                         ra_prior_deg: float, dec_prior_deg: float,
                         scale_low_am: float, scale_high_am: float,
                         radius_deg: float,
                         output_file_path_to: str = "./output_file/",) -> None:
    path_root = os.getcwd()
    # ++++++++++++++++++++++++++++++++++++++++ 进入到fits文件所在的路径 ++++++++++++++++++++++++++++++++++++++++
    os.chdir("%s"%(fit_file_path))   #进到工作文件夹
    if not os.path.exists(output_file_path_to):
        os.makedirs(output_file_path_to)
    # ++++++++++++++++++++++++++++++++++++++++ Run the astrometry command ++++++++++++++++++++++++++++++++++++++++
    # astrometry_command_root = "solve-field --overwrite -u 'aw' "+\
    #                           "--scale-low %f --scale-high %f "%(scale_low_am, scale_high_am)+\
    #                           "--ra %f, --dec %f"%(ra_prior_deg, dec_prior_deg)+\
    #                           ", --radius %f %s"%(radius_deg, fit_file_name)
                              
    # ========== 不绘制图像 ==========
    astrometry_command_root = "solve-field --overwrite -p -u 'aw' "+\
                              "--scale-low %f --scale-high %f "%(scale_low_am, scale_high_am)+\
                              "--ra %f, --dec %f"%(ra_prior_deg, dec_prior_deg)+\
                              ", --radius %f %s"%(radius_deg, fit_file_name)
    print("test20250302\n",astrometry_command_root)
    os.system(astrometry_command_root)
    
    # ++++++++++++++++++++++++++++++++++++++++ 将新生成的文件转移至新文件夹中 ++++++++++++++++++++++++++++++++++++++++
    fit_name_no_suffix = fit_file_name.split(".")[0]
    astrometry_suffix_list = [".axy",".corr",".match",".new",".rdls",".solved",".wcs","-indx.xyls","-indx.png","-ngc.png","-objs.png"]
    for suffix in astrometry_suffix_list:
        file_name = ("%s%s")%(fit_name_no_suffix, suffix)
        new_file_path_name = os.path.join(output_file_path_to, file_name)
        os.system("mv %s %s"%(file_name, new_file_path_name))
    # ========== 回到调用函数时的路径 ==========
    os.chdir("%s"%(path_root))   #进到工作文件夹
    pass