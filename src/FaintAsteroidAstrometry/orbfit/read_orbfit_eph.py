'''
 _   _                                     _   _                   _          ____               _
| | | |  _   _    __ _   _ __     __ _    | | | |   __ _    ___   ( )___     / ___|   ___     __| |   ___ 
| |_| | | | | |  / _` | | '_ \   / _` |   | |_| |  / _` |  / _ \  |// __|   | |      / _ \   / _` |  / _ \
|  _  | | |_| | | (_| | | | | | | (_| |   |  _  | | (_| | | (_) |   \__ \   | |___  | (_) | | (_| | |  __/
|_| |_|  \__,_|  \__,_| |_| |_|  \__, |   |_| |_|  \__,_|  \___/    |___/    \____|  \___/   \__,_|  \___|
                                  |___/
'''

import numpy as np
import os
from astropy import coordinates
from astropy import units as u


class ReadOrbfitEph():
    def __init__(self, objname, orbfit_file_dir):
        self.objname = objname
        self.orbfit_file_dir = orbfit_file_dir
        # 没有后缀名的路径，如./.../2019 VL5,方便后续加入各种文件的后缀名
        self.no_suffix_path = os.path.join(self.orbfit_file_dir, self.objname)
    
    # time_utc  str     utc格式时间 e.g.2022/11/04 13:00:00 UTC
    def write_oop_file(self, time_utc, time_utc_end):
        # 本质上是在22行后增加时间
        # 	.epoch.start = CAL 2022/11/04 13:00:00 UTC
        # 	.epoch.end = CAL 2022/11/05 00:00:00 UTC
        # 写入22行之前的文字
        #===============================================================================#
        # 给出.oop.reference文件所在路径 e.g. ./2019 VL5/2019 VL5.oop.reference
        oop_reference_file = open(self.no_suffix_path + ".oop.reference","r")
        oop_reference_file_list = oop_reference_file.readlines()
        oop_reference_file.close()
        #===============================================================================#
        # 给出.oop文件所在路径 e.g. ./2019 VL5/2019 VL5.oop
        oop_file = open(self.no_suffix_path + ".oop","w")
        for i in range(22):
            oop_file.write(oop_reference_file_list[i])
        #===============================================================================#
        # 写入起止时间(同一时刻)
        oop_file.write("    .epoch.start = CAL " + time_utc + "\n")
        oop_file.write("    .epoch.end = CAL " + time_utc_end + "\n")
        # 写入22行之后的文字
        for i in range(22,len(oop_reference_file_list)):
            oop_file.write(oop_reference_file_list[i])
        oop_file.close()
        
        pass
    
    # 执行计算orbfit历表的操作
    def run_the_oop_file(self):
        cwd = os.getcwd()
        
        sh_file = open(self.objname + ".sh","w")
        sh_file.write("cd "+self.orbfit_file_dir+"\n")
        sh_file.write("echo " + self.objname + " | orbfit.x"+"\n")
        sh_file.write("cd "+cwd+"\n")
        sh_file.close()
        os.system("./"+self.objname + ".sh")
        pass
        
    # 读入坐标数据
    # 输出：data_array  横向矩阵信息，time,ra_hms,dec_dms,app_mag,azi,ele
    def read_orbfit_eph_sphere(self):
        orbfit_sphere_file = open(self.no_suffix_path + ".oep","r")
        orbfit_sphere_file_list = orbfit_sphere_file.readlines()
        # 判断数据从第几行开始
        start_line = 0
        while "=" not in orbfit_sphere_file_list[start_line]:
            start_line += 1    
        start_line += 1         #实际上现在是判断"="所在的行数
        start_line += 1         #为数据开始的行数
        
        data_lines = len(orbfit_sphere_file_list) - start_line + 1
        
        time_info_list = []; ra_hms_list = []; dec_dms_list = [];
        app_mag_list = []; azi_list = []; ele_list = []
        for line_num in range(start_line-1, len(orbfit_sphere_file_list)):
            #每行的数据
            data_per_line = orbfit_sphere_file_list[line_num]
            #提取对应数据(str格式)
            time_info_list.append(data_per_line[:34+2])
            ra_hms_list.append(data_per_line[34+2:49+2])
            dec_dms_list.append(data_per_line[49+2:62+2])
            app_mag_list.append(data_per_line[62+2:68+2])
            azi_list.append(data_per_line[68+2:77+4])
            ele_list.append(data_per_line[77+4:86+4])
        
        # data_array,每一列为对应数据
        data_array = np.array(time_info_list).reshape(data_lines,1)
        data_array = np.hstack(( data_array, np.array(ra_hms_list).reshape(data_lines,1) ))
        data_array = np.hstack(( data_array, np.array(dec_dms_list).reshape(data_lines,1) ))
        data_array = np.hstack(( data_array, np.array(app_mag_list).reshape(data_lines,1) ))
        data_array = np.hstack(( data_array, np.array(azi_list).reshape(data_lines,1) ))
        data_array = np.hstack(( data_array, np.array(ele_list).reshape(data_lines,1) ))
        orbfit_sphere_file.close()
        
        return data_array
    
    def calculate_eph_at_specific_time(self, time_utc, time_utc_end):
        self.write_oop_file(time_utc, time_utc_end)
        self.run_the_oop_file()
        eph_array = self.read_orbfit_eph_sphere()
        
        return eph_array
    
    # 2022-11-15T10:48:36.19 >>> 2022/11/04 13:00:00 UTC
    def transform_ccd_time2orbfit_time(self, ccd_time):
        year = ccd_time[:4]; month = ccd_time[5:7]; day = ccd_time[8:10]
        hour = ccd_time[11:13]; minute = ccd_time[14:16]; second = ccd_time[17:]
        
        orbfit_time = year + "/" + month + "/" + day + " " + \
                      hour + ":" + minute + ":" + second + " UTC"
        
        return orbfit_time
        
if __name__ == "__main__":
    VL5_2019 = ReadOrbfitEph("2019VL5", "./../orbfit_file/2019VL5/")
    eph_array = VL5_2019.calculate_eph_at_specific_time("2022/11/15 10:48:36.700 UTC", "2022/11/15 10:48:36.700 UTC")
    orbfit_ra = eph_array[0][1]; orbfit_dec = eph_array[0][2]
    orbfit_icrs = coordinates.SkyCoord(orbfit_ra+orbfit_dec, unit=(u.hourangle, u.deg))
    print(orbfit_icrs.ra.deg, orbfit_icrs.dec.deg)
    print(orbfit_ra, orbfit_dec)