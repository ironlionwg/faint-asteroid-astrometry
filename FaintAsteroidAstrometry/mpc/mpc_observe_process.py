'''
Author: ironlionwgHH huanghao_bnu@163.com
Date: 2023-06-28 16:05:13
LastEditors: ironlionwgHH huanghao_bnu@163.com
LastEditTime: 2024-08-07 17:10:52
FilePath: /asteroid_observe/src/mpc/mpc_observe_process.py
Description: 这是默认设置,请设置`customMade`, 打开koroFileHeader查看配置 进行设置: https://github.com/OBKoro1/koro1FileHeader/wiki/%E9%85%8D%E7%BD%AE
'''
import sys
sys.path.append("/mnt/e/study/codefield/program/NEO/asteroid_observe/src")
from astropy.time import Time
from astropy.coordinates import SkyCoord
import numpy as np
import random
from FaintAsteroidAstrometry.horizon._horizon_file_process import HorizonFile

def genertate_mpc_report(time_utc_isot, ra_deg, dec_deg, MPC_code="327"):
    # 转换成MPC时间格式
    date_time_utc = Time(time_utc_isot, format="isot", scale="utc").datetime
    year = date_time_utc.year; month = date_time_utc.month; day = date_time_utc.day
    h = date_time_utc.hour; m = date_time_utc.minute; s = date_time_utc.second
    hour = h + m / 60 + s / 3600
    day += hour / 24
    # 转换坐标
    icrs_deg = SkyCoord(ra_deg, dec_deg, frame='icrs', unit='deg')
    ra_hms = icrs_deg.ra.hms
    dec_dms = icrs_deg.dec.dms
    ra_h = int(ra_hms[0]); ra_m = int(ra_hms[1]); ra_s = ra_hms[2]
    dec_d = int(dec_dms[0]); dec_m = int(dec_dms[1]); dec_s = dec_dms[2]
    
    mpc_report_line = "k9219        KC%04d %02d %9.6f%02d %02d %05.2f %+02d %02d %04.1f                      %s"%\
                        (year, month, day, ra_h, ra_m, ra_s, dec_d, dec_m, dec_s, MPC_code)
    return mpc_report_line



if __name__ == "__main__":
    CENTER_LENGTH = 100
    obs_name_list = ["Xinglong", "Lijiang","N87"]
    obs_code_list = ["327", "O44","N87"]
    year_list = [2024, 2025]
    
    
    for year in year_list:
        print(("%d Sim Obs"%(year)).center(CENTER_LENGTH, "+"))
        
        for obs_name in obs_name_list:
            index = obs_name_list.index(obs_name)
            obs_code = obs_code_list[index]
            print(("%s"%(obs_name)).center(CENTER_LENGTH))
            horizon_file_pd = HorizonFile("/mnt/e/study/codefield/program/NEO/asteroid_observe/horizon_eph/",\
                                           "%s_2016HO3_%d_03_airless.csv"%(obs_name, year))
            data = horizon_file_pd.read_horizon_data()
            JD_list = list(data[" Date_________JDUT"])
            ra_list = list(data[" R.A._(ICRF)"])
            dec_list = list(data[" DEC_(ICRF)"])
            
            print("30 point x 1 day (02:00 UTC+8 / 18:00 UTC)".center(CENTER_LENGTH))
            for i in np.arange(18*60, 18*60+1440*30,1440):
                jd = JD_list[i]
                time_isot = Time(jd, format="jd", scale="utc").isot
                
                ra_real = ra_list[i] + random.gauss(mu=0, sigma=0.5/3600)
                dec_real = dec_list[i] + random.gauss(mu=0, sigma=0.5/3600)
                mpc_report = genertate_mpc_report(time_isot, ra_real, dec_real,obs_code)
                print(mpc_report)
                
            print("30x2 point(30min/point) x 1 day (02:00 UTC+8 / 18:00 UTC)".center(CENTER_LENGTH))
            for i in np.arange(18*60, 18*60+1440*30,1440):
                # ========== 第一个点 ==========
                jd_1 = JD_list[i]
                time_isot = Time(jd_1, format="jd", scale="utc").isot
                ra_real = ra_list[i] + random.gauss(mu=0, sigma=0.5/3600)
                dec_real = dec_list[i] + random.gauss(mu=0, sigma=0.5/3600)
                mpc_report = genertate_mpc_report(time_isot, ra_real, dec_real,obs_code)
                print(mpc_report)
                # ========== 30min后第二个点 ==========
                jd_2 = JD_list[i+30]
                time_isot = Time(jd_2, format="jd", scale="utc").isot
                ra_real = ra_list[i+30] + random.gauss(mu=0, sigma=0.5/3600)
                dec_real = dec_list[i+30] + random.gauss(mu=0, sigma=0.5/3600)
                mpc_report = genertate_mpc_report(time_isot, ra_real, dec_real, obs_code)
                print(mpc_report)
        
    
    