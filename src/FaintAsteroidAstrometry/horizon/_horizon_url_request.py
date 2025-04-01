'''
Author: ironlionwgHH huanghao_bnu@163.com
Date: 2023-11-13 20:14:59
LastEditors: ironlionwgHH huanghao_bnu@163.com
LastEditTime: 2023-11-14 11:05:17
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



'''
Using python, send the input file and save the output in results.txt:
python horizons.py my_input_file.txt > results.txt
where horizons.py is as follows:


my_input_file.txt:
!$$SOF
COMMAND='499'
OBJ_DATA='YES'
MAKE_EPHEM='YES'
TABLE_TYPE='OBSERVER'
CENTER='500@399'
START_TIME='2006-01-01'
STOP_TIME='2006-01-20'
STEP_SIZE='1 d'
QUANTITIES='1,9,20,23,24,29'

'''
import sys
import requests
import os



def get_horizon_eph_from_url(param_dict: dict):
    # ++++++++++++++++++++++++++++++++++++++++ 将参数写入文件 ++++++++++++++++++++++++++++++++++++++++
    with open("my_input_file.txt","w") as input_file:
        input_file.write("!$$SOF\n")
        for key in param_dict:
            value = param_dict[key]
            input_file.write("%s=%s\n"%(key, value))
    
    # ++++++++++++++++++++++++++++++++++++++++ 启用api ++++++++++++++++++++++++++++++++++++++++
    with open("my_input_file.txt","r") as f:
        url = 'https://ssd.jpl.nasa.gov/api/horizons_file.api'
        proxy = {'http':'http://127.0.0.1:10808', 'http':'http://127.0.0.1:10808'}
        r = requests.post(url, files={'input': f},headers={'Connection':'close'},proxies=proxy)
        # print(r.text)
        
    pass




if __name__ == "__main__":
    param_dict = {"COMMAND":'499',
                   "OBJ_DATA":'YES',
                   "MAKE_EPHEM":'YES',
                   "TABLE_TYPE":'OBSERVER',
                   "CENTER":'500@399',
                   "TLIST":"",
                   "QUANTITIES":'1,9,20,23,24,29'}
    
    get_horizon_eph_from_url(param_dict)

