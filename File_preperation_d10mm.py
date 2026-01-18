# -*- coding: utf-8 -*-
"""
Created on Mon Apr 21 23:48:58 2025

@author: uqsshre9
"""

import numpy as np
import shutil
import os
###################################
### Calculation of different U* ###
###################################
D = 0.01
n = 818/599
rho = 1000
the_c = 0.056
delta = 2.65
g = 9.81
lin_c = np.log10(the_c)
inter = 0.5
points_lin_the = np.linspace(lin_c-inter/2,lin_c+inter/2,11)
points_log_the = 10**(points_lin_the)
ratio = (200)

u_star = np.sqrt((points_log_the*(delta-1)*g*D)/(n))*100

###################################

for i in range(len(u_star)):
    destina = r"SIM006_us{:.3f}".format(u_star[i])
    if not os.path.exists(destina):
        dest = shutil.copytree('Sample', destina)
    else:
        print(r"SIM006_us{:.3f}".format(u_star[i]) + "already exists.")
    File = destina + '/CFD_test/0/U'
    with open(File,'r',encoding='utf-8') as file:
        data = file.readlines()
    data[41] = r"double us ={:.4f}".format(u_star[i])+";\n"
    with open(File, 'w', encoding='utf-8') as file:
        file.writelines(data)
        
    File = destina + '/CFD_test/0/U'
    with open(File,'r',encoding='utf-8') as file:
        data = file.readlines()
    data[55] = r"tau   ({:.4f} 0 0);".format(u_star[i]**2)+"\n"
    with open(File, 'w', encoding='utf-8') as file:
        file.writelines(data)
        
    File = destina + '/CFD_test/0/k'
    with open(File,'r',encoding='utf-8') as file:
        data = file.readlines()
    data[41] = r"double us ={:.4f}".format(u_star[i])+";\n"
    with open(File, 'w', encoding='utf-8') as file:
        file.writelines(data)
    
    File = destina + '/CFD_test/0/epsilon'
    with open(File,'r',encoding='utf-8') as file:
        data = file.readlines()
    data[41] = r"double us ={:.4f}".format(u_star[i])+";\n"
    with open(File, 'w', encoding='utf-8') as file:
        file.writelines(data)