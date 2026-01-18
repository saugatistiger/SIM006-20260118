# -*- coding: utf-8 -*-
"""
Created on Thu Oct 24 20:17:40 2024

@author: uqsshre9
"""


#import pandas
import numpy
import matplotlib.pyplot as plt
import matplotlib as mpl
import os
mpl.rcParams['text.latex.preamble'] = r'\usepackage{mathptmx}'  # Times font for math + text
mpl.rcParams['text.usetex'] = True
plt.rcParams['font.family'] = 'times new roman'
plt.rcParams['axes.labelsize'] = 14
plt.rcParams['xtick.labelsize'] = 12
plt.rcParams['ytick.labelsize'] = 12
#plt.rcParams['font.style'] = 'normal'

D = 0.01
n = 818/599
rho = 1000
the_c = 0.056
delta = 2.65
g = 9.81
lin_c = numpy.log10(the_c)
inter = 0.5
points_lin_the = numpy.linspace(lin_c-inter/2,lin_c+inter/2,11)
points_log_the = 10**(points_lin_the)
ratio = (200)

u_star = numpy.sqrt((points_log_the*(delta-1)*g*D)/(n))*100

###################################
us_new=[]
# for i in range(len(u_star)):
#     file = r"SIM006_us{:.3f}".format(u_star[i])
for i in range(1):
    file = r"SIM006_us8.630"

    rho_w  = 1000
    rho_s  = 2650
    g      = 9.81
    D      = 0.01
    xlim_hi= 1
    us     = u_star[i] # enter in cm/s
    tau_us = rho_w*(us/100)**2
    theta_us    = tau_us/((rho_s-rho_w)*g*D)
    
    f       = open(file + "/Initialize/CFD/postProcessing/singleGraph/1/line1_tau_vis.xy", "r")
    lines   = f.readlines()
    lines   = numpy.array(lines)
    ht      = []
    for ii in range (0,len(lines)):
        a   = lines[ii]
        b   = a.split(" ")
        y   = numpy.array(b,dtype=float) 
        ht.append(y)
    res     = numpy.array(ht)
    a       = res[:,1:2]
    L       = res [:,0]/max(res [:,0])
    tau     = res [:,1] /10 # Conversion to N/m^2
    theta   = tau/((rho_s-rho_w)*g*D)
    fig, ax1 = plt.subplots()
    ax1.plot(L,theta,'r',label= r"$\theta_{avg}$"+"= {:.4f}".format(numpy.mean(theta)))
    ax1.set_xlim(0,1)
    ax1.set_ylim(0,0.1)
    ax1.plot([0,1],[theta_us,theta_us],'b',label=r"$\theta_{inlet}$"+"= {:.4f}".format(numpy.mean(theta_us)))
    plt.xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0], ['0L','0.2L', '0.4L', '0.6L', '0.8L', '1.0L'])
    plt.xlabel('Length along the bed',fontsize=12)
    plt.ylabel('Shields Number '+r"($\theta$)",fontsize=12)
    ax1.legend(ncol=1,fontsize=12,labelspacing = 0)
    
    # Specify the folder path
    folder_path = (file+"/plots")
    
    # Create the folder
    try:
        os.mkdir(folder_path)
        print(f"Folder '{folder_path}' created successfully!")
    except FileExistsError:
        print(f"Folder '{folder_path}' already exists.")
    
    plt.savefig(file+"/plots/Shear_stress_profile.png", dpi=1000, bbox_inches='tight')
    us_new.append(numpy.mean(theta))



