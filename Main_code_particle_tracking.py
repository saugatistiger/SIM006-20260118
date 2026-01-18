# -*- coding: utf-8 -*-
"""
Created on Tue May  7 15:06:21 2024

@author: uqsshre9
"""
################################ IMPORT LIBRARIES #############################
import os
import re
import numpy
import matplotlib.pyplot as plt
import pickle
import math

def save(filename, *args):
    # Get global dictionary
    glob = globals()
    d = {}
    for v in args:
        # Copy over desired values
        d[v] = glob[v]
    with open(filename, 'wb') as f:
        # Put them in the file 
        pickle.dump(d, f)
        
def load(filename):
    # Get global dictionary
    glob = globals()
    with open(filename, 'rb') as f:
        for k, v in pickle.load(f).items():
            # Set each global variable to the value from the file
            glob[k] = v
###############################################################################
###################### 1. READ DATA (FILE PREPARATION) ########################
###############################################################################

###############################################################################
######### Extracting the name of the files which needs to be read #############
file    = 'SIM006_us8.630'
os.chdir(file+'/CFD/post/')           #'post/' - Filesinside the folder being read 
a       = os.listdir()      #Read file names in the folder
b       = []                #b      = Number of timesteps
np      = 9551             #np     = number of particles
d       = 15             #c      = number of coloumns of the data read
n_dt    = len(a)            #n_dt   = number of data points
del_t   = 0.1              #del_t  = time-step
D= 1 #Diameter in cm 
###############################################################################
## Read the integers form the file names in the folder
for i in range(0,n_dt):
    c=int(re.search(r'\d+', a[i]).group())
    b.append(c)
b.sort()
mat=numpy.zeros((np,d,n_dt)) # created a null 3D matrix for the particle data
###############################################################################
## Identifing empty rows in the note file ##
for k in range(n_dt):
    data = open('dump_atom_'+str(b[k])+'.packing','r')
    rows = data.readlines()
    new  = []
    for i in range(len(rows)):
        if rows[i].isspace():
            new.append(0)
        else:
            new.append(1)
###############################################################################
## Preperation of the array for the analysis    
    ELE=[]             
    for i in range(len(rows)):
        if new[i]==1:
            ELE.append(rows[i])

    ## MAIN - Data to be analysed leaving out the other text in the files   
    MAIN=ELE[9:len(rows)]   
    arr2 = numpy.loadtxt(MAIN)
    # Sorted with the particle number
    arr3=arr2[arr2[:, 0].argsort()]
###############################################################################
# Arangement of the the data of based on the ascending order of the timesteps #
    mat[:,:,k]=arr3
###############################################################################
########################## 2. ANALYSIS OF THE DATA ############################
###############################################################################

################ Check for the particles outside the domian ###################
org = mat.copy()
g=[]
for i in range(np):
    n=0
    for j in range(n_dt):
        if mat[i,2,j]>200:
            mat[i,2,j]=0
            mat[i,3,j]=0
            mat[i,4,j]=0
            mat[i,5,j]=0
            mat[i,6,j]=0
            mat[i,7,j]=0
            n=n+1
    g.append(n)
nnn= 0               # nnn = number of the particles which have left the domain
for i in range(len(g)):
    if not g[i]==0:
        nnn=nnn+1
###############################################################################
ind  = mat[:,0,:]
vel1 = mat[:,5,:]
vel  = vel1[:,0:(n_dt)]

xcord_m = mat[:,2,:]
ycord_m = mat[:,3,:]
zcord_m = mat[:,4,:]

# TECHNIQUE 1 : To identify the peaks

###############################################################################
############################# 3. Moving Average ###############################
###############################################################################
window_size = 13 # Use odd numbers # HERE HERE HERE HERE HERE HERE #
l           = numpy.transpose(numpy.linspace(0, n_dt-1, num = n_dt))
f_pt        = (window_size+1)/2-1  # '-1' since the indexing starts from 0
s_pt        = n_dt - (window_size-1)/2-1
f_fill_pt   = numpy.transpose(numpy.linspace(0, f_pt-1, num = int((window_size-1)/2)))
s_fill_pt   = numpy.transpose(numpy.linspace(s_pt+1, n_dt-1, num = int((window_size-1)/2)))
num_mv      = n_dt - window_size + 1
l_mv        = numpy.transpose(numpy.linspace(f_pt, s_pt, num = num_mv))
l_mv1       = numpy.concatenate((f_fill_pt,l_mv,s_fill_pt), axis=0)
del_del_cumsum_m = numpy.zeros((np,n_dt-4))
mv_mat      = numpy.zeros((n_dt-window_size+1,1))
mv_ind      = []
n_dum=0
for i in range(np):
    if xcord_m[i,-1]==0 or abs(xcord_m[i,-1]-xcord_m[i,0])>2*D: #(xcord_m[i,-2]>0 and xcord_m[i,-2]-xcord_m[i,0]>0.05*1) or 
        n_dum   = n_dum+1
        mv_ind.append(i)
        dataset = vel[i,:]
        result  = []
        for k in range(len(dataset) - window_size + 1):
            window = dataset[k : k + window_size]
            window_average = sum(window) / window_size
            result.append(window_average)
        tr = numpy.array(result,ndmin=2)
        tr = numpy.transpose(tr)
        mv_mat = numpy.append(mv_mat,tr[:],axis=1)

mv_mat = numpy.transpose(numpy.delete(mv_mat,0,1))

mv_z = numpy.zeros((mv_mat.shape[0],int((window_size-1)/2)))
mv_mat = numpy.concatenate((mv_z,mv_mat,mv_z),axis=1)

for i in range(mv_mat.shape[0]):
    ma = mv_mat[i,:]
    for j in range(mv_mat.shape[1]):
        if mv_mat[i,j] < 0.5*max(ma):
            mv_mat[i,j] = 0

del_mv_mat = numpy.zeros((mv_mat.shape[0],mv_mat.shape[1]-1))
for i in range(mv_mat.shape[0]):
    for j in range(mv_mat.shape[1]-1):
        del_mv_mat[i,j] = mv_mat[i,j+1]-mv_mat[i,j]

st = numpy.empty((del_mv_mat.shape[0],20)) * numpy.nan
ed = numpy.empty((del_mv_mat.shape[0],20)) * numpy.nan

xcord_mva = numpy.empty((del_mv_mat.shape[0],20)) * numpy.nan
ycord_mva = numpy.empty((del_mv_mat.shape[0],20)) * numpy.nan
zcord_mva = numpy.empty((del_mv_mat.shape[0],20)) * numpy.nan
w               = int((window_size-1)/2)

for i in range(del_mv_mat.shape[0]):
    st[i,0]         = mv_ind[i]+1
    for j in range(int(del_mv_mat.shape[1]-w-1)):
        if del_mv_mat[i,j]==0 and del_mv_mat[i,j+1]==0 and \
        del_mv_mat[i,j+2]==0 and del_mv_mat[i,j+3]==0 and del_mv_mat[i,j+4]>0:
            for k in range(19):
                #if not numpy.isnan(st[i,k+1]):
                if numpy.isnan(st[i,k+1]):
                   st[i,k+1]            = j+w
                   break

for i in range(del_mv_mat.shape[0]):
    ed[i,0]         = mv_ind[i]+1
    for j in range((del_mv_mat.shape[1]-w)):
        if (del_mv_mat[i,j])<0 and del_mv_mat[i,j+1]==0 and \
        del_mv_mat[i,j+2]==0 and del_mv_mat[i,j+3]==0 and del_mv_mat[i,j+4]==0:
            for k in range(19):
                #if not numpy.isnan(ed[i,k+1]):
                if numpy.isnan(ed[i,k+1]):
                   ed[i,k+1] = j
                   break

st_main = st.copy

st1 = numpy.empty((del_mv_mat.shape[0],20)) * numpy.nan
ed1 = numpy.empty((del_mv_mat.shape[0],20)) * numpy.nan

for i in range(st.shape[0]):
    s = st[i,:]
    e = ed[i,:]
    j=1
    while not numpy.isnan(s[j+1]):
        if (s[j+1]-e[j]) < 5:
            e = numpy.delete(e,j,0)
            s = numpy.delete(s,j+1,0)
        else:
            j = j + 1
    for ii in range(len(s)):
        st1[i,ii]=s[ii]
    for ii in range(len(e)):
        ed1[i,ii]=e[ii]

st=st1
ed=ed1    

l   = numpy.transpose(numpy.linspace(0,n_dt-1,num=n_dt))
###############################################################################
######################### Plot of the data choosen ############################
###############################################################################
# for i in range(del_mv_mat.shape[0]):
#     plt.plot(l,vel[mv_ind[i],:],color='b', alpha=0.2,label='Raw Data')
#     plt.plot(l_mv1,mv_mat[i,:],color='g', alpha=1,label='Processed Data')
#     if not math.isnan((st[i,1])):
#         plt.plot(l_mv1[int(st[i,1])],max(mv_mat[i,:]), marker = 'o', ms = 20, mec = 'r', mfc = 'r')
#     if not math.isnan((ed[i,1])):
#         plt.plot(l_mv1[int(ed[i,1])],max(mv_mat[i,:]), marker = 'o', ms = 20, mec = 'r', mfc = 'r')
#     plt.ylim(0,max(vel[mv_ind[i],:]))
#     for j in range(8):
#         if not numpy.isnan(st[i,j+1]) and not numpy.isnan(ed[i,j+1]):
# #         #if st[i,j+1]>0:
#             plt.fill([st[i,j+1],st[i,j+1],ed[i,j+1],ed[i,j+1]],[max(vel[mv_ind[i],:]),0,0,max(vel[mv_ind[i],:])],color='k', alpha=0.1, label='Burst Time')
# #             #plt.plot([st[i,j+1],st[i,j+1]],[0,max(vel[mv_ind[i],:])],color='k', linewidth=2.0)
# #             #plt.plot([ed[i,j+1],ed[i,j+1]],[0,max(vel[mv_ind[i],:])],color='k', linewidth=2.0)
#     plt.legend(fontsize="8")
#     plt.title('Row = '+ str(i))
#     # plt.savefig('../../Output/comb3/Combined_fill_Smooth_Initial_'+str(mv_ind[i]+1)+'.png')
#     plt.show()

###############################################################################    
########################### Histogram of the bursts ###########################
###############################################################################
time_num_int_pts = 51
time_total = 50
time_pts = numpy.linspace(0,time_total,time_num_int_pts)
time_mid_pt = numpy.zeros((1,time_num_int_pts-1))
for i in range(time_num_int_pts-1):
    time_mid_pt[0,i]=((time_pts[i]+time_pts[i+1])*0.5)
    
freq_count = numpy.zeros((1,time_num_int_pts-1))

xcord_int = []
for i in range(time_num_int_pts-1):
    xcord_int.append([])

for i in range(st.shape[0]):
    for j in range(8):
        if not numpy.isnan(st[i,j+1]):
            for k in range(time_num_int_pts-1):
                if st[i,j+1]>=time_pts[k] and st[i,j+1]<time_pts[k+1]:
                    freq_count[0,k] = freq_count[0,k]+1
                    xcord_int[k].append(xcord_mva[i,j+1])
                    
#plt.plot([1,2,3])
#plt.bar((time_mid_pt),chr(freq_count))

a1=[]
a2=[]
for i in range(time_mid_pt.shape[1]):
    a1.append(float(time_mid_pt[0,i]))
for i in range(freq_count.shape[1]):    
    a2.append(float(freq_count[0,i]))
    
a1_l=[]
for i in range(len(a1)):
    a1_l.append(a1[i]*del_t)

plt.bar(a1_l,a2, width = 0.15)
plt.xlabel('time (seconds)')
plt.ylabel('Number of particles in motion (bursts)')
plt.title('Histogram of particle movement at different time instances')
plt.xticks(numpy.linspace(0,5,11))
plt.xlim(0,time_total*del_t)
plt.ylim(0,14)#max(a2)*1.1)
plt.grid()
plt.savefig('../Histogram_PT_3.png') # HERE HERE HERE HERE HERE HERE #
plt.show()

# Summation Histogram 
a3 = numpy.cumsum(a2)
plt.plot(a1_l,a3)
plt.xlabel('time (seconds)')
plt.ylabel('Sum of Number of particles in motion (bursts)')
plt.title('Sum of particles in movement at different time instances')
plt.xticks(numpy.linspace(0,5,11))
plt.xlim(0,time_total*del_t)
plt.ylim(0,max(a3)*1.1)
plt.grid()
plt.savefig('../Sum_particle_PT_3.png') # HERE HERE HERE HERE HERE HERE #
save("../cumsum",'a1_l','a3')
plt.show()

ct=[]
for i in range(st.shape[0]):
    for j in range(st.shape[1]):
        if numpy.isnan(st[i,j]):
            ct.append(j-1)
            break

fre_part=[]
freq=[]    
for i in range(max(ct)):
    freq.append(i+1)
    n=0
    for j in range(len(ct)):
        if ct[j] == i+1:
            n = n+1
    fre_part.append(n)
    
plt.bar(freq,fre_part, width = 0.15)
plt.xlabel('Frequency of movement')
plt.ylabel('Number of particles')
plt.title('Frequency of particle movement')
plt.xticks(freq)
plt.xlim(0,14)#8)
plt.ylim(0,max(fre_part)*1.1)
plt.grid()
plt.savefig('../Freq_PT_3.png') # HERE HERE HERE HERE HERE HERE #
plt.show()
###############################################################################
############### Frequency of Movement 
save("../var",'vel','mv_mat','st','ed','mv_ind','l','l_mv1')

###############################################################################
