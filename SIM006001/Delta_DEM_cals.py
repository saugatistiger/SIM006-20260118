# -*- coding: utf-8 -*-
"""
Created on Fri Oct 10 16:16:08 2025

@author: uqsshre9
"""
import numpy as np
D=1
rho_p=2.65
G=3.1e7
pos=0.17

lam=0.1631*pos+0.8766

delta_t = np.pi*D/(2*lam)*np.sqrt(rho_p/G)

delta_t_con = 1e-4

Len=7

Vel = 5

time_req = Len/Vel

Num_steps = time_req/delta_t_con

print(Num_steps)

rho_f = 1
g = 981
hs = 5
P = (rho_f*g*hs)/2

L = 200
B = 10
A = L*B

F= P*A
print(F)