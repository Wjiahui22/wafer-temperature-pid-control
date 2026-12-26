import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
"""
Open-loop thermal simulation of a silicon wafer during 
dehydation bake with a lumped capacitance model.

solves the governing first order dfq under constant heating power 
and convective heat loss. 
"""

m = 0.05 #kg
c = 700 # J/(kg*K)
h = 10 # W/(m^2*k)
A = 0.03 #m^2
T_a = 25 #degree Celsius
T_i = 25 #degree Celsius
P = 50 #watts
t_end = 600 #seconds

def dTdt (t,T): #t is time, T is the state variable (wafer temperature)
    return (P-h*A*(T-T_a))/(m*c) 

t = np.linspace(0,t_end,100)

sol = solve_ivp(dTdt, t_span =(0,t_end), y0 = [T_i], t_eval = t)

print(sol.success)
print(sol.t)
print(sol.y[0])