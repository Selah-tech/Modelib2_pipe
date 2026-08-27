# sudo /usr/local/bin/python3 -m pip install PyQt5
# sudo /usr/local/bin/python3 -m pip install matplotlib
# sudo /usr/local/bin/python3 -m pip install numpy
import sys, string, os
import matplotlib.pyplot as plt
import numpy as np
import math
sys.path.insert(0, '../../python')
from modlibUtils import *
plt.rcParams['text.usetex'] = True
plt.rc('font',family='Times New Roman')
plt.rcParams.update({'font.size':14})

# main code
materialFile='inputFiles/'+getStringInFile('inputFiles/polycrystal.txt','materialFile')
print('materialFile='+materialFile)
mu_SI=getValueInFile(materialFile,'mu0_SI')
print('mu='+ str(mu_SI/1e6) + ' MPa')
nu=getValueInFile(materialFile,'nu')
print('nu='+ str(nu))
E_SI=2*mu_SI*(1.0+nu)
print('E='+ str(E_SI) + ' MPa')

rho_SI=getValueInFile(materialFile,'rho_SI');    #[kg/m^3]
b_SI=getValueInFile(materialFile,'b_SI');  #[m]
v_dd2SI=np.sqrt(mu_SI/rho_SI);
t_dd2SI=b_SI/v_dd2SI;
T=getValueInFile('inputFiles/polycrystal.txt','absoluteTemperature')

F,Flabels=readFfile('./F')
runID=getFarray(F,Flabels,'runID')
time=getFarray(F,Flabels,'time [b/cs]')
betaP_33=getFarray(F,Flabels,'betaP_33')
area = betaP_33/betaP_33[0]


print(betaP_33[-1] /betaP_33[0])
fig, ax = plt.subplots()

ax.plot(time*t_dd2SI, area,color='b',linestyle='--',label='dt=9.04e-2 s')#dt=1e9
ax.set_xlabel('Time [sec]',fontsize=16)
# ax.plot(runID, area,color='b')
# ax.set_xlabel('runID [-]')
ax.set_ylabel('Area/initial area',fontsize=16)
fig.subplots_adjust(left=0.18, right=0.9)
print(t_dd2SI)
plt.rc('font',family='Times New Roman')
# ax.text(0.02, 0.99985, 'timestep = 9.04e-3 s', fontsize=16, color='red')
ax.set_ylim(0,1.1)
plt.grid(linestyle='--',color='gray')
plt.legend()


plt.savefig("fig1.png", bbox_inches='tight',dpi=300)
plt.show()




