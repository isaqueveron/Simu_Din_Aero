import numpy as np
import matplotlib.pyplot as plt

# PARAMETROS 
# aerogerador de 4.2 MW
kv  =  2*900
Ra  = 100e-3 #[ohm]        Resistencia de armadura
La  = 108e-3 #[H]          Indutancia de armadura
J   = 9e7    #[kg/m^2]     Momento de inércia do rotor
R   = 73.5   #[m]          Raio do motor
rho = 1.2    #[kg/m^3]     Densidade do Ar
b   = 46e3   #[Nm/(rad/s)] Coef. de atrito do total
A   = np.pi*R**2 #[m^2]        Area Varrida pelo vento

def Coef_pot(tip_speed,beta):
    return (0.44-0.167*beta)*np.sin((np.pi*tip_speed)/(15-0.3*beta))-(0.16*tip_speed*beta)

tip_speed_vec = np.linspace(0,10,100)
cp_vec_0 = Coef_pot(tip_speed_vec,0*np.pi/180)
cp_vec_1 = Coef_pot(tip_speed_vec,10*np.pi/180)
cp_vec_2 = Coef_pot(tip_speed_vec,26*np.pi/180)
cp_vec_3 = Coef_pot(tip_speed_vec,27*np.pi/180)

plt.plot(tip_speed_vec,cp_vec_0, label = '0 graus')
plt.plot(tip_speed_vec,cp_vec_1, label = '10 gaus')
plt.plot(tip_speed_vec,cp_vec_2, label = '26 graus')
plt.plot(tip_speed_vec,cp_vec_3, label = '27 graus')
plt.title('Cp(lambda)')
plt.legend()
plt.xlabel("tip speed ratio [m/s]")
plt.ylabel("Coef. pot")
plt.grid()
plt.ylim(-0.1,0.5)
plt.show()


