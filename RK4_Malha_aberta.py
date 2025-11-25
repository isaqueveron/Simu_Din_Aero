import matplotlib.pyplot as plt
import numpy as np

kv  =  2*900
Ra  = 100e-3 #[ohm]        Resistencia de armadura
La  = 108e-3 #[H]          Indutancia de armadura
J   = 9e7    #[kg/m^2]     Momento de inércia do rotor
R   = 73.5   #[m]          Raio do motor
rho = 1.2    #[kg/m^3]     Densidade do Ar
b   = 46e3   #[Nm/(rad/s)] Coef. de atrito do total
A   = np.pi*R**2 #[m^2]        Area Varrida pelo vento

def calcular_lambda(omega, v):
    return (R * omega) / v

def calcular_cp(lamb, beta):
    return ((0.44 - 0.167 * beta) * np.sin(((np.pi * lamb) / 15 - 0.3 * beta))) - 0.16 * lamb * beta


def f1_dia_dt(ia, omega, Ea = 1630.70429262667):
    d_ia = (-1 / La) * (Ra * ia + Ea - kv * omega)
    return d_ia

def f2_domega_dt(ia, omega, v = 10.280536023046597, beta = 0):
    lamb = calcular_lambda(omega, v)
    cp = calcular_cp(lamb, beta)

    if lamb == 0:
        termo_aerodinamico = 0
    else:
        termo_aerodinamico = (rho * A * (R**3) * (omega**2)) / (2 * (lamb**3)) * cp

    d_omega = (1 / J) * (termo_aerodinamico - (kv * ia) - (b * omega))
    
    return d_omega


def RK4(x_inicial,h,tempo):
    tms = 0
    x = x_inicial
    t_vec = []
    x1_vec = []
    x2_vec = []
    while tms<=tempo:
        t_vec.append(tms)
        x1_vec.append(x[0])
        x2_vec.append(x[1])


        Ea = 1630.70429262667
        v = 10.280536023046597

        k1_1 = h*f1_dia_dt(x[0],x[1],Ea)
        k1_2 = h*f2_domega_dt(x[0],x[1],v)

        k2_1 = h*f1_dia_dt(x[0]+k1_1/2,x[1]+k1_2/2,Ea)
        k2_2 = h*f2_domega_dt(x[0]+k1_1/2,x[1]+k1_2/2,v)

        k3_1 = h*f1_dia_dt(x[0]+k2_1/2,x[1]+k2_2/2,Ea)
        k3_2 = h*f2_domega_dt(x[0]+k2_1/2,x[1]+k2_2/2,v)

        k4_1 = h*f1_dia_dt(x[0]+k3_1,x[1]+k3_2,Ea)
        k4_2 = h*f2_domega_dt(x[0]+k3_1,x[1]+k3_2,v)

        x[0] = x[0] + (k1_1 + 2*k2_1 + 2*k3_1 + k4_1)/6 #ia
        x[1] = x[1] + (k1_2 + 2*k2_2 + 2*k3_2 + k4_2)/6 #omega
        tms += h

    return t_vec,x1_vec,x2_vec

h= 0.1
t_vec_rk4,x1_vec_rk4,x2_vec_rk4 = RK4([0,0],h,20)

plt.figure('Figura 7', figsize=(10,5))
plt.subplot(1,2,1)
plt.title('corrente de armadura, com h = '+str(h)+'\nMalha fechada PI')
plt.plot(t_vec_rk4,x1_vec_rk4, label='ia_eq = '+str(x1_vec_rk4[-1]))
plt.legend()
plt.xlabel('tempo [s]')
plt.ylabel('corrente [Amperes]')
plt.grid()

plt.subplot(1,2,2)
plt.title('omega, com h = '+str(h)+'\nMalha fechada PI')
plt.plot(t_vec_rk4,x2_vec_rk4, label='w_eq = '+str(x2_vec_rk4[-1]))
plt.legend()
plt.xlabel('tempo [s]')
plt.ylabel('velocidade angular [rad/s]')
plt.grid()

plt.show()