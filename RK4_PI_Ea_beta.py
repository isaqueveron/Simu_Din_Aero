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

def f2_domega_dt(ia, omega, v, beta = 0):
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
    Pg_vec = []
    Ppe_vec = []
    Ppm_vec = []
    Pe_vec = []
    Ea_vec = []
    beta_vec = []
    vento_vec = []
    w_ref_vec = []
    erro_integral_omega = 0
    erro_integral_beta = 0
    v = 3
    while tms<=tempo:
        t_vec.append(tms)
        x1_vec.append(x[0])
        x2_vec.append(x[1])

        Pg = (kv*x[1]*x[0]) #potencia gerada
        Pg_vec.append(Pg)

        Ppe = Ra*x[0]**2 #perdas eletricas
        Ppe_vec.append(Ppe)
        
        Ppm = b*x[1]**2 #perdas mecanicas
        Ppm_vec.append(Ppm)
        
        Pe = x[0]*(kv*x[1]-Ra*x[0]) #potencia entrege
        Pe_vec.append(Pe)

        # entrada de perturbacao ################################
        if tms>20:v=4
        if tms>40:v=5
        if tms>60:v=6
        if tms>80:v=7
        if tms>100:v=8
        if tms>120:v=9
        if tms>140:v=10
        if tms>160:v=11
        if tms>180:v=12
        if tms>200:v=13
        if tms>220:v=14
        if tms>240:v=15
        if tms>260:v=16
        if tms>280:v=17
        if tms>300:v=18
        if tms>320:v=19
        if tms>340:v=20
        vento_vec.append(v)
        #########################################################

        # CONTROLADORES #########################################
        # PI tensao de armadura Ea(t)
        if v <= 10.28:
            w_ref = 0.1024*v
            w_medido = x[1]
            erro_w = w_ref - w_medido
            erro_integral_omega += erro_w
            Ki_omega = 20
            Kp_omega = 10
            Ea = ((Kp_omega * erro_w) + (Ki_omega * erro_integral_omega))
        else:
            Ea = 1630.70429262667

        # PI angulo de arfagem beta(t)
        if v <= 10.28:
            beta = 0
            erro_integral_beta = 0 #reset integrador
        else:
            pot_ref = 4.2e6
            erro_pot = Pe - pot_ref 
            Kp_beta = 1.5*1e-7 
            Ki_beta = 0.5*1e-7
            erro_integral_beta += erro_pot * h
            beta = (Kp_beta * erro_pot) + (Ki_beta * erro_integral_beta)

            if beta>27*np.pi/180: 
                beta = 27*np.pi/180
                #anti-windup simples
                erro_integral_beta -= erro_pot * h 
            if beta<0: 
                beta = 0
                erro_integral_beta -= erro_pot * h
        Ea_vec.append(Ea)
        beta_vec.append(beta)
        w_ref_vec.append(w_ref)
        #########################################################

        # Runge-Kutta 4a ordem ##################################
        k1_1 = h*f1_dia_dt(x[0],x[1],Ea)
        k1_2 = h*f2_domega_dt(x[0],x[1],v,beta)

        k2_1 = h*f1_dia_dt(x[0]+k1_1/2,x[1]+k1_2/2,Ea)
        k2_2 = h*f2_domega_dt(x[0]+k1_1/2,x[1]+k1_2/2,v,beta)

        k3_1 = h*f1_dia_dt(x[0]+k2_1/2,x[1]+k2_2/2,Ea)
        k3_2 = h*f2_domega_dt(x[0]+k2_1/2,x[1]+k2_2/2,v,beta)

        k4_1 = h*f1_dia_dt(x[0]+k3_1,x[1]+k3_2,Ea)
        k4_2 = h*f2_domega_dt(x[0]+k3_1,x[1]+k3_2,v,beta)

        x[0] = x[0] + (k1_1 + 2*k2_1 + 2*k3_1 + k4_1)/6 #ia(t)
        x[1] = x[1] + (k1_2 + 2*k2_2 + 2*k3_2 + k4_2)/6 #omega(t)
        #########################################################
        tms += h

    return t_vec,x1_vec,x2_vec,Pe_vec,beta_vec,Ea_vec,vento_vec,w_ref_vec,Pg_vec,Ppe_vec,Ppm_vec

h= 0.1
t_vec_rk4,x1_vec_rk4,x2_vec_rk4,Pe_vec,beta_vec,Ea_vec,vento_vec,w_ref_vec,Pg_vec,Ppe_vec,Ppm_vec = RK4([0,0],h,360)

plt.figure('Figura 13',figsize=(10,7))
plt.subplot(2,2,1)
plt.title('Corrente de armadura ia(t)\nMalha fechada PI')
plt.plot(t_vec_rk4,x1_vec_rk4, label='ia_eq = '+str(x1_vec_rk4[-1]))
plt.legend()
plt.ylabel('amperes [A]')
plt.grid()

plt.subplot(2,2,2)
plt.title('Velocidade angular w(t)\nMalha fechada PI (ki = 0.5*1e-70; kp = 1.5*1e-7)')
plt.plot(t_vec_rk4,x2_vec_rk4, label='w_eq = '+str(x2_vec_rk4[-1]))
plt.plot(t_vec_rk4,w_ref_vec, label='referencia')
plt.legend()
plt.ylabel('radianos por segundo [rad/s]')
plt.grid()

plt.subplot(2,2,3)
plt.title('Tensao de armadura Ea(t)')
plt.plot(t_vec_rk4,Ea_vec)
plt.xlabel('tempo [s]')
plt.ylabel('volts [V]')
plt.grid()

plt.subplot(2,2,4)
plt.title('Angulo de pith beta(t)')
plt.plot(t_vec_rk4,beta_vec)
plt.xlabel('tempo [s]')
plt.ylabel('radianos [rad]')
plt.grid()

plt.figure('Figura 14',figsize=(10,5))
plt.title('Potencia gerada, entregue e perdas Pe(t)\nMalha fechada PI (ki = 20; kp = 40)')
plt.plot(t_vec_rk4,Pg_vec, label='P.gerada no eq = '+str(Pg_vec[-1]))
plt.plot(t_vec_rk4,Ppe_vec, label='Perdas eletricas no eq = '+str(Ppe_vec[-1]))
plt.plot(t_vec_rk4,Ppm_vec, label='Perdas mecanicas no eq = '+str(Ppm_vec[-1]))
plt.plot(t_vec_rk4,Pe_vec, label='P.entregue no eq = '+str(Pe_vec[-1]))
plt.legend()
plt.xlabel('tempo [s]')
plt.ylabel('Potencia [W]')
plt.grid()

plt.figure('Figura12',figsize=(10,5))
plt.title('Velocidade vento')
plt.plot(t_vec_rk4,vento_vec)
plt.xlabel('tempo [s]')
plt.ylabel('metros por segundo [m/s]')
plt.grid()

plt.show()