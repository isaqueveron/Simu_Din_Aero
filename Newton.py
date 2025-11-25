import matplotlib.pyplot as plt
import numpy as np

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

lamb_estrela = 7.5
Cpmax = 0.44

# funcoes

def W_nom(U_nom):
    return (lamb_estrela/R)*U_nom

def Ia_nom(U_nom):
    return (1/kv) * (((Cpmax*rho*A*R*(U_nom**2))/(2*lamb_estrela))  - (b*lamb_estrela/R))

def Pe_nom(U_nom):
    return+4.2e6-Ia_nom(U_nom)*((kv*W_nom(U_nom))-(Ra*Ia_nom(U_nom)))

def Ea_nom(U_nom): 
    return  (kv*W_nom(U_nom)) - Ra*Ia_nom(U_nom)

# derivadas

def d_Ia_nom(U_nom):
    term = (Cpmax * rho * A * R * (2 * U_nom)) / (2 * lamb_estrela)
    return (1 / kv) * term

def d_W_nom(U_nom):
    return lamb_estrela / R

def d_Ea_nom(U_nom):
    return (kv * d_W_nom(U_nom)) - (Ra * d_Ia_nom(U_nom))

def d_Pe_nom(U_nom):
    ia_val = Ia_nom(U_nom)
    ea_val = Ea_nom(U_nom)
    d_ia = d_Ia_nom(U_nom)
    d_ea = d_Ea_nom(U_nom)
    return -1 * ((d_ia * ea_val) + (ia_val * d_ea))

# plot para vizualizacao

V_vento = np.linspace(0, 20, 100)
P_gerada = Pe_nom(V_vento)
plt.plot(V_vento, P_gerada)
plt.title('Potência')
plt.xlabel('Velocidade do Vento (U) [m/s]')
plt.ylabel('Potência Elétrica Gerada (Pe) [W]')
plt.grid()

# metodo

def Newton(xn = float):
    iter = 0
    xk_vector   = []
    yk_vector   = []
    iter_vector = []

    while True:  
        iter+=1
        iter_vector.append(iter)

        ########################METODO
        xn = xn - Pe_nom(xn)/d_Pe_nom(xn) #calcula o proximo valor usando o metodo de newton 
        xk_vector.append(xn)                  #onde DerivadaReal() eh a derivada analitica de Funcao()
        fxn = Pe_nom(xn)
        yk_vector.append(fxn)
        if (abs(fxn)<10e-6 )or(iter>=100): break #mesma logica das anteriores
        ###############################

    #####PLOTS        
    plt.subplot(1,2,1)
    plt.plot(V_vento,P_gerada,xk_vector,[i+1000 for i in yk_vector], "*")
    plt.grid()
    plt.title("P_nom(velo_vento)")
    plt.xlabel('Velocidade do vento [m/s]')
    plt.ylabel('Potencia nominal [W]')
    plt.subplot(1,2,2)
    plt.plot(iter_vector,yk_vector)
    plt.grid()
    plt.title("Iteracoes x erro \n(NEWTON)")
    plt.xlabel('iteracoes [n]')
    plt.ylabel('erro [metros]')
    plt.show()
    ##########

    return xn, iter


U_nom = Newton(5)
x = Pe_nom(U_nom[0])
print("Metodo de Newton: \nU_nom = ",U_nom[0], "Com "+ str(U_nom[1])+" iteracoes")
print("w_nom = ",W_nom(U_nom[0]))
print("ia_nom = ",Ia_nom(U_nom[0]))
print("Ea_nom = ",Ea_nom(U_nom[0]))


