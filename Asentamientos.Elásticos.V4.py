# -*- coding: utf-8 -*-
"""
Creado el Jueves 19 de Marzo 18:35:38 2026
Código base de "Esfuerzo.Vertical.V3.py" con la formulación de contorno 
planteado y modificado por César Vázauez Lorenzana para las necesidades
de análisis y versatilidad de Python.
@author: César Vázquez lorenzana
"""

import numpy as np
from scipy.integrate import quad
import matplotlib.pyplot as plt
import os

def Z_func(A, B, nu, z):
    """Función base Z(A, B, nu, z)"""
    if z < 1e-6: z = 1e-6 # Evitar división por cero en la superficie
    den1 = np.sqrt(A**2 + z**2)
    den2 = (A**2 + z**2) * np.sqrt(A**2 + B**2 + z**2)
    if den1 < 1e-6: den1 = 1e-6
    if den2 < 1e-6: den2 = 1e-6
    term1 = 2 * (1 - nu) * np.log( (np.sqrt(A**2 + B**2 + z**2) + B ) / den1)
    term2 = B * z**2 / den2
    return (term1 + term2)

def Calcular_W_z(x_pts, y_pts, q_pts, x0, y0, z_in, z_f, Es_m, nu_m):
    """Implementa la sumatoria de asentamientos de cada estrato"""
    m = len(z_in)
    total_sumd = 0
    for k in range(m):
        zi = z_in[k]
        zf = z_f[k]
        nu = nu_m[k]
        Es = Es_m[k]
        Estrato_k0 = Delta_z(x_pts, y_pts, q_pts, x0, y0, zi, Es, nu)
        Estrato_k1 = Delta_z(x_pts, y_pts, q_pts, x0, y0, zf, Es, nu)
        total_sumd += (Estrato_k1 - Estrato_k0)
    return total_sumd

def Delta_z(x_pts, y_pts, q_pts, x0, y0, zi, Es, nu):
    """Asentamientos del estrato k según la formulación de contorno"""
    n = len(x_pts)-1
    # Traslado de vértices al punto de análisis P(xo,yo,z)
    x = x_pts-x0
    y = y_pts-y0
    total_sum = 0
    for i in range(n):
        dx_i = x[i+1] - x[i]
        dy_i = y[i+1] - y[i]
        qi = q_pts[i]
        # Integrando: Z(Yt, Xt, z)dy - Z(Xt, Yt, z)dx
        def integrando(t):
            xt = (x[i] + t * dx_i)
            yt = (y[i] + t * dy_i)
            termi = Z_func(xt, yt, nu, zi) * dx_i - Z_func(yt, xt, nu, zi) * dy_i
            return termi
        integral_i, _ = quad(integrando, 0, 1)
        total_sum += qi * integral_i
    return ((1 + nu)/(4 * np.pi * Es)) * total_sum

def graficar_planta_xy(x_pts, y_pts, q_pts, z_in, z_f, Es_m, nu_m):
    ext1 = float(input("Ingrese valor mín de extensión del plano (ej. -10): "))
    ext2 = float(input("Ingrese valor máx de extensión del plano (ej. 10): "))
    res = 50

    print("Calculando asentamientos verticales... ")
    x_range = np.linspace(ext1, ext2, res)
    y_range = np.linspace(ext1, ext2, res)
    X, Y = np.meshgrid(x_range, y_range)
    Deltaz = np.array([[Calcular_W_z(x_pts, y_pts, q_pts, xi, yi, z_in, z_f, Es_m, nu_m) for xi in x_range] for yi in y_range])
    
    # Graficando
    plt.figure(figsize=(9, 7))

    # Dibujar curvas de nivel rellenas
    cp = plt.contourf(X, Y, Deltaz, levels=20, cmap='gist_rainbow_r')
    plt.colorbar(cp, label='Asentamiento Vertical ($w_z$)')

    # Dibujar líneas de contorno
    lineas = plt.contour(X, Y, Deltaz, levels=20, colors='black', linewidths=0.5)
    plt.clabel(lineas, inline=True, fontsize=11)    

    # Dibujar el polígono de carga para referencia
    plt.plot(x_pts, y_pts, 'k--', linewidth=2, label='Polígono de Carga')
    plt.legend(loc=4, fontsize=12)
    plt.title("Plano Horizontal XY", fontsize=16)
    # Cambiar el tamaño de la fuente de las etiquetas
    plt.tick_params(labelsize=12)
    plt.xlabel("x", fontsize=14); plt.ylabel("y", fontsize=14); plt.grid(alpha=0.3)
    plt.show()

def asentamiento_vertical_P(x_pts, y_pts, q_pts, z_in, z_f, Es_m, nu_m):
    print("\n--- Configuración del Punto de Observación ---")
    x0 = float(input("Ingrese coordenada x0: "))
    y0 = float(input("Ingrese coordenada y0: "))
    resultado = Calcular_W_z(x_pts, y_pts, q_pts, x0, y0, z_in, z_f, Es_m, nu_m)
    # Resultado del esfuerzo vertical en P
    print(f"Asentamiento vertical (Wz) en ({x0}, {y0}) = {resultado:.6f}")
    
def main():
    print("\n--- POLÍGONO DE CARGA ---")
    nombre_archivo = input("Ingresa el nombre del archivo con extension:")
    #nombre_archivo = "Polig.R.txt"
    print(nombre_archivo)
    #if not os.path.exists(nombre_archivo):
    #   with open(nombre_archivo, "w") as f:
    #        f.write("0 0 100\n2 0 100\n2 2 100\n0 2 100\n0 0 0")    
    # Lectura de datos del archivo    
    data = np.loadtxt(nombre_archivo)
    x_p, y_p, q_p = data[:, 0], data[:, 1], data[:, 2]

    print("\n--- ESTRATIGRAFÍA ---")    
    nombre_estratos = input("Ingresa el nombre del archivo con extension:")
    nombre_estratos = "Estratos.txt"
    print(nombre_estratos)
    if not os.path.exists(nombre_estratos):
       with open(nombre_estratos, "w") as f:
            f.write("#0 3 10000 0.3\n3 10 8000 0.25\n5 10 15000 0.2")    
    # Lectura de datos del archivo    
    data = np.loadtxt(nombre_estratos)
    z_in, z_f, Es_m, nu_m = data[:, 0], data[:, 1], data[:, 2], data[:, 3]
    
    # Graficando el polígono de carga
    rell = float(input("Quieres Rellenar el Polígono de carga (Si=1/No=0):"))
    plt.figure(figsize=(9, 7))
    plt.fill(x_p, y_p, alpha=rell, color='#00FFFF')
    plt.plot(x_p, y_p,'k--', linewidth=3)
    plt.scatter(x_p,y_p, color='black')
    plt.title("Polígono de carga", fontsize=16)
    plt.tick_params(labelsize=12)
    plt.xlabel("x", fontsize=14); plt.ylabel("y", fontsize=14); plt.grid(alpha=0.3)
    plt.show()

    while True:
        print("\n--- MENÚ DE VISUALIZACIÓN ---")
        print("1. Asentamiento vertical en (X,Y)")
        print("2. Curvas de nivel en Planta (XY)")
        print("3. Salir")
        opcion = input("Seleccione una opción: ")

        if opcion == '1': asentamiento_vertical_P(x_p, y_p, q_p, z_in, z_f, Es_m, nu_m)
        elif opcion == '2': graficar_planta_xy(x_p, y_p, q_p, z_in, z_f, Es_m, nu_m)
        elif opcion == '3': break
        else: print("Opción no válida.")

if __name__ == "__main__":
    main()
