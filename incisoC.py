import numpy as np
import matplotlib.pyplot as plt

# -------- FUNCION (INCISO A) --------


def f(x):
    return -0.4*x**2 + 2.3*x + 2.2


def df(x):
    return -0.8*x + 2.3


def g(x):
    return (0.4*x**2 - 2.2)/2.3


# -------- METODOS --------


def biseccion(f, a, b, Ea):
    xr_old = a
    error = 100
    errores = []
    i = 0

    while error > Ea:
        xr = (a + b)/2
        if i > 0:
            error = abs((xr - xr_old)/xr) * 100
            errores.append(error)
        if f(a)*f(xr) < 0:
            b = xr
        else:
            a = xr
        xr_old = xr
        i += 1

    return xr, i, errores


def falsa_posicion(f, a, b, Ea):
    xr_old = a
    error = 100
    errores = []
    i = 0

    while error > Ea:
        xr = b - (f(b)*(a-b))/(f(a)-f(b))
        error = abs((xr - xr_old)/xr) * 100
        errores.append(error)
        if f(a)*f(xr) < 0:
            b = xr
        else:
            a = xr
        xr_old = xr
        i += 1

    return xr, i, errores


def newton(f, df, x0, Ea):
    error = 100
    errores = []
    i = 0

    while error > Ea:
        x1 = x0 - f(x0)/df(x0)
        error = abs((x1 - x0)/x1) * 100
        errores.append(error)
        x0 = x1
        i += 1

    return x1, i, errores


def secante(f, x0, x1, Ea):
    error = 100
    errores = []
    i = 0

    while error > Ea:
        x2 = x1 - f(x1)*(x0 - x1)/(f(x0) - f(x1))
        error = abs((x2 - x1)/x2) * 100
        errores.append(error)
        x0 = x1
        x1 = x2
        i += 1

    return x2, i, errores


def punto_fijo(g, x0, Ea):
    error = 100
    errores = []
    i = 0

    while error > Ea:
        x1 = g(x0)
        error = abs((x1 - x0)/x1) * 100
        errores.append(error)
        x0 = x1
        i += 1

    return x1, i, errores


# -------- EJECUCION --------

r_b, i_b, e_b = biseccion(f, 1, 2, 0.01)
r_fp, i_fp, e_fp = falsa_posicion(f, 1, 2, 0.01)
r_nr, i_nr, e_nr = newton(f, df, 1, 0.01)
r_s, i_s, e_s = secante(f, 0, 1, 0.01)
r_pf, i_pf, e_pf = punto_fijo(g, 1, 0.01)

# -------- TABLA --------
print("\nRESULTADOS\n")
print("Bisección:", r_b, "Iter:", i_b)
print("Falsa Posición:", r_fp, "Iter:", i_fp)
print("Newton:", r_nr, "Iter:", i_nr)
print("Secante:", r_s, "Iter:", i_s)
print("Punto fijo:", r_pf, "Iter:", i_pf)

# -------- GRAFICA --------
# -------- GRAFICAS SEPARADAS --------


def graficar_error(errores, nombre, num):
    if len(errores) == 0:
        print(f"No se pudo graficar {nombre}")
        return

    plt.figure(num, figsize=(6, 4))
    plt.plot(range(1, len(errores)+1), errores, marker='o')
    plt.yscale('log')
    plt.xlabel("Iteraciones")
    plt.ylabel("Error (%)")
    plt.title(f"Figura {num}: {nombre}")
    plt.grid()


graficar_error(e_b, "Bisección", 1)
graficar_error(e_fp, "Falsa Posición", 2)
graficar_error(e_nr, "Newton-Raphson", 3)
graficar_error(e_s, "Secante", 4)
graficar_error(e_pf, "Punto Fijo", 5)

plt.show()
