import random
import matplotlib.pyplot as plt
import numpy as np

INFINITO = None # declaramos el INFINITO en NONE para usarlo como punto neutro dentro de la graficar_curva

"""
El punto neutro lo usamos cuando necesitamos sumar infinito a un punto 
"""

def inverso_mod(k: int, p: int) -> int:
    k = k % p
    if k == 0:
        raise ValueError("No existe inverso de 0")
    if k < 0:
        return inverso_mod(-k, p)
        
    s_prev, s_act = 1, 0 # calculamos el inverso modular siempre y cuando que k y p sean coprimos 
    t_prev, t_act = 0, 1 
    r_prev, r_act = k, p

    while r_act != 0: # r_act es el residuo actual 
        q = r_prev // r_act  
        r_prev, r_act = r_act, r_prev - q * r_act
        s_prev, s_act = s_act, s_prev - q * s_act 
        t_prev, t_act = t_act, t_prev - q * t_act

    if r_prev != 1:
        raise ValueError("k y p no son coprimos")
    return s_prev % p



"""
es_punto_valido se encarga de comprobar si ciertas coordenadas específicas están dentro de la 
curva. Usamos la ecuacion de Weirestrass para verificar que las coordenadas existan  
P es la variable que almacena las coordenadas a verificar 
a y b son los parámetros estáticos de la ecuacion de Weierestrass
p es el numero primo que define el tamaño del campo finito 
"""

def es_punto_valido(P: tuple, a: int, b: int, p: int) -> bool:
    if P is INFINITO:
        return True
    x, y = P
    return (y**2 - (x**3 + a * x + b)) % p == 0 #ecuacion de Weierestrass 
    

"""
usamos negar_punto para calcular el negativo de un punto de la grafico y luego 
sumarlo para conseguir una "resta"
"""

def negar_punto(P: tuple, p: int) -> tuple:
    if P is INFINITO:
        return INFINITO
    x, y = P
    return (x, (-y) % p)



def sumar_puntos(P: tuple, Q: tuple, a: int, p: int) -> tuple:
    if P is INFINITO: return Q # hacemos esta validacionn para ahorrar operaciones 
    if Q is INFINITO: return P

    x1, y1 = P # vaciamos el valor de las tuplas 
    x2, y2 = Q

    if x1 == x2 and (y1 + y2) % p == 0: 
        return INFINITO

    if P != Q:
        m = ((y2 - y1) * inverso_mod(x2 - x1, p)) % p
    else:
        m = ((3 * x1**2 + a) * inverso_mod(2 * y1, p)) % p

    x3 = (m**2 - x1 - x2) % p
    y3 = (m * (x1 - x3) - y1) % p

    return (x3, y3)

def multiplicar_escalar(k: int, P: tuple, a: int, p: int) -> tuple:
    if k % p == 0 or P is INFINITO:
        return INFINITO
    if k < 0:
        return multiplicar_escalar(-k, negar_punto(P, p), a, p)

    resultado = INFINITO
    sumando = P

    while k > 0:
        if k & 1:  
            resultado = sumar_puntos(resultado, sumando, a, p)
        sumando = sumar_puntos(sumando, sumando, a, p)
        k >>= 1

    return resultado

def calcular_orden(P: tuple, a: int, p: int, limite: int = 2000) -> int:
    actual = INFINITO
    for n in range(1, limite + 1):
        actual = sumar_puntos(actual, P, a, p)
        if actual is INFINITO:
            return n
    return None

def buscar_punto_generador(a: int, b: int, p: int, orden_minimo: int = 200):
    for x in range(p):
        rhs = (x**3 + a * x + b) % p
        for y in range(p):
            if (y**2) % p == rhs:
                P = (x, y)
                orden = calcular_orden(P, a, p)
                if orden and orden > orden_minimo:
                    return P, orden
    raise ValueError("No se encontro punto con orden suficiente")

def construir_tabla_ascii(G: tuple, a: int, p: int, max_ascii: int = 255):
    ascii_a_punto = {}
    punto_a_ascii = {}
    for m in range(1, max_ascii + 1):
        P = multiplicar_escalar(m, G, a, p)
        ascii_a_punto[m] = P
        punto_a_ascii[P] = m
    return ascii_a_punto, punto_a_ascii

def cifrar_punto_ecc(M: tuple, k: int, G: tuple, clave_publica: tuple, a: int, p: int) -> tuple:
    C1 = multiplicar_escalar(k, G, a, p)
    S = multiplicar_escalar(k, clave_publica, a, p)
    C2 = sumar_puntos(M, S, a, p)
    return C1, C2

def descifrar_punto_ecc(C1: tuple, C2: tuple, clave_privada: int, a: int, p: int) -> tuple:
    S = multiplicar_escalar(clave_privada, C1, a, p)
    M = sumar_puntos(C2, negar_punto(S, p), a, p)
    return M

def graficar_curva(a, b, p, G=None, Q=None, puntos_mensaje=None):
    fig, (ax_r, ax_fp) = plt.subplots(1, 2, figsize=(16, 7))
    titulo = 'Curva eliptica: y² = x³ + ax + b  |  Izq: Sobre Reales (Continua) | Der: Sobre Fp (Discreta ECC)'
    fig.suptitle(titulo, fontsize=12, fontweight='bold')

    x_vals = np.linspace(-4, 5, 4000)
    y2_vals = x_vals**3 + a * x_vals + b

    mask = y2_vals >= 0
    x_ok = x_vals[mask]
    y_pos = np.sqrt(y2_vals[mask])

    if len(x_ok) > 0:
        gaps = np.where(np.diff(x_ok) > 0.15)[0]
        segments_x = np.split(x_ok, gaps + 1)
        segments_y = np.split(y_pos, gaps + 1)

        for sx, sy in zip(segments_x, segments_y):
            if len(sx) > 1:
                ax_r.plot(sx,  sy, color='#534AB7', linewidth=2.5)
                ax_r.plot(sx, -sy, color='#534AB7', linewidth=2.5)

    ax_r.axhline(0, color='gray', linewidth=0.6, linestyle='--', alpha=0.5)
    ax_r.axvline(0, color='gray', linewidth=0.6, linestyle='--', alpha=0.5)
    ax_r.set_title('Sobre ℝ — curva continua', fontsize=11)
    ax_r.grid(True, alpha=0.25)
    if len(y_pos) > 0:
        ax_r.set_ylim(-max(y_pos) * 1.2, max(y_pos) * 1.2)
    ax_r.set_xlim(x_vals[0], x_vals[-1])

    xs, ys = [], []
    for x in range(p):
        rhs = (x**3 + a * x + b) % p
        for y in range(p):
            if (y * y) % p == rhs:
                xs.append(x)
                ys.append(y)

    ax_fp.scatter(xs, ys, s=1.5, color='#534AB7', alpha=0.5, label=f'Puntos ({len(xs)})')

    if G is not None:
        ax_fp.scatter(*G, s=120, color='#1D9E75', zorder=6, edgecolors='white', label=f'Generador G={G}')
    if Q is not None:
        ax_fp.scatter(*Q, s=120, color='#E24B4A', zorder=6, edgecolors='white', label=f'Clave Q={Q}')
    if puntos_mensaje:
        px = [pt[0] for pt in puntos_mensaje if pt is not None]
        py = [pt[1] for pt in puntos_mensaje if pt is not None]
        ax_fp.scatter(px, py, s=80, color='#EF9F27', zorder=6, edgecolors='white', label='Puntos Mensaje')

    ax_fp.axhline(p / 2, color='#E24B4A', linewidth=0.8, linestyle='--', alpha=0.5, label=f'Simetría y = {p//2}')
    ax_fp.set_title(f'Sobre 𝔽_{p} — puntos discretos', fontsize=11)
    ax_fp.legend(fontsize=8, markerscale=1.5)
    ax_fp.set_xlim(-10, p + 10)
    ax_fp.set_ylim(-10, p + 10)
    ax_fp.grid(True, alpha=0.12)

    plt.tight_layout()
    plt.show()

if __name__ == "__main__":
    p = 751
    a = -1
    b = 188

    discriminante = (4 * a**3 + 27 * b**2) % p
    if discriminante == 0:
        raise ValueError("Curva singular")

    G, orden_G = buscar_punto_generador(a, b, p, orden_minimo=300)
    print(f"[+] Punto Generador G encontrado: {G} con orden {orden_G}")

    d_privada = 656  
    Q_publica = multiplicar_escalar(d_privada, G, a, p)
    
    print(f"Clave privada d: {d_privada}")
    print(f"Clave publica Q: {Q_publica}")

    if orden_G <= 255:
        raise ValueError("Orden insuficiente para mapear ASCII")
    tabla_ascii_a_punto, tabla_punto_a_ascii = construir_tabla_ascii(G, a, p)

    entrada = input("Ingresa la palabra a cifrar (presiona Enter para usar 'Adios'): ")
    mensaje = entrada.strip() if entrada.strip() != "" else "Adios"

    try:
        ascii_mensaje = [ord(c) for c in mensaje]
        puntos_mensaje = [tabla_ascii_a_punto[m] for m in ascii_mensaje]
    except KeyError:
        print("\n[!] Error: Un carácter ingresado no está en la tabla ASCII soportada (1-255).")
        exit(1)

    print(f"\nMensaje a procesar: {mensaje}")
    print("\nProceso de Cifrado:")

    random.seed(42)

    cifrado = []
    for c, M in zip(mensaje, puntos_mensaje):
        k = random.randint(2, orden_G - 2)
        C1, C2 = cifrar_punto_ecc(M, k, G, Q_publica, a, p)
        cifrado.append((C1, C2))
        print(f"Char '{c}' procesado | Valor efímero k={k}")

    print("\n[+] Mensaje Cifrado Completo (Payload):")
    print("\nFormato Estructurado (C1 , C2):")
    payload_formateado = " | ".join([f"{c1} , {c2}" for c1, c2 in cifrado])
    print(payload_formateado)

    print("\nProceso de Descifrado:")
    puntos_descifrados = []
    for C1, C2 in cifrado:
        M_recuperado = descifrar_punto_ecc(C1, C2, d_privada, a, p)
        puntos_descifrados.append(M_recuperado)

    ascii_recuperado = [tabla_punto_a_ascii[P] for P in puntos_descifrados]
    mensaje_recuperado = "".join([chr(n) for n in ascii_recuperado])

    print(f"\nMensaje recuperado: {mensaje_recuperado}")
    
    if mensaje == mensaje_recuperado:
        print("[+] Exito: El mensaje recuperado coincide exactamente con el original.")
    else:
        print("[-] Falla: El mensaje recuperado NO coincide.")
        
    graficar_curva(a, b, p, G=G, Q=Q_publica, puntos_mensaje=puntos_mensaje)
