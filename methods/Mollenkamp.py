import numpy as np

def mollenkamp(y_filtered, t):
    y0 = np.mean(y_filtered[:10])
    yinf = np.mean(y_filtered[-10:])

    deltay = yinf-y0

    Kp    = deltay / 1

    #---------------------------------------------
    # Calculo dos tempos:
    # t1 = Tempo para a saída alcançar 15% da mudança total final
    # t2 = Tempo para a saída alcançar 45% da mudança total final
    # t3 = Tempo para a saída alcançar 75% da mudança total final

    y15 = y0 + 0.15 * deltay
    i15 = np.argmax(y_filtered >= y15)
    t1 = t[i15]

    y45 = y0 + 0.45 * deltay
    i45 = np.argmax(y_filtered >= y45)
    t2 = t[i45]

    y75 = y0 + 0.75 * deltay
    i75 = np.argmax(y_filtered >= y75)
    t3 = t[i75]

    # t1 = 50
    # t2 = 80
    # t3 = 125

    x = (t2 - t1) / (t3 - t1)

    zeta = (0.0805 - 5.547*((0.475 - x)**2)) / (x-0.356)

    if(zeta < 1):
        f2 = (0.708)*np.pow(2.811, zeta)
    else:
        f2 = (2.6*zeta)-0.6

    omegan = f2/(t3-t1)

    f3 = 0.922*np.pow(1.66, zeta)

    theta = t2 - (f3/omegan)

    tau1 = 0
    tau2 = 0
    if(zeta >= 1):
        tau1 = (zeta+np.sqrt(np.pow(zeta, 2) - 1))/(omegan)
        tau2 = (zeta-np.sqrt(np.pow(zeta, 2) - 1))/(omegan)

    print("---------------- Mollenkamp")
    print(f"Kp: {Kp}")
    print(f"zeta: {zeta}")
    print(f"omegan: {omegan}")
    print(f"theta: {theta}")
    print(f"tau1: {tau1}")
    print(f"tau2: {tau2}")
    print("---------------------------")

    return Kp, zeta, omegan, theta, tau1, tau2
