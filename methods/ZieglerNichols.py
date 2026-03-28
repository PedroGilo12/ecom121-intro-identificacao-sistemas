import numpy as np

def ziegler_nichols(y_filtered, t):
    y0 = np.mean(y_filtered[:10])
    yinf = np.mean(y_filtered[-10:])

    deltay = yinf-y0

    Kp    = deltay / 1

    # Derivada
    dydt = np.gradient(y_filtered, t)
    i_max = np.argmax(dydt)
    slope = dydt[i_max]

    y_reta = slope * (t - t[i_max]) + y_filtered[i_max]

    theta = t[i_max] - (y_filtered[i_max] - y0) / slope

    t_inf = t[i_max] + (yinf - y_filtered[i_max]) / slope
    tau   = t_inf - theta

    return Kp, theta, tau
