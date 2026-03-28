import numpy as np

zeta_table = {
    0.27: 5.00,   
    0.28: 3.50,
    0.30: 2.00,
    0.32: 1.50,
    0.34: 1.20,
    0.36: 1.00,   
    0.38: 0.80,
    0.40: 0.65,
    0.42: 0.55,
    0.44: 0.47,
    0.46: 0.40,
    0.48: 0.33,
    0.50: 0.27,
    0.52: 0.21,
    0.54: 0.16,
    0.55: 0.10,   
}

tau_ratio_table = {
    0.27: 10.00,
    0.28: 8.50,
    0.30: 6.50,
    0.32: 5.00,
    0.34: 4.00,
    0.36: 3.20,
    0.38: 2.60,
    0.40: 2.20,
    0.42: 1.90,
    0.44: 1.65,
    0.46: 1.45,
    0.48: 1.30,
    0.50: 1.18,
    0.52: 1.08,
    0.54: 1.02,
    0.55: 1.00,
}

def lookup(table: dict, key: float) -> float:
    if key in table:
        return table[key]

    keys = sorted(table.keys())

    if key < keys[0]:
        return table[keys[0]]

    if key > keys[-1]:
        return table[keys[-1]]

    lower = max(k for k in keys if k < key)
    upper = min(k for k in keys if k > key)

    d_lower = key - lower
    d_upper = upper - key
    total   = d_lower + d_upper

    w_lower = d_upper / total
    w_upper = d_lower / total

    return w_lower * table[lower] + w_upper * table[upper]

def first_order_smith(y_filtered, t):
    y0 = np.mean(y_filtered[:10])
    yinf = np.mean(y_filtered[-10:])

    deltay = yinf-y0

    Kp    = deltay / 1

    y632 = y0 + 0.632 * deltay
    i632 = np.argmax(y_filtered >= y632)
    t2 = t[i632]

    y283 = y0 + 0.283 * deltay
    i283 = np.argmax(y_filtered >= y283)
    t1 = t[i283]

    tau = 1.5*(t2-t1)
    theta = t2 - tau

    return Kp, theta, tau

def second_order_smith(y_filtered, t):
    y0   = np.mean(y_filtered[:10])
    yinf = np.mean(y_filtered[-10:])
    deltay = yinf - y0
    Kp = deltay / 1.0

    y_smooth = np.convolve(y_filtered, np.ones(5)/5, mode='same')
    i_theta  = np.argmax(y_smooth >= y0 + 0.02 * deltay)
    theta    = t[i_theta]

    y60 = y0 + 0.60 * deltay
    i60 = np.argmax(y_filtered >= y60)
    t60 = t[i60] - theta  

    y20 = y0 + 0.20 * deltay
    i20 = np.argmax(y_filtered >= y20)
    t20 = t[i20] - theta  

    ratio = t20/t60

    tau = t60/lookup(tau_ratio_table, ratio)
    zeta = lookup(zeta_table, ratio)
    omegan = 1/tau

    if zeta >= 1.0:
        tau1 = tau * zeta + tau * np.sqrt(zeta**2 - 1)
        tau2 = tau * zeta - tau * np.sqrt(zeta**2 - 1)
    else:
        tau1 = None
        tau2 = None

    print("---------------- Smith")
    print(f"Kp: {Kp}")
    print(f"zeta: {zeta}")
    print(f"omegan: {omegan}")
    print(f"theta: {theta}")
    print(f"tau1: {tau1}")
    print(f"tau2: {tau2}")
    print("---------------------------")

    return Kp, zeta, omegan, theta, tau1, tau2