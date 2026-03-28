import sys
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import butter, filtfilt
from methods import ZieglerNichols
from methods import Hagglund
from methods import Smith
from methods import Mollenkamp
import os

def load_data(filepath):
    y, t = [], []
    with open(filepath) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split(',')
            y.append(float(parts[0]))
            t.append(float(parts[1]))
    return np.array(t), np.array(y)

def lowpass_filter(y, cutoff, fs, order=4):
    nyq = fs / 2
    normal_cutoff = cutoff / nyq
    b, a = butter(order, normal_cutoff, btype='low')
    return filtfilt(b, a, y)

def mirror_signal(y):
    return y * -1

def compute_metrics(y_ref, y_model, t):
    e = y_ref - y_model
    dt = np.diff(t, prepend=t[0])
    mse  = np.mean(e**2)
    iae  = np.sum(np.abs(e) * dt)
    ise  = np.sum(e**2 * dt)
    itae = np.sum(np.abs(e) * t * dt)
    return mse, iae, ise, itae

# Modelo FOPDT
def fopdt(t, Kp, tau, theta, y0=0):
    y_model = np.where(t >= theta, y0 + Kp * (1 - np.exp(-(t - theta) / tau)), y0)
    return y_model

# Modelo SOPDT
def sopdt(t, Kp, zeta, omegan, theta, tau1, tau2,y0=0):
    if(zeta < 1 or tau1 == tau2):
        # Sistemaa Subamortecido
        B =  np.sqrt(1 - zeta**2)
        phi = np.arctan(zeta/B)
        t_shifted = t - theta

        response = y0 + Kp*(1 - (1/B)*(np.exp(-zeta * omegan * t_shifted) * np.cos((omegan * B * t_shifted) - phi)))
    else:
        #Sistema Sobreamortecido
        t_shifted = t - theta
        response = y0 + Kp * (1 + (tau2 / (tau1 - tau2)) * np.exp(-t_shifted / tau1)
                                 - (tau1 / (tau1 - tau2)) * np.exp(-t_shifted / tau2))

    return np.where(t >= theta, response, y0)


# ----------------------------------------------------------------
# --- Carregamento dos dados ---
if len(sys.argv) < 2:
    print("Uso: python ziegler_nichols.py <arquivo.txt>")
    sys.exit(1)

t, y = load_data(sys.argv[1])
fs = 1.0 / np.mean(np.diff(t))
y_filtered = lowpass_filter(y, cutoff=5.0, fs=fs, order=4)

# -------------------------------------------------------------------------------
# Verifica se a saída possúi uma resposta negativa ao degrau unitário da entrada.

y0 = np.mean(y_filtered[:10])
yinf = np.mean(y_filtered[-10:])

deltay = yinf-y0

Kp    = deltay / 1

if(Kp < 0):
    y_filtered = mirror_signal(y_filtered)

# ----------------------------------------------------------------
# Calculo dos parâmetros

Kp_zn, theta_zn, tau_zn = ZieglerNichols.ziegler_nichols(y_filtered, t)
Kp_hag, theta_hag, tau_hag = Hagglund.hagglund(y_filtered, t)
Kp_fsmith, theta_fsmith, tau_fsmith = Smith.first_order_smith(y_filtered, t)
Kp_ssmith, zeta_ssmith, omegan_ssmith, theta_ssmith, tau1_ssmith, tau2_ssmith = Smith.second_order_smith(y_filtered, t)
Kp_moll, zeta_moll, omegan_moll, theta_moll, tau1_moll, tau2_moll = Mollenkamp.mollenkamp(y_filtered, t)

y_model_zn = fopdt(t, Kp_zn, tau_zn, theta_zn, y0=y[0])
y_model_hag = fopdt(t, Kp_hag, tau_hag, theta_hag, y0=y[0])
y_model_fsmith = fopdt(t, Kp_fsmith, tau_fsmith, theta_fsmith, y0=y[0])
y_model_ssmith = sopdt(t, Kp_ssmith, zeta_ssmith, omegan_ssmith, theta_ssmith, tau1_ssmith, tau2_ssmith, y0=y[0])
y_model_mollenkamp = sopdt(t, Kp_moll, zeta_moll, omegan_moll, theta_moll, tau1_moll, tau2_moll, y0=y[0])

if(Kp < 0):
    y_model_zn = mirror_signal(y_model_zn)
    y_model_hag = mirror_signal(y_model_hag)
    y_model_fsmith = mirror_signal(y_model_fsmith)
    y_model_ssmith = mirror_signal(y_model_ssmith)
    y_model_mollenkamp = mirror_signal(y_model_mollenkamp)
    y_filtered = mirror_signal(y_filtered)
    
# ----------------------------------------------------------------
# Avaliação dos resultados:
models = {
    "ZN (FOPDT)":          y_model_zn,
    "Hagglund (FOPDT)":    y_model_hag,
    "Smith 1ª ordem":      y_model_fsmith,
    "Smith 2ª ordem":      y_model_ssmith,
    "Mollenkamp (SOPDT)":  y_model_mollenkamp,
}

print(f"\n{'Modelo':<22} {'MSE':>12} {'IAE':>12} {'ISE':>12} {'ITAE':>12}")
print("-" * 72)
for name, y_m in models.items():
    mse, iae, ise, itae = compute_metrics(y_filtered, y_m, t)
    print(f"{name:<22} {mse:>12.4f} {iae:>12.4f} {ise:>12.4f} {itae:>12.4f}")
print()

fig = plt.figure(figsize=(14, 8))
ax0 = fig.add_subplot(2, 2, 1)
ax1 = fig.add_subplot(2, 2, 2)
ax_table = fig.add_subplot(2, 1, 2)
axes = [ax0, ax1]

# Gráfico 1: dado bruto
axes[0].plot(t, y, color='steelblue', label = "Dados brutos")
axes[0].plot(t, y_filtered, label="Dados filtrados", color='red', alpha=0.6)
axes[0].set_title("Dado bruto")
axes[0].set_xlabel("Tempo")
axes[0].set_ylabel("Y")
axes[0].legend()

# Gráfico 2: resposta do modelo identificado
axes[1].plot(t, y, label="Dados brutos", color='steelblue', alpha=0.6)
axes[1].plot(t, y_model_zn, label="Modelo FOPDT Ziegler Nichols", color='tomato', linestyle='--')
axes[1].plot(t, y_model_hag, label="Modelo FOPDT Hagglund", color='green', linestyle='--')
axes[1].plot(t, y_model_fsmith, label="Modelo FOPDT Smith", color="purple", linestyle="--")
# axes[1].plot(t, y_model_ssmith, label="Modelo SOPDT Smith", color="yellow", linestyle="--")
axes[1].plot(t, y_model_mollenkamp, label="Modelo SOPDT Mollenkamp", color="orange", linestyle="--")

axes[1].set_title("Modelo identificado")
axes[1].set_xlabel("Tempo")
axes[1].set_ylabel("Y")
axes[1].legend()

# Tabela de métricas
col_labels = ["Modelo", "MSE", "IAE", "ISE", "ITAE"]
table_data = []
for name, y_m in models.items():
    mse, iae, ise, itae = compute_metrics(y_filtered, y_m, t)
    table_data.append([name, f"{mse:.4f}", f"{iae:.4f}", f"{ise:.4f}", f"{itae:.4f}"])

ax_table.axis("off")
tbl = ax_table.table(cellText=table_data, colLabels=col_labels, loc="center", cellLoc="center")
tbl.auto_set_font_size(False)
tbl.set_fontsize(10)
tbl.scale(1, 1.6)
ax_table.set_title("Métricas de desempenho", fontsize=11, pad=10)

plt.suptitle(sys.argv[1])
plt.tight_layout()

os.makedirs("figs", exist_ok=True)
dataset_name = os.path.splitext(os.path.basename(sys.argv[1]))[0]
plt.savefig(os.path.join("figs", f"{dataset_name}.png"), dpi=150)

plt.show()
