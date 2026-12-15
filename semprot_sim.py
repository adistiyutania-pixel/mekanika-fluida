#!/usr/bin/env python3
"""
semprot_sim.py -- Simulasi dinamika aliran semprotan nyamuk pompa tangan (Flit gun).

Model : kolom cairan di pipa sedot (persamaan momentum tak tunak 1-D) yang digerakkan
        oleh penurunan tekanan jet udara (kontinuitas + Bernoulli).
Solver: Runge-Kutta orde 4 (RK4) langkah tetap, ter-vektorisasi NumPy.

Jalankan : python3 semprot_sim.py
Keluaran : data/*.dat, hasil.tex (makro angka), tab_kasus.tex (baris tabel)
"""
import os
import platform
import numpy as np

# =====================================================================
# 1. CONFIG -- seluruh konstanta fisis dan variasi parameter (satuan SI)
# =====================================================================
CONFIG = dict(
    rho_a=1.204,    # massa jenis udara 20 C, 1 atm [kg/m^3] (Cengel & Cimbala, Tabel A-9)
    rho_l=998.0,    # massa jenis air 20 C [kg/m^3] (Cengel & Cimbala, Tabel A-3)
    mu_l=1.002e-3,  # viskositas dinamis air 20 C [Pa s] (Cengel & Cimbala, Tabel A-3)
    g=9.81,         # percepatan gravitasi [m/s^2]
    c_s=343.0,      # cepat rambat bunyi di udara 20 C [m/s]
    D_p=35e-3,      # diameter piston [m]
    S=0.20,         # panjang langkah piston [m]
    T=0.50,         # durasi satu dorongan [s]
    d_n=3.5e-3,     # diameter nosel udara [m]
    d_t=1.0e-3,     # diameter dalam pipa sedot [m]
    s=0.02,         # kedalaman ujung bawah pipa di bawah permukaan cairan [m]
    h=0.04,         # tinggi ujung atas pipa di atas permukaan cairan [m]
    K=0.8,          # rugi masuk pipa menjorok/re-entrant [-] (Munson dkk., 2013)
    C=1.0,          # faktor hisap, pipa bundar (Hattori & Yamagishi, 2007) [-]
)
DT = 1.0e-4         # langkah waktu RK4 [s]
T_END = 1.0         # akhir simulasi [s]
SIMPAN_TIAP = 10    # simpan setiap 10 langkah (resolusi data 1 ms)
SEED = 42
VARIASI = {
    "dn": ("d_n", [3.0e-3, 3.5e-3, 4.0e-3]),
    "h":  ("h",   [0.02, 0.04, 0.06]),
    "T":  ("T",   [0.30, 0.50, 0.80]),
}
os.makedirs("data", exist_ok=True)


# =====================================================================
# 2. MODEL FISIS
# =====================================================================
def luas(d):
    return np.pi * d**2 / 4.0


def v_piston(t, p):
    """Gerak tangan sinusoidal selama 0 <= t <= T, lalu berhenti."""
    v = np.pi * p["S"] / (2 * p["T"]) * np.sin(np.pi * t / p["T"])
    return np.where((t >= 0) & (t <= p["T"]), v, 0.0)


def v_jet(t, p):
    """Kontinuitas udara: A_p v_p = A_n v_j."""
    return v_piston(t, p) * (p["D_p"] / p["d_n"])**2


def dp_hisap(t, p):
    """Penurunan tekanan di atas pipa sedot (Bernoulli)."""
    return p["C"] * 0.5 * p["rho_a"] * v_jet(t, p)**2


def rhs(t, y, p):
    """Ruas kanan sistem keadaan.
    y = [z, u, V, W_s, W_g, E_f, E_k, E_o]
      z  : tinggi meniskus di atas permukaan cairan [m]
      u  : kecepatan cairan di pipa [m/s]
      V  : volume cairan yang telah keluar [m^3]
      W_s, W_g, E_f, E_k, E_o : integral energi [J] (untuk uji kesetimbangan energi)
    """
    z, u = y[0], y[1]
    rl, A = p["rho_l"], luas(p["d_t"])
    zc = np.minimum(z, p["h"])
    ell = p["s"] + zc                          # panjang kolom cairan
    keluar = (z >= p["h"]) & (u > 0)            # cairan sedang menyembur
    tumbuh = (z < p["h"]).astype(float)         # kolom masih memanjang
    dp = dp_hisap(t, p)
    D = 0.5 * rl * (1 + p["K"])
    B = 32 * p["mu_l"] * ell / p["d_t"]**2
    du = (dp - rl * p["g"] * zc - D * u * np.abs(u) - B * u) / (rl * ell)
    dz = np.where(keluar, 0.0, u)
    return np.array([
        dz, du,
        A * u * keluar,
        A * u * dp,
        A * rl * p["g"] * zc * u,
        A * B * u**2,
        A * 0.5 * rl * p["K"] * u**2 * np.abs(u),
        A * 0.5 * rl * (u**2 * np.abs(u) - tumbuh * u**3),
    ])


def rk4(p, y0, t_end=T_END, dt=DT, simpan=SIMPAN_TIAP, f=rhs):
    n = int(round(t_end / dt))
    y = np.array(y0, dtype=float)
    ts, ys = [0.0], [y.copy()]
    for i in range(n):
        t = i * dt
        k1 = f(t, y, p)
        k2 = f(t + dt / 2, y + dt / 2 * k1, p)
        k3 = f(t + dt / 2, y + dt / 2 * k2, p)
        k4 = f(t + dt, y + dt * k3, p)
        y = y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if (i + 1) % simpan == 0:
            ts.append((i + 1) * dt)
            ys.append(y.copy())
    return np.array(ts), np.array(ys)


def y_awal(n=None):
    return np.zeros(8) if n is None else np.zeros((8, n))


def kuasi_tunak(p, N=20000):
    """Model aljabar kuasi-tunak (inersia kolom diabaikan)."""
    t = np.linspace(0, p["T"], N + 1)
    dpe = dp_hisap(t, p) - p["rho_l"] * p["g"] * p["h"]
    a = 0.5 * p["rho_l"] * (1 + p["K"])
    b = 32 * p["mu_l"] * (p["s"] + p["h"]) / p["d_t"]**2
    u = np.where(dpe > 0, (-b + np.sqrt(b**2 + 4 * a * np.maximum(dpe, 0))) / (2 * a), 0)
    return np.trapezoid(u * luas(p["d_t"]), t)


def v_kritis(p):
    return np.sqrt(2 * p["rho_l"] * p["g"] * p["h"] / (p["C"] * p["rho_a"]))


def metrik(ts, ys, p):
    z, u, V = ys[:, 0], ys[:, 1], ys[:, 2]
    A = luas(p["d_t"])
    out = (z >= p["h"]) & (u > 0)
    Q = np.where(out, u * A, 0.0)
    vj = v_jet(ts, p)
    t_on = ts[out][0] if out.any() else np.nan
    t_off = ts[out][-1] if out.any() else np.nan
    # waktu kuasi-tunak ketika v_j pertama melampaui v_krit
    tt = np.linspace(0, p["T"], 200001)
    above = v_jet(tt, p) > v_kritis(p)
    t_qs = tt[above][0] if above.any() else np.nan
    return dict(
        vjmax=vj.max(), dpmax=dp_hisap(ts, p).max(), ton=t_on, toff=t_off,
        dur=t_off - t_on, tqs=t_qs, Qmax=Q.max() * 1e6, V=V[-1] * 1e6,
        umax=u.max(), Re=p["rho_l"] * u.max() * p["d_t"] / p["mu_l"],
        Ma=vj.max() / p["c_s"], Vqs=kuasi_tunak(p) * 1e6,
    )


def simpan_kasus(nama, ts, ys, p):
    A = luas(p["d_t"])
    out = (ys[:, 0] >= p["h"]) & (ys[:, 1] > 0)
    np.savetxt(f"data/{nama}.dat", np.column_stack([
        ts, v_jet(ts, p), dp_hisap(ts, p), ys[:, 0], ys[:, 1],
        np.where(out, ys[:, 1] * A, 0) * 1e6, ys[:, 2] * 1e6]),
        header="t[s] v_j[m/s] dp[Pa] z[m] u[m/s] Q[mL/s] V[mL]", fmt="%.10e")


# =====================================================================
# 3. VERIFIKASI 1 -- solusi analitik (kolom sudah penuh, jet konstan)
# =====================================================================
def u_analitik(t, p, dp0):
    """Persamaan Riccati  rho*L du/dt = A - B u - D u^2  dengan u(0)=0."""
    L = p["s"] + p["h"]
    M = p["rho_l"] * L
    Ar = dp0 - p["rho_l"] * p["g"] * p["h"]
    B = 32 * p["mu_l"] * L / p["d_t"]**2
    D = 0.5 * p["rho_l"] * (1 + p["K"])
    disc = np.sqrt(B**2 + 4 * D * Ar)
    up, um = (-B + disc) / (2 * D), (-B - disc) / (2 * D)
    r = (up / um) * np.exp(-D * (up - um) / M * t)
    return (up - r * um) / (1 - r)


VJ_UJI = 50.0
DP_UJI = CONFIG["C"] * 0.5 * CONFIG["rho_a"] * VJ_UJI**2


def rhs_uji(t, y, p):
    """Ruas kanan khusus uji analitik: z = h tetap, dp konstan."""
    L = p["s"] + p["h"]
    B = 32 * p["mu_l"] * L / p["d_t"]**2
    D = 0.5 * p["rho_l"] * (1 + p["K"])
    u = y[0]
    return np.array([(DP_UJI - p["rho_l"] * p["g"] * p["h"] - D * u * abs(u) - B * u)
                     / (p["rho_l"] * L)])


t_uji = 0.20
dts = [0.008, 0.004, 0.002, 0.001]
baris_konv, Emax_list = [], []
for dt in dts:
    ts, ys = rk4(CONFIG, [0.0], t_end=t_uji, dt=dt, simpan=1, f=rhs_uji)
    e = np.abs(ys[:, 0] - u_analitik(ts, CONFIG, DP_UJI))
    Emax_list.append(e.max())
    baris_konv.append((dt, e.max(), np.sqrt(np.mean(e**2))))
ordes = [np.nan] + [np.log2(Emax_list[i - 1] / Emax_list[i]) for i in range(1, len(dts))]
np.savetxt("data/konvergensi_rk4.dat",
           np.column_stack([dts, Emax_list, [b[2] for b in baris_konv], ordes]),
           header="dt[s] Emax[m/s] E_L2[m/s] orde", fmt="%.6e")
u_plus = u_analitik(10.0, CONFIG, DP_UJI)

# =====================================================================
# 4. SIMULASI ACUAN + VERIFIKASI 2 (kesetimbangan energi)
# =====================================================================
ts, ys = rk4(CONFIG, y_awal())
simpan_kasus("acuan", ts, ys, CONFIG)
m0 = metrik(ts, ys, CONFIG)
yf = ys[-1]
ell_f = CONFIG["s"] + min(yf[0], CONFIG["h"])
KE_f = 0.5 * CONFIG["rho_l"] * luas(CONFIG["d_t"]) * ell_f * yf[1]**2
W_s = yf[3]
sisi_kanan = KE_f + yf[4] + yf[5] + yf[6] + yf[7]
galat_energi = abs(W_s - sisi_kanan) / W_s * 100
np.savetxt("data/energi_acuan.dat", np.column_stack([ts, ys[:, 3:8] * 1e3]),
           header="t[s] W_s W_g E_f E_k E_o [mJ]", fmt="%.8e")

# Sensitivitas langkah waktu pada kasus acuan (ada pensaklaran tahap)
dts_sw = [4e-4, 2e-4, 1e-4, 5e-5, 2.5e-5]
V_sw = []
for d in dts_sw:
    _, ysw = rk4(CONFIG, y_awal(), dt=d, simpan=int(round(1e-3 / d)))
    V_sw.append(ysw[-1, 2] * 1e6)
np.savetxt("data/sensitivitas_dt.dat", np.column_stack([dts_sw, V_sw]),
           header="dt[s] V[mL]", fmt="%.10e")

# =====================================================================
# 5. VERIFIKASI 3 -- limit kuasi-tunak (dorongan sangat lambat)
# =====================================================================
# Langkah S diskalakan sebanding T agar amplitudo kecepatan jet tetap sama;
# makin besar T, makin lambat perubahan dp sehingga inersia kolom makin tak berarti.
Ts_qs = np.array([0.10, 0.15, 0.20, 0.30, 0.50, 0.80, 1.2, 2.0, 3.0, 5.0, 8.0])
rasio = []
for T in Ts_qs:
    p = dict(CONFIG, T=T, S=CONFIG["S"] * T / CONFIG["T"])
    tsq, ysq = rk4(p, y_awal(), t_end=T + 0.3, dt=2e-4, simpan=50)
    rasio.append(ysq[-1, 2] / kuasi_tunak(p))
rasio = np.array(rasio)
np.savetxt("data/kuasi_tunak.dat", np.column_stack([Ts_qs, rasio]),
           header="T[s] V_dinamik/V_kuasitunak", fmt="%.6e")

# =====================================================================
# 6. EKSPERIMEN PARAMETRIK TERKENDALI
# =====================================================================
hasil = {}
for kode, (kunci, nilai) in VARIASI.items():
    for i, v in enumerate(nilai):
        p = dict(CONFIG, **{kunci: v})
        tsv, ysv = rk4(p, y_awal())
        simpan_kasus(f"var_{kode}_{i}", tsv, ysv, p)
        hasil[(kode, i)] = metrik(tsv, ysv, p)

# =====================================================================
# 7. MONTE CARLO -- variasi tangan manusia (seed tetap)
# =====================================================================
rng = np.random.default_rng(SEED)
N_MC = 1000
pmc = dict(CONFIG,
           T=np.clip(rng.normal(CONFIG["T"], 0.08, N_MC), 0.25, 0.90),
           S=np.clip(rng.normal(CONFIG["S"], 0.02, N_MC), 0.10, 0.25))
_, ymc = rk4(pmc, y_awal(N_MC), simpan=10000)
V_mc = ymc[-1][2] * 1e6
cacah, tepi = np.histogram(V_mc, bins=25)
np.savetxt("data/monte_carlo.dat", np.column_stack([0.5 * (tepi[1:] + tepi[:-1]), cacah]),
           header="V_tengah[mL] cacah", fmt="%.6e")
np.savetxt("data/monte_carlo_sampel.dat", np.column_stack([pmc["T"], pmc["S"], V_mc]),
           header="T[s] S[m] V[mL]", fmt="%.8e")

# =====================================================================
# 8. EKSPOR ANGKA KE LaTeX
# =====================================================================
def f(x, d=3):
    return f"{x:.{d}f}".replace(".", "{,}")


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    return f"{m.replace('.', '{,}')}\\times10^{{{int(e)}}}"


A_p, A_n = luas(CONFIG["D_p"]), luas(CONFIG["d_n"])
mk = {
    "vkrit": f(v_kritis(CONFIG), 2), "vjmax": f(m0["vjmax"], 2), "dpmax": f(m0["dpmax"], 1),
    "Mach": f(m0["Ma"], 3), "ReAcuan": f(m0["Re"], 0), "umax": f(m0["umax"], 3),
    "ton": f(m0["ton"], 3), "toff": f(m0["toff"], 3), "dur": f(m0["dur"], 3),
    "tqs": f(m0["tqs"], 3), "tunda": f((m0["ton"] - m0["tqs"]) * 1000, 1),
    "Qmax": f(m0["Qmax"], 3), "Vacuan": f(m0["V"], 4), "Vqs": f(m0["Vqs"], 4),
    "Ws": f(W_s * 1e3, 4), "SisiKanan": f(sisi_kanan * 1e3, 4), "GalatEnergi": f(galat_energi, 5),
    "Wg": f(yf[4] * 1e3, 4), "Ef": f(yf[5] * 1e3, 4), "Ek": f(yf[6] * 1e3, 4),
    "Eo": f(yf[7] * 1e3, 4), "KEf": f(KE_f * 1e3, 6),
    "PctF": f(yf[5] / W_s * 100, 1), "PctG": f(yf[4] / W_s * 100, 1),
    "PctK": f(yf[6] / W_s * 100, 1), "PctO": f(yf[7] / W_s * 100, 1),
    "Emax": sci(Emax_list[-1]), "ordeAkhir": f(ordes[-1], 3), "uPlus": f(u_plus, 4),
    "rasioLambat": f(rasio[-1], 4), "rasioCepat": f(rasio[0], 3), "rasioAcuan": f(m0["V"] / m0["Vqs"], 3),
    "VmcMean": f(V_mc.mean(), 4), "VmcStd": f(V_mc.std(ddof=1), 4),
    "VmcMin": f(V_mc.min(), 4), "VmcMax": f(V_mc.max(), 4), "VmcCV": f(V_mc.std(ddof=1) / V_mc.mean() * 100, 1),
    "Seed": str(SEED), "PyVer": platform.python_version(), "NpVer": np.__version__,
    "Ap": f(A_p * 1e4, 3), "An": f(A_n * 1e6, 3), "Rasio": f(A_p / A_n, 1),
    "Langkah": str(int(round(T_END / DT))),
    "LentryMm": f(0.05 * m0["Re"] * CONFIG["d_t"] * 1000, 1),
    "Vtotal": f(A_p * CONFIG["S"] * 1e6, 1),
    "VswKasar": f(V_sw[0], 6), "VswAcuan": f(V_sw[2], 6), "VswHalus": f(V_sw[-1], 6),
}
# angka hasil variasi (dipakai di teks pembahasan)
for (kode, i), m in hasil.items():
    tag = f"{kode}{'ABC'[i]}"
    mk[f"V{tag}"] = f(m["V"], 4)
    mk[f"Ton{tag}"] = f(m["ton"], 3)
    mk[f"Vj{tag}"] = f(m["vjmax"], 2)
    mk[f"Qm{tag}"] = f(m["Qmax"], 3)
    mk[f"Re{tag}"] = f(m["Re"], 0)
    mk[f"Ma{tag}"] = f(m["Ma"], 3)
for (kode, i), m in hasil.items():
    tag = f"{kode}{'ABC'[i]}"
    mk[f"Tqs{tag}"] = f(m["tqs"], 3)
    mk[f"Dur{tag}"] = f(m["dur"], 3)
    mk[f"Tunda{tag}"] = f((m["ton"] - m["tqs"]) * 1000, 1)
    mk[f"Dp{tag}"] = f(m["dpmax"], 0)
V_ = lambda k, i: hasil[(k, i)]["V"]
mk.update({
    "RasioVdn": f(V_("dn", 0) / V_("dn", 2), 2),
    "RasioDpdn": f((4.0 / 3.0)**4, 2),
    "PersenH": f(abs(V_("h", 2) - V_("h", 0)) / V_("h", 0) * 100, 1),
    "RasioVT": f(V_("T", 0) / V_("T", 2), 2),
    "VduaPuluh": f(m0["V"] * 20, 3),
})
# --- angka instrumentasi (dipakai di Bagian 4.3) ---
sigma_air, d_t = 0.073, CONFIG["d_t"]
h_kap = 4 * sigma_air / (CONFIG["rho_l"] * CONFIG["g"] * d_t)
res_adc = 5.0 / 1024 * 1000          # Pa per LSB (sensor 1 V/kPa, ADC 10 bit 5 V)
keliling = np.pi * 16e-3              # puli draw-wire diameter 16 mm
res_enc = keliling / 2400             # 600 PPR, dekode kuadratur x4
vp_max = np.pi * CONFIG["S"] / (2 * CONFIG["T"])
mk.update({
    "Hkap": f(h_kap * 100, 2), "ResADC": f(res_adc, 2), "ResADCpct": f(res_adc / m0["dpmax"] * 100, 2),
    "ResEnc": f(res_enc * 1000, 3), "LajuEnc": f(vp_max / res_enc / 1000, 1), "VpMax": f(vp_max, 3),
    "UnsDn": f(4 * 0.02 / 3.5 * 100, 2), "UnsVj": f(2 * 0.02 / 3.5 * 100, 2),
})
pC = dict(CONFIG, C=0.52)
tC, yC = rk4(pC, y_awal())
mC = metrik(tC, yC, pC)
mk.update({"VCrendah": f(mC["V"], 4), "TonCrendah": f(mC["ton"], 3), "VkritCrendah": f(v_kritis(pC), 2),
           "PersenC": f(abs(mC["V"] - m0["V"]) / m0["V"] * 100, 1)})
Res = [m["Re"] for m in hasil.values()]
mk.update({"ReMin": f(min(Res), 0), "ReMaks": f(max(Res), 0),
           "OrdeMin": f(np.nanmin(ordes), 2), "OrdeMaks": f(np.nanmax(ordes), 2),
           "EmaxKasar": sci(Emax_list[0])})
# waktu balik arah cairan dan waktu cairan kembali ke tabung
u_ac = ys[:, 1]
i_rev = np.argmax((ts > m0["ton"]) & (u_ac < 0))
z_ac = ys[:, 0]
i_back = i_rev + np.argmax(z_ac[i_rev:] < 0.002) if (z_ac[i_rev:] < 0.002).any() else len(ts) - 1
mk.update({"tBalik": f(ts[i_rev], 3), "tKembali": f(ts[i_back], 2)})
np.savetxt("data/acuan_ref.dat", [[dts[0], Emax_list[0]]], fmt="%.8e")
tt_ = np.linspace(0, CONFIG["T"], 20001)
E_udara = np.trapezoid(0.5 * CONFIG["rho_a"] * luas(CONFIG["d_n"]) * v_jet(tt_, CONFIG)**3, tt_)
mk.update({"Eudara": f(E_udara * 1e3, 1), "Efisiensi": f(W_s / E_udara * 100, 3),
           "EfisiensiAngkat": f(yf[4] / E_udara * 100, 3)})
with open("hasil.tex", "w") as fh:
    fh.write("% DIBUAT OTOMATIS oleh semprot_sim.py -- jangan diedit manual\n")
    for k, v in mk.items():
        fh.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")

# baris tabel verifikasi konvergensi
with open("tab_konvergensi.tex", "w") as fh:
    for (dt, em, el2), o in zip(baris_konv, ordes):
        os_ = "---" if np.isnan(o) else f(o, 3)
        fh.write(f"{f(dt, 3)} & ${sci(em, 4)}$ & ${sci(el2, 4)}$ & {os_} \\\\\n")

# baris tabel ringkasan eksperimen
label = {
    "dn": ["$d_n = 3{,}0$ mm", "$d_n = 3{,}5$ mm (Acuan)", "$d_n = 4{,}0$ mm"],
    "h": ["$h = 2$ cm", "$h = 4$ cm (Acuan)", "$h = 6$ cm"],
    "T": ["$T = 0{,}30$ s", "$T = 0{,}50$ s (Acuan)", "$T = 0{,}80$ s"],
}
judul = {
    "dn": "Variasi 1: Diameter Nosel $d_n$ (pada $h = 4$ cm, $T = 0{,}50$ s tetap)",
    "h": "Variasi 2: Tinggi Angkat $h$ (pada $d_n = 3{,}5$ mm, $T = 0{,}50$ s tetap)",
    "T": "Variasi 3: Durasi Dorongan $T$ (pada $d_n = 3{,}5$ mm, $h = 4$ cm tetap)",
}
with open("tab_kasus.tex", "w") as fh:
    for kode in VARIASI:
        fh.write(f"\\midrule\n\\multicolumn{{8}}{{l}}{{\\emph{{{judul[kode]}}}}}\\\\\n")
        for i in range(3):
            m = hasil[(kode, i)]
            fh.write(f"{label[kode][i]} & {f(m['vjmax'], 1)} & {f(m['ton'], 3)} & {f(m['dur'], 3)} & "
                     f"{f(m['Qmax'], 3)} & {f(m['V'], 4)} & {f(m['Re'], 0)} & {f(m['Ma'], 3)} \\\\\n")

# ringkas di layar
print("=== VERIFIKASI ===")
for (dt, em, el2), o in zip(baris_konv, ordes):
    print(f"dt={dt:.4f}  Emax={em:.4e}  EL2={el2:.4e}  orde={o:.3f}")
print(f"Energi: W_s={W_s*1e3:.6f} mJ, kanan={sisi_kanan*1e3:.6f} mJ, galat={galat_energi:.5f} %")
print("Rasio dinamik/kuasi-tunak:", np.round(rasio, 4))
print("=== ACUAN ===", {k: round(float(v), 5) for k, v in m0.items()})
for k, m in hasil.items():
    print(k, {kk: round(float(v), 4) for kk, v in m.items()})
print(f"MC: mean={V_mc.mean():.4f} sd={V_mc.std(ddof=1):.4f}")
